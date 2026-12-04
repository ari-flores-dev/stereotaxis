#include "stx/planning/Trajectory.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "stx/registration/ImageRegistration.h"

namespace stx {
namespace {
constexpr double kDeg = 180.0 / 3.14159265358979323846;
}

TrajectoryAngles anglesInAcPc(const Trajectory& t, const AcPcFrame& frame) {
  // Direction in AC-PC axes (x right, y anterior, z superior). Directions
  // transform with the linear part only.
  const Vec3 d = (frame.lpsToAcPc().linear() * t.outward()).normalized();
  TrajectoryAngles a;
  // Sagittal: projection onto the y-z plane, angle from +y (anterior).
  a.sagittalDeg = std::atan2(d.z(), d.y()) * kDeg;
  // Coronal: projection onto the x-z plane, angle from +z (vertical);
  // positive when the entry is further from the midline than the target.
  const Vec3 tgt = frame.fromLps(t.target);
  const double side = tgt.x() >= 0 ? 1.0 : -1.0;
  a.coronalDeg = std::atan2(side * d.x(), d.z()) * kDeg;
  return a;
}

Vec3 directionFromAngles(const TrajectoryAngles& a, const AcPcFrame& frame, int side) {
  const double s = a.sagittalDeg / kDeg, c = a.coronalDeg / kDeg;
  // Choose d with atan2(z, y) = s and atan2(side*x, z) = c. Set z = 1:
  //   y = cot(s) (= cos s / sin s), x = side * tan(c).
  if (std::sin(s) <= 1e-6) throw std::invalid_argument("sagittal angle must be in (0, 180)");
  if (std::cos(c) <= 1e-6) throw std::invalid_argument("coronal angle must be in (-90, 90)");
  const Vec3 dAcPc(side * std::tan(c), std::cos(s) / std::sin(s), 1.0);
  return (frame.acPcToLps().linear() * dAcPc).normalized();
}

PathScore scorePath(const Volume& distance, const Trajectory& t, const Volume* insideMask,
                    double stepMm, double skipNearTargetMm) {
  PathScore s;
  s.lengthMm = t.length();
  s.minDistanceMm = std::numeric_limits<double>::infinity();
  double sum = 0;
  int n = 0;
  for (double depth = skipNearTargetMm; depth <= s.lengthMm + 1e-9; depth += stepMm) {
    const Vec3 p = t.at(depth);
    if (insideMask) {
      const double m = insideMask->sampleLps(p);
      if (!(m >= 0.5)) continue;
    }
    const double d = distance.sampleLps(p);
    if (std::isnan(d)) continue;
    s.profile.push_back(d);
    sum += d;
    ++n;
    if (d < s.minDistanceMm) {
      s.minDistanceMm = d;
      s.depthAtMinMm = depth;
    }
  }
  s.meanDistanceMm = n ? sum / n : 0.0;
  if (!n) s.minDistanceMm = 0.0;
  return s;
}

bool findEntry(const Volume& headMask, const Vec3& target, const Vec3& dir, Vec3& entry,
               double maxLengthMm, double stepMm, double gapMm) {
  double lastInside = -1, outsideRun = 0;
  for (double d = 0; d <= maxLengthMm; d += stepMm) {
    const double m = headMask.sampleLps(target + d * dir);
    if (m >= 0.5) {
      lastInside = d;
      outsideRun = 0;
    } else {
      outsideRun += stepMm;
      if (lastInside >= 0 && outsideRun >= gapMm) {
        entry = target + lastInside * dir;
        return true;
      }
    }
  }
  return false;
}

std::vector<Candidate> planTrajectories(const Vec3& target, int side, const AcPcFrame& frame,
                                        const Volume& distance, const Volume& headMask,
                                        const Volume* brainMask, const PlannerOptions& o) {
  std::vector<Candidate> all;
  for (double sg = o.sagittalMinDeg; sg <= o.sagittalMaxDeg + 1e-9; sg += o.stepDeg) {
    for (double cr = o.coronalMinDeg; cr <= o.coronalMaxDeg + 1e-9; cr += o.stepDeg) {
      const TrajectoryAngles a{sg, cr};
      const Vec3 dir = directionFromAngles(a, frame, side);
      Vec3 entry;
      if (!findEntry(headMask, target, dir, entry)) continue;
      Candidate c;
      c.trajectory = {target, entry};
      c.angles = a;
      c.score = scorePath(distance, c.trajectory, brainMask, 0.5, o.skipNearTargetMm);
      all.push_back(std::move(c));
    }
  }
  std::sort(all.begin(), all.end(), [](const Candidate& a, const Candidate& b) {
    // Prefer larger closest approach; within 0.25 mm treat as tied and prefer shorter.
    if (std::abs(a.score.minDistanceMm - b.score.minDistanceMm) > 0.25)
      return a.score.minDistanceMm > b.score.minDistanceMm;
    return a.score.lengthMm < b.score.lengthMm;
  });
  if (static_cast<int>(all.size()) > o.keep) all.resize(static_cast<std::size_t>(o.keep));
  return all;
}

Volume trajectoryAlignedVolume(const Volume& image, const Trajectory& t, double halfWidthMm,
                               double spacingMm, double beyondTargetMm, bool localFrame) {
  // Orthonormal frame: w along the path (outward), u and v across it.
  const Vec3 w = t.outward();
  const Vec3 helper = std::abs(w.z()) < 0.9 ? Vec3::UnitZ() : Vec3::UnitY();
  const Vec3 u = helper.cross(w).normalized();
  const Vec3 v = w.cross(u);
  Mat3 dir;
  dir.col(0) = u;
  dir.col(1) = v;
  dir.col(2) = w;

  const auto nxy = static_cast<std::size_t>(std::lround(2 * halfWidthMm / spacingMm)) + 1;
  const auto nz = static_cast<std::size_t>(std::lround((t.length() + beyondTargetMm) / spacingMm)) + 1;
  // Voxel (0,0,0) sits beyondTargetMm past the target, at the corner of the cross-section.
  const Vec3 origin = t.target - beyondTargetMm * w - halfWidthMm * u - halfWidthMm * v;
  const Volume grid = Volume::create({nxy, nxy, nz}, Vec3::Constant(spacingMm), origin, dir);
  Volume out = resampleInto(image, grid, Affine3::Identity(), 0.0f);
  if (localFrame) {
    ImageType::DirectionType id;
    id.SetIdentity();
    ImageType::PointType o;
    o[0] = -halfWidthMm;
    o[1] = -halfWidthMm;
    o[2] = -beyondTargetMm;
    out.itk()->SetDirection(id);
    out.itk()->SetOrigin(o);
    out = Volume(out.itk());  // refresh cached geometry
  }
  return out;
}

}  // namespace stx
