// Trajectory geometry, distance maps, path scoring and the planner, on a
// synthetic head with a "ventricle" the planner must steer around.

#include <cmath>

#include "check.h"
#include "stx/planning/Segmentation.h"
#include "stx/planning/Trajectory.h"

using namespace stx;

namespace {

// An axis-aligned AC-PC frame: AC at RAS (0, 13, 0), PC at RAS (0, -13, 0).
AcPcFrame straightFrame() {
  return AcPcFrame(rasToLps(Vec3(0, 13, 0)), rasToLps(Vec3(0, -13, 0)), rasToLps(Vec3(0, 0, 50)));
}

void testAngles() {
  const AcPcFrame f = straightFrame();
  const Vec3 target = rasToLps(Vec3(12, -2, -4));  // right STN-ish
  for (double sg : {45.0, 60.0, 75.0})
    for (double cr : {-5.0, 0.0, 15.0, 30.0}) {
      const Vec3 dir = directionFromAngles({sg, cr}, f, +1);
      const Trajectory t{target, target + 70.0 * dir};
      const auto a = anglesInAcPc(t, f);
      CHECK_NEAR(a.sagittalDeg, sg, 1e-9);
      CHECK_NEAR(a.coronalDeg, cr, 1e-9);
    }
  // Straight up from a right-sided target: sagittal 90, coronal 0.
  const Trajectory up{target, target + rasToLps(Vec3(0, 0, 60))};
  CHECK_NEAR(anglesInAcPc(up, f).sagittalDeg, 90.0, 1e-9);
  CHECK_NEAR(anglesInAcPc(up, f).coronalDeg, 0.0, 1e-9);
  // Tilted toward the patient's right (lateral for a right target) = positive coronal.
  const Trajectory lat{target, target + rasToLps(Vec3(20, 0, 60))};
  CHECK(anglesInAcPc(lat, f).coronalDeg > 0);
  // Same tilt for a LEFT target is medial = negative coronal.
  const Vec3 left = rasToLps(Vec3(-12, -2, -4));
  const Trajectory med{left, left + rasToLps(Vec3(20, 0, 60))};
  CHECK(anglesInAcPc(med, f).coronalDeg < 0);
}

void testDistanceMap() {
  Volume m = Volume::create({21, 21, 21}, Vec3(1, 1, 2), Vec3(-10, -10, -20));
  m.at({10, 10, 10}) = 1;  // a single risk voxel at LPS (0,0,0)
  const Volume d = distanceMap(m);
  CHECK_NEAR(d.at({10, 10, 10}), 0.0, 1e-6);
  CHECK_NEAR(d.at({13, 10, 10}), 3.0, 1e-4);   // 3 voxels in x = 3 mm
  CHECK_NEAR(d.at({10, 10, 12}), 4.0, 1e-4);   // 2 voxels in z = 4 mm (anisotropic)
  CHECK_NEAR(d.at({13, 14, 10}), 5.0, 1e-4);   // 3-4-5
}

void testKMeans() {
  Volume img = Volume::create({30, 10, 10}, Vec3::Ones(), Vec3::Zero());
  Volume mask = Volume::create({30, 10, 10}, Vec3::Ones(), Vec3::Zero());
  for (long k = 0; k < 10; ++k)
    for (long j = 0; j < 10; ++j)
      for (long i = 0; i < 30; ++i) {
        img.at({i, j, k}) = i < 10 ? 20.0f + (j % 3) : i < 20 ? 60.0f + (j % 3) : 100.0f + (j % 3);
        mask.at({i, j, k}) = 1;
      }
  const auto c = kMeansIntensities(img, mask, 3);
  CHECK(c.size() == 3);
  CHECK_NEAR(c[0], 21.0, 0.5);
  CHECK_NEAR(c[1], 61.0, 0.5);
  CHECK_NEAR(c[2], 101.0, 0.5);
  const Volume csf = classMask(img, mask, c, 0);
  CHECK(csf.at({5, 5, 5}) == 1.0f && csf.at({15, 5, 5}) == 0.0f);
}

void testPlannerAvoidsRisk() {
  // 1 mm head: a ball of radius 70 mm centred at the origin.
  const std::size_t n = 161;
  Volume head = Volume::create({n, n, n}, Vec3::Ones(), Vec3(-80, -80, -80));
  Volume risk = Volume::create({n, n, n}, Vec3::Ones(), Vec3(-80, -80, -80));
  const Vec3 target = rasToLps(Vec3(12, -2, -4));
  // The "ventricle": a slab directly above the target, blocking vertical paths.
  const Vec3 blockCentre = target + rasToLps(Vec3(0, -3, 25));
  for (long k = 0; k < static_cast<long>(n); ++k)
    for (long j = 0; j < static_cast<long>(n); ++j)
      for (long i = 0; i < static_cast<long>(n); ++i) {
        const Vec3 p = head.indexToLps(Vec3(i, j, k));
        head.at({i, j, k}) = p.norm() <= 70.0 ? 1.0f : 0.0f;
        const Vec3 q = (p - blockCentre).cwiseAbs();
        risk.at({i, j, k}) = (q.x() <= 8 && q.y() <= 10 && q.z() <= 3) ? 1.0f : 0.0f;
      }
  const Volume dist = distanceMap(risk);
  const AcPcFrame f = straightFrame();

  // A vertical path goes straight through the block.
  const Trajectory vertical{target, target + rasToLps(Vec3(0, 0, 60))};
  CHECK_NEAR(scorePath(dist, vertical).minDistanceMm, 0.0, 1e-6);

  PlannerOptions o;
  o.stepDeg = 5.0;
  const auto best = planTrajectories(target, +1, f, dist, head, &head, o);
  CHECK(!best.empty());
  if (!best.empty()) {
    const auto& c = best.front();
    std::cout << "best: sagittal " << c.angles.sagittalDeg << ", coronal " << c.angles.coronalDeg
              << ", min distance " << c.score.minDistanceMm << " mm, length " << c.score.lengthMm << " mm\n";
    CHECK(c.score.minDistanceMm > 5.0);
    // Entry lies on the head surface.
    CHECK_NEAR(c.trajectory.entry.norm(), 70.0, 1.5);
    // Scores are sorted.
    for (std::size_t i = 1; i < best.size(); ++i)
      CHECK(best[i - 1].score.minDistanceMm >= best[i].score.minDistanceMm - 0.25);
  }

  // Probe's-eye volume: k = (beyond + depth) / spacing; centre column follows the path.
  const Trajectory t = best.empty() ? vertical : best.front().trajectory;
  Volume ramp = Volume::create({n, n, n}, Vec3::Ones(), Vec3(-80, -80, -80));
  for (long k = 0; k < static_cast<long>(n); ++k)
    for (long j = 0; j < static_cast<long>(n); ++j)
      for (long i = 0; i < static_cast<long>(n); ++i)
        ramp.at({i, j, k}) = static_cast<float>((ramp.indexToLps(Vec3(i, j, k)) - t.target).norm());
  const Volume pe = trajectoryAlignedVolume(ramp, t, 10.0, 1.0, 5.0);
  const auto s = pe.size();
  CHECK(s[0] == 21 && s[1] == 21);
  // Centre of slice k=5 is the target (distance 0); k=25 is 20 mm out along the path.
  CHECK_NEAR(pe.at({10, 10, 5}), 0.0, 0.6);
  CHECK_NEAR(pe.at({10, 10, 25}), 20.0, 0.6);
  CHECK_VEC_NEAR(pe.indexToLps(Vec3(10, 10, 5)), t.target, 1e-9);
}

}  // namespace

int main() {
  testAngles();
  testDistanceMap();
  testKMeans();
  testPlannerAvoidsRisk();
  return check::finish();
}
