#pragma once
// Straight-line trajectories (electrode / biopsy needle) and their safety.
//
// A trajectory runs from an ENTRY point on the skull to a TARGET deep in the
// brain. Safety is judged by how close the path comes to structures to avoid,
// summarised by a distance map: for every voxel, the distance in mm to the
// nearest "risk" voxel (CSF in sulci and ventricles, as a proxy for the
// vessels that run in them; real planning adds vessel imaging).

#include <vector>

#include "stx/core/AcPc.h"
#include "stx/core/Volume.h"

namespace stx {

struct Trajectory {
  Vec3 target = Vec3::Zero();  // LPS mm
  Vec3 entry = Vec3::Zero();   // LPS mm

  double length() const { return (entry - target).norm(); }
  /// Unit vector from target toward entry.
  Vec3 outward() const { return (entry - target).normalized(); }
  /// Point at `depth` mm from the target toward the entry.
  Vec3 at(double depth) const { return target + depth * outward(); }
};

/// Angles describing a trajectory in AC-PC space, as reported in DBS papers:
///   sagittalDeg  angle from the AC-PC line (anterior) in the sagittal plane;
///                90 = straight up, smaller = entry further forward
///   coronalDeg   angle from vertical in the coronal plane; positive = entry
///                lateral to the target (away from the midline)
struct TrajectoryAngles {
  double sagittalDeg = 0, coronalDeg = 0;
};
TrajectoryAngles anglesInAcPc(const Trajectory& t, const AcPcFrame& frame);
/// Inverse: outward unit direction (LPS) for given angles at a target on
/// side `side` (+1 = patient right, -1 = left, decides what "lateral" means).
Vec3 directionFromAngles(const TrajectoryAngles& a, const AcPcFrame& frame, int side);

struct PathScore {
  double minDistanceMm = 0;     // closest approach to any risk voxel
  double depthAtMinMm = 0;      // where along the path (mm from target)
  double meanDistanceMm = 0;
  double lengthMm = 0;
  std::vector<double> profile;  // distance at each sample, target -> entry
  /// Safety margin after subtracting the device radius. < 0 means the
  /// device itself would touch a risk structure.
  double clearanceMm(double deviceRadiusMm) const { return minDistanceMm - deviceRadiusMm; }
};

/// Sample `distance` along the path every `stepMm`, from `skipNearTargetMm`
/// beyond the target up to the entry, counting only samples where
/// `insideMask` (if given) is >= 0.5. Typically insideMask = brain mask, so
/// CSF outside the brain (under the skull) does not count.
PathScore scorePath(const Volume& distance, const Trajectory& t, const Volume* insideMask = nullptr,
                    double stepMm = 0.5, double skipNearTargetMm = 0.0);

/// March from `target` along `dir` until leaving `headMask` (>= 0.5 = head)
/// for at least `gapMm`. Returns the last inside point (the skin/skull entry).
/// Returns false if the head is never left within maxLengthMm.
bool findEntry(const Volume& headMask, const Vec3& target, const Vec3& dir, Vec3& entry,
               double maxLengthMm = 150.0, double stepMm = 0.5, double gapMm = 3.0);

struct PlannerOptions {
  double sagittalMinDeg = 35, sagittalMaxDeg = 80;   // typical frontal precoronal entries
  double coronalMinDeg = -5, coronalMaxDeg = 35;
  double stepDeg = 2.5;
  double deviceRadiusMm = 0.65;                      // 1.3 mm DBS lead
  double skipNearTargetMm = 2.0;                     // the target itself is allowed
  int keep = 10;                                     // best N candidates returned
};

struct Candidate {
  Trajectory trajectory;
  TrajectoryAngles angles;
  PathScore score;
};

/// Exhaustive search over entry angles for the trajectory whose closest
/// approach to risk structures is largest (ties broken by shorter length).
std::vector<Candidate> planTrajectories(const Vec3& target, int side, const AcPcFrame& frame,
                                        const Volume& distance, const Volume& headMask,
                                        const Volume* brainMask, const PlannerOptions& opts = {});

/// Resample `image` on a grid aligned with the trajectory: k runs from the
/// target (k = 0) outward along the path, and i, j span a square cross-section
/// of `halfWidthMm`. In this volume the "axial" view is the probe's-eye view
/// and the other two views contain the whole path.
///
/// With localFrame = true the result's geometry is rewritten to *trajectory
/// coordinates*: identity direction, target at (0, 0, 0), z = depth along the
/// path toward the entry (mm), x and y across it. Any viewer then shows it
/// straight on. Ignore the viewer's L/R/A/P letters for this volume, because
/// they don't apply.
Volume trajectoryAlignedVolume(const Volume& image, const Trajectory& t, double halfWidthMm = 30.0,
                               double spacingMm = 0.5, double beyondTargetMm = 10.0,
                               bool localFrame = false);

}  // namespace stx
