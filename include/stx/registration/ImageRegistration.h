#pragma once
// Intensity-based image registration (e.g. fusing a CT onto an MRI).
//
// CT and MRI show the same anatomy with completely different intensities, so
// we cannot compare voxel values directly. Instead we maximise their *mutual
// information*: how well knowing one image's intensity predicts the other's.
// (Wells et al. 1996; Maes et al. 1997; Mattes et al. 2003.)
//
// Transform convention (same as ITK and Slicer's "transform from parent"):
// the result maps a point in the FIXED image's patient space to the
// corresponding point in the MOVING image's patient space. That is the
// direction needed for resampling the moving image onto the fixed grid.
// Use transform.inverse() to carry points picked on the moving image (e.g. a
// CT-visible electrode tip) into the fixed image's space.

#include <functional>
#include <string>
#include <vector>

#include "stx/core/Volume.h"

namespace stx {

enum class TransformModel {
  Rigid,   // 6 DOF: 3 rotations + 3 translations. Correct for the same head.
  Affine,  // 12 DOF: adds scaling and shear. Corrects scanner distortion a bit;
           // also the first stage of atlas (MNI) registration.
};

struct RegistrationOptions {
  TransformModel model = TransformModel::Rigid;
  int histogramBins = 50;          // for Mattes MI
  double samplingFraction = 0.10;  // fraction of fixed voxels used per iteration
  int iterations = 300;            // per resolution level
  double maxStepMm = 5.0;          // largest first step, in mm of voxel motion
  double minStepMm = 1e-3;         // stop when steps shrink below this
  std::vector<unsigned> shrinkFactors{4, 2, 1};
  std::vector<double> smoothingSigmasMm{2.0, 1.0, 0.0};
  // Align centres of mass first instead of geometric centres. Off by default:
  // CT values are negative (air = -1000 HU, padding = -3024) and the scanner
  // table adds mass, so CT "centres of mass" are meaningless and trap the
  // optimizer in a wrong answer. Useful for two MRIs with very different FOVs.
  bool initializeByMoments = false;
  unsigned randomSeed = 42;         // fixed seed: repeatable up to thread-order rounding
  /// Optional progress callback: (level, iteration, metric value).
  std::function<void(int, int, double)> onIteration;
};

struct RegistrationResult {
  Affine3 fixedToMoving = Affine3::Identity();  // see the convention above
  double initialMetric = 0;  // negative MI: lower is better
  double finalMetric = 0;
  int iterationsUsed = 0;  // in the final resolution level of the final stage
  std::string stopReason;
};

/// Register `moving` onto `fixed`. For Affine, a rigid stage runs first and
/// initialises the affine stage (much more robust than affine from scratch).
RegistrationResult registerImages(const Volume& fixed, const Volume& moving,
                                  const RegistrationOptions& opts = {});

/// Resample `moving` onto `reference`'s voxel grid through `fixedToMoving`
/// (linear interpolation; `outside` for points that map outside `moving`).
Volume resampleInto(const Volume& moving, const Volume& reference,
                    const Affine3& fixedToMoving = Affine3::Identity(),
                    float outside = 0.0f, bool nearestNeighbour = false);

/// Mattes mutual information between two volumes, evaluated on `fixed`'s grid
/// with `fixedToMoving` (negated MI, as ITK reports it: lower = better aligned).
double mutualInformation(const Volume& fixed, const Volume& moving,
                         const Affine3& fixedToMoving, int bins = 50);

/// Save / load a 4x4 transform as an ITK text transform (.tfm or .txt).
/// The file opens in 3D Slicer, ANTs and SimpleITK.
void saveTransform(const Affine3& fixedToMoving, const std::string& path);
Affine3 loadTransform(const std::string& path);

/// Rotation angles (deg, about LPS x, y, z) and translation (mm) of a rigid
/// transform, for printing. Uses the Z-Y-X Euler convention.
struct RigidParams {
  Vec3 rotationDeg, translationMm;
};
RigidParams decompose(const Affine3& rigid);

}  // namespace stx
