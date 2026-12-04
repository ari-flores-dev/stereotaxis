// Synthetic multi-modal registration: the "moving" image is a rigidly moved
// copy of the fixed image with *inverted, remapped* intensities (so a
// same-intensity metric would fail and mutual information must do the work).

#include <cmath>

#include "check.h"
#include "stx/io/ImageIO.h"
#include "stx/registration/ImageRegistration.h"

using namespace stx;

namespace {

// A lumpy "head": ellipsoid with three internal blobs of different intensity,
// asymmetric so the registration has a unique answer.
float phantom(const Vec3& p) {
  auto inside = [&](const Vec3& c, const Vec3& r) {
    return ((p - c).array() / r.array()).matrix().squaredNorm() <= 1.0;
  };
  float v = 0.0f;
  if (inside(Vec3(0, 0, 0), Vec3(30, 38, 32))) v = 40.0f;
  if (inside(Vec3(10, -12, 6), Vec3(9, 7, 8))) v = 90.0f;
  if (inside(Vec3(-13, 8, -4), Vec3(6, 12, 6))) v = 140.0f;
  if (inside(Vec3(3, 18, 14), Vec3(5, 5, 5))) v = 200.0f;
  return v;
}

Volume makeFixed() {
  Volume v = Volume::create({48, 56, 48}, Vec3(1.5, 1.5, 1.5), Vec3(-35.25, -41.25, -35.25));
  const auto sz = v.size();
  for (long k = 0; k < static_cast<long>(sz[2]); ++k)
    for (long j = 0; j < static_cast<long>(sz[1]); ++j)
      for (long i = 0; i < static_cast<long>(sz[0]); ++i)
        v.at({i, j, k}) = phantom(v.indexToLps(Vec3(i, j, k)));
  return v;
}

}  // namespace

int main() {
  const Volume fixed = makeFixed();

  // Ground truth: fixed point x maps to moving point T(x).
  Affine3 truth = Affine3::Identity();
  truth.linear() = (Eigen::AngleAxisd(0.12, Vec3::UnitZ()) * Eigen::AngleAxisd(-0.08, Vec3::UnitX()))
                       .toRotationMatrix();
  truth.translation() = Vec3(6.0, -4.0, 3.0);

  // Moving image = fixed resampled through truth^-1, on a different, coarser,
  // anisotropic grid, with a nonlinear intensity remap (CT-vs-MR style).
  Volume movingGrid = Volume::create({40, 46, 22}, Vec3(2.0, 2.0, 3.5), Vec3(-36, -42, -37));
  Volume moving = resampleInto(fixed, movingGrid, truth.inverse());
  for (std::size_t i = 0; i < moving.voxelCount(); ++i) {
    const float x = moving.data()[i];
    moving.data()[i] = 1000.0f - 3.0f * x + 0.01f * x * x;
  }

  RegistrationOptions opts;
  opts.samplingFraction = 0.25;
  opts.shrinkFactors = {2, 1};
  opts.smoothingSigmasMm = {2.0, 0.0};
  const auto res = registerImages(fixed, moving, opts);

  // Compare the recovered and true mappings at points across the head.
  double worst = 0.0;
  for (const Vec3& p : {Vec3(0, 0, 0), Vec3(20, 20, 20), Vec3(-20, 25, -15), Vec3(10, -30, 5)})
    worst = std::max(worst, (res.fixedToMoving * p - truth * p).norm());
  std::cout << "max mapping error " << worst << " mm, MI " << res.initialMetric << " -> "
            << res.finalMetric << ", " << res.iterationsUsed << " iterations\n";
  CHECK(worst < 1.0);  // sub-voxel (voxels are 1.5-3.5 mm)
  CHECK(res.finalMetric < res.initialMetric);
  CHECK_NEAR(res.fixedToMoving.linear().determinant(), 1.0, 1e-6);

  // Transform file round trip.
  const auto tfm = (check::tmpDir() / "t.tfm").string();
  saveTransform(res.fixedToMoving, tfm);
  CHECK_NEAR((loadTransform(tfm).matrix() - res.fixedToMoving.matrix()).norm(), 0.0, 1e-9);

  // Decompose a known rotation.
  Affine3 rz = Affine3::Identity();
  rz.linear() = Eigen::AngleAxisd(0.5, Vec3::UnitZ()).toRotationMatrix();
  CHECK_NEAR(decompose(rz).rotationDeg.z(), 0.5 * 180.0 / 3.14159265358979323846, 1e-9);
  return check::finish();
}
