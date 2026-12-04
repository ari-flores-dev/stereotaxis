// Geometry: our Eigen index<->world maps must agree with ITK's own.

#include <cmath>

#include "check.h"
#include "stx/core/Volume.h"

using namespace stx;

namespace {

// An oblique, anisotropic grid like a tilted CT acquisition.
Mat3 obliqueDirection() {
  return (Eigen::AngleAxisd(0.3, Vec3::UnitZ()) * Eigen::AngleAxisd(-0.2, Vec3::UnitX()))
      .toRotationMatrix();
}

void testMatchesItk() {
  const Volume v = Volume::create({20, 30, 10}, Vec3(0.5, 0.8, 2.5), Vec3(-40, 12, 7.5),
                                  obliqueDirection());
  const Vec3 idx(3.25, 17.5, 6.0);
  ImageType::PointType p;
  itk::ContinuousIndex<double, 3> ci;
  for (int a = 0; a < 3; ++a) ci[a] = idx[a];
  v.itk()->TransformContinuousIndexToPhysicalPoint(ci, p);
  CHECK_VEC_NEAR(v.indexToLps(idx), Vec3(p[0], p[1], p[2]), 1e-9);
  CHECK_VEC_NEAR(v.lpsToIndex(v.indexToLps(idx)), idx, 1e-9);
}

void testRasConversion() {
  const Volume v = Volume::create({4, 4, 4}, Vec3(1, 1, 1), Vec3(10, 20, 30));
  // Voxel (0,0,0) sits at LPS (10,20,30) == RAS (-10,-20,30).
  CHECK_VEC_NEAR(v.indexToRas() * Vec3::Zero(), Vec3(-10, -20, 30), 1e-12);
  CHECK_VEC_NEAR(lpsToRas(rasToLps(Vec3(1, 2, 3))), Vec3(1, 2, 3), 1e-12);
}

void testOrientation() {
  CHECK(Volume::create({2, 2, 2}, Vec3::Ones(), Vec3::Zero()).orientationCode() == "LPS");
  // NIfTI-style RAS storage: i toward Right, j toward Anterior.
  const Mat3 ras = Vec3(-1, -1, 1).asDiagonal();
  CHECK(Volume::create({2, 2, 2}, Vec3::Ones(), Vec3::Zero(), ras).orientationCode() == "RAS");
  // Sagittal acquisition: i -> A, j -> I, k -> L.
  Mat3 sag;
  sag << 0, 0, 1,
        -1, 0, 0,
         0, -1, 0;
  const Volume s = Volume::create({2, 2, 2}, Vec3::Ones(), Vec3::Zero(), sag);
  CHECK(s.orientationCode() == "AIL");
  CHECK(s.voxelAxisForWorldAxis(0) == 2);  // world x (L/R) is voxel k
  CHECK(s.voxelAxisForWorldAxis(2) == 1);  // world z (S/I) is voxel j
}

void testTrilinear() {
  // f(i,j,k) = 2i + 3j - k + 5 is linear, so trilinear interpolation is exact.
  Volume v = Volume::create({6, 5, 4}, Vec3(1.2, 0.7, 2.0), Vec3(3, -4, 1), obliqueDirection());
  auto f = [](const Vec3& x) { return 2 * x[0] + 3 * x[1] - x[2] + 5; };
  for (long k = 0; k < 4; ++k)
    for (long j = 0; j < 5; ++j)
      for (long i = 0; i < 6; ++i) v.at({i, j, k}) = static_cast<float>(f(Vec3(i, j, k)));

  for (const Vec3 idx : {Vec3(0, 0, 0), Vec3(2.5, 1.25, 0.75), Vec3(5, 4, 3), Vec3(4.9, 0.1, 2.2)})
    CHECK_NEAR(v.sampleIndex(idx), f(idx), 1e-4);
  CHECK_NEAR(v.sampleLps(v.indexToLps(Vec3(1.5, 2.5, 1.5))), f(Vec3(1.5, 2.5, 1.5)), 1e-4);
  // Half-voxel border clamps to the edge voxel; beyond that is outside.
  CHECK_NEAR(v.sampleIndex(Vec3(-0.4, 0, 0)), f(Vec3(0, 0, 0)), 1e-4);
  CHECK(std::isnan(v.sampleIndex(Vec3(-0.6, 0, 0))));
  CHECK(std::isnan(v.sampleIndex(Vec3(0, 0, 3.6))));
}

void testSingleSlice() {
  Volume v = Volume::create({3, 3, 1}, Vec3::Ones(), Vec3::Zero());
  v.at({1, 1, 0}) = 4.0f;
  v.at({2, 1, 0}) = 8.0f;
  CHECK_NEAR(v.sampleIndex(Vec3(1.5, 1, 0)), 6.0, 1e-6);
  CHECK_NEAR(v.sampleIndex(Vec3(1.5, 1, 0.3)), 6.0, 1e-6);
}

void testCorners() {
  const Volume v = Volume::create({11, 21, 31}, Vec3(1, 1, 1), Vec3(0, 0, 0));
  CHECK_VEC_NEAR(v.centerLps(), Vec3(5, 10, 15), 1e-12);
  CHECK_VEC_NEAR(v.cornersLps()[7], Vec3(10, 20, 30), 1e-12);
}

void testInvalid() {
  CHECK_THROWS(Volume::create({0, 1, 1}, Vec3::Ones(), Vec3::Zero()));
  CHECK_THROWS(Volume::create({1, 1, 1}, Vec3(1, 0, 1), Vec3::Zero()));
}

}  // namespace

int main() {
  testMatchesItk();
  testRasConversion();
  testOrientation();
  testTrilinear();
  testSingleSlice();
  testCorners();
  testInvalid();
  return check::finish();
}
