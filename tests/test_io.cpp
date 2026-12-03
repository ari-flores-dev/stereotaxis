// Round-trip through every file format and make sure geometry survives.
// NIfTI is the interesting one: it stores RAS internally, ITK converts to LPS.

#include "check.h"
#include "stx/io/ImageIO.h"

using namespace stx;

int main() {
  const Mat3 dir =
      (Eigen::AngleAxisd(0.25, Vec3::UnitY()) * Eigen::AngleAxisd(0.1, Vec3::UnitZ()))
          .toRotationMatrix();
  Volume v = Volume::create({7, 9, 5}, Vec3(0.9, 1.1, 3.0), Vec3(-12.5, 30.25, -8.0), dir);
  for (long k = 0; k < 5; ++k)
    for (long j = 0; j < 9; ++j)
      for (long i = 0; i < 7; ++i) v.at({i, j, k}) = static_cast<float>(i + 10 * j + 100 * k);

  for (const char* name : {"rt.nii.gz", "rt.nii", "rt.nrrd", "rt.mha"}) {
    const auto path = check::tmpDir() / name;
    saveVolume(v, path);
    const Volume r = loadVolume(path);
    CHECK(r.size() == v.size());
    CHECK_VEC_NEAR(r.spacing(), v.spacing(), 1e-5);
    CHECK_VEC_NEAR(r.origin(), v.origin(), 1e-4);
    CHECK_NEAR((r.direction() - v.direction()).norm(), 0.0, 1e-5);
    CHECK_NEAR(r.at({3, 4, 2}), v.at({3, 4, 2}), 0.0);
    const Vec3 idx(1.5, 2.5, 3.5);
    CHECK_VEC_NEAR(r.indexToLps(idx), v.indexToLps(idx), 1e-4);
    if (check::failures()) std::cerr << "  (format " << name << ")\n";
  }

  CHECK_THROWS(loadVolume(check::tmpDir() / "does-not-exist.nii.gz"));
  return check::finish();
}
