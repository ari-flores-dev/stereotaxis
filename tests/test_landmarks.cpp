#include "check.h"
#include "stx/core/Landmarks.h"

using namespace stx;

int main() {
  const auto path = check::tmpDir() / "landmarks.csv";
  std::filesystem::remove(path);
  appendLandmark(path, {"AC", Vec3(0.5, -1.25, 2.0)});
  appendLandmark(path, {"PC", Vec3(0.4, 24.75, 1.5)});
  const auto lms = loadLandmarks(path);
  CHECK(lms.size() == 2);
  CHECK(lms[0].label == "AC");
  CHECK_VEC_NEAR(lms[1].lps, Vec3(0.4, 24.75, 1.5), 1e-9);

  saveLandmarks(path, {{"target", Vec3(-12, 3, -4)}});
  CHECK(loadLandmarks(path).size() == 1);
  CHECK_THROWS(saveLandmarks(path, {{"bad,label", Vec3::Zero()}}));
  return check::finish();
}
