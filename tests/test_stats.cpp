#include "check.h"
#include "stx/core/Stats.h"

using namespace stx;

int main() {
  // Two-class volume: 60% "air" at 0, 40% "tissue" at 100.
  Volume v = Volume::create({10, 10, 10}, Vec3::Ones(), Vec3::Zero());
  for (long k = 0; k < 10; ++k)
    for (long j = 0; j < 10; ++j)
      for (long i = 0; i < 10; ++i) v.at({i, j, k}) = k < 6 ? 0.0f : 100.0f;

  const auto s = computeStats(v);
  CHECK_NEAR(s.min, 0, 1e-9);
  CHECK_NEAR(s.max, 100, 1e-9);
  CHECK_NEAR(s.mean, 40, 1e-6);
  CHECK_NEAR(s.stddev, std::sqrt(0.6 * 0.4 * 100 * 100 * 1000.0 / 999.0), 1e-3);
  CHECK(s.p01 < 1.0);
  CHECK(s.p99 > 99.0);

  const double t = otsuThreshold(v);
  CHECK(t > 0.0 && t < 100.0);
  CHECK(guessModality(s) == Modality::MR);

  // CT-like: air at -1000 HU, bone at +1000 HU.
  v.at({0, 0, 0}) = -1000.0f;
  v.at({1, 0, 0}) = 1000.0f;
  CHECK(guessModality(computeStats(v)) == Modality::CT);

  // Constant image: degenerate but must not crash.
  Volume c = Volume::create({3, 3, 3}, Vec3::Ones(), Vec3::Zero());
  CHECK_NEAR(otsuThreshold(c), 0.0, 1e-12);
  return check::finish();
}
