#include <random>

#include "check.h"
#include "stx/registration/PointRegistration.h"

using namespace stx;

namespace {

Affine3 knownRigid() {
  Affine3 t = Affine3::Identity();
  t.linear() = (Eigen::AngleAxisd(0.4, Vec3(1, 2, 3).normalized())).toRotationMatrix();
  t.translation() = Vec3(12.5, -7.0, 30.0);
  return t;
}

// Points shaped roughly like frame fiducials around a head.
std::vector<Vec3> fiducials() {
  return {Vec3(-80, -60, 20), Vec3(80, -60, 20), Vec3(-80, 60, 20), Vec3(80, 60, 20),
          Vec3(-80, 0, -40),  Vec3(80, 0, -40),  Vec3(0, -90, 60),  Vec3(0, 90, 60)};
}

void testExactRecovery() {
  const auto p = fiducials();
  std::vector<Vec3> q;
  for (const auto& x : p) q.push_back(knownRigid() * x);
  const auto r = registerPoints(p, q);
  CHECK_NEAR((r.transform.matrix() - knownRigid().matrix()).norm(), 0.0, 1e-9);
  CHECK_NEAR(r.fre, 0.0, 1e-9);
  CHECK_NEAR(r.transform.linear().determinant(), 1.0, 1e-12);
}

void testMatchesEigenUmeyama() {
  std::mt19937 rng(7);
  std::normal_distribution<double> noise(0.0, 0.5);
  const auto p = fiducials();
  std::vector<Vec3> q;
  for (const auto& x : p) q.push_back(knownRigid() * x + Vec3(noise(rng), noise(rng), noise(rng)));
  const auto r = registerPoints(p, q);

  Eigen::Matrix<double, 3, Eigen::Dynamic> src(3, p.size()), dst(3, p.size());
  for (std::size_t i = 0; i < p.size(); ++i) {
    src.col(static_cast<Eigen::Index>(i)) = p[i];
    dst.col(static_cast<Eigen::Index>(i)) = q[i];
  }
  const Mat4 ref = Eigen::umeyama(src, dst, false);
  CHECK_NEAR((r.transform.matrix() - ref).norm(), 0.0, 1e-9);
  CHECK(r.fre > 0.1 && r.fre < 1.5);
}

void testScaling() {
  const auto p = fiducials();
  std::vector<Vec3> q;
  for (const auto& x : p) q.push_back(1.07 * (knownRigid().linear() * x) + Vec3(1, 2, 3));
  const auto r = registerPoints(p, q, true);
  CHECK_NEAR(r.scale, 1.07, 1e-9);
  CHECK_NEAR(r.fre, 0.0, 1e-9);
}

void testNoReflection() {
  // A mirrored point set: the best *proper* rotation must still be returned.
  const auto p = fiducials();
  std::vector<Vec3> q;
  for (const auto& x : p) q.push_back(Vec3(-x.x(), x.y(), x.z()));
  const auto r = registerPoints(p, q);
  CHECK_NEAR(r.transform.linear().determinant(), 1.0, 1e-9);
  CHECK(r.fre > 1.0);
}

void testDegenerate() {
  CHECK_THROWS(registerPoints({Vec3(0, 0, 0), Vec3(1, 0, 0)}, {Vec3(0, 0, 0), Vec3(1, 0, 0)}));
  const std::vector<Vec3> line{Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(2, 0, 0)};
  CHECK_THROWS(registerPoints(line, line));
}

void testTrePrediction() {
  // Monte Carlo check of Fitzpatrick's formula: perturb fiducials by FLE,
  // register, measure error at a deep target, compare RMS to the prediction.
  const auto p = fiducials();
  const Vec3 target(12, -15, -5);  // roughly STN-deep inside the fiducial cloud
  const double fle = 0.6;
  std::mt19937 rng(1234);
  std::normal_distribution<double> n(0.0, fle / std::sqrt(3.0));  // per-axis sigma
  double sumTre = 0.0, sumFre = 0.0;
  const int trials = 4000;
  for (int t = 0; t < trials; ++t) {
    std::vector<Vec3> noisy;
    for (const auto& x : p) noisy.push_back(x + Vec3(n(rng), n(rng), n(rng)));
    const auto r = registerPoints(noisy, p);
    sumTre += (r.transform * target - target).squaredNorm();
    sumFre += r.fre * r.fre;
  }
  const double tre = std::sqrt(sumTre / trials), fre = std::sqrt(sumFre / trials);
  CHECK_NEAR(tre, predictedTre(p, target, fle), 0.03);
  CHECK_NEAR(fre, predictedFre(p.size(), fle), 0.03);
  // TRE grows as the target moves away from the fiducials' centre.
  CHECK(predictedTre(p, Vec3(0, 0, 200), fle) > predictedTre(p, Vec3(0, 0, 0), fle));
}

}  // namespace

int main() {
  testExactRecovery();
  testMatchesEigenUmeyama();
  testScaling();
  testNoReflection();
  testDegenerate();
  testTrePrediction();
  return check::finish();
}
