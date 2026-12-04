#include "stx/registration/PointRegistration.h"

#include <cmath>
#include <stdexcept>

#include <Eigen/SVD>

namespace stx {

PointRegistrationResult registerPoints(const std::vector<Vec3>& moving,
                                       const std::vector<Vec3>& fixed, bool allowScaling) {
  const std::size_t n = moving.size();
  if (n != fixed.size()) throw std::invalid_argument("registerPoints: point counts differ");
  if (n < 3) throw std::invalid_argument("registerPoints: need at least 3 point pairs");

  // 1. Centroids.
  Vec3 cp = Vec3::Zero(), cq = Vec3::Zero();
  for (std::size_t i = 0; i < n; ++i) {
    cp += moving[i];
    cq += fixed[i];
  }
  cp /= static_cast<double>(n);
  cq /= static_cast<double>(n);

  // 2. Cross-covariance H = sum (p_i - cp)(q_i - cq)^T.
  Mat3 h = Mat3::Zero();
  double varP = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const Vec3 a = moving[i] - cp, b = fixed[i] - cq;
    h += a * b.transpose();
    varP += a.squaredNorm();
  }

  // 3. H = U S V^T; the optimal rotation is R = V diag(1,1,d) U^T where d
  //    corrects a reflection (det = -1) into the nearest proper rotation.
  Eigen::JacobiSVD<Mat3> svd(h, Eigen::ComputeFullU | Eigen::ComputeFullV);
  const Vec3 s = svd.singularValues();
  if (s[1] < 1e-9 * std::max(1.0, s[0]))
    throw std::invalid_argument("registerPoints: points are collinear or coincident");
  const Mat3 u = svd.matrixU(), v = svd.matrixV();
  const double d = (v * u.transpose()).determinant() < 0 ? -1.0 : 1.0;
  const Mat3 r = v * Vec3(1.0, 1.0, d).asDiagonal() * u.transpose();

  // 4. Scale (Umeyama): trace(S D) / var(p).
  double scale = 1.0;
  if (allowScaling) scale = (s[0] + s[1] + d * s[2]) / varP;

  PointRegistrationResult res;
  res.scale = scale;
  res.transform = Affine3::Identity();
  res.transform.linear() = scale * r;
  res.transform.translation() = cq - scale * r * cp;

  double sum = 0.0;
  res.residuals.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double e = (res.transform * moving[i] - fixed[i]).norm();
    res.residuals.push_back(e);
    sum += e * e;
  }
  res.fre = std::sqrt(sum / static_cast<double>(n));
  return res;
}

double predictedTre(const std::vector<Vec3>& fiducials, const Vec3& target, double fle) {
  const std::size_t n = fiducials.size();
  if (n < 3) throw std::invalid_argument("predictedTre: need at least 3 fiducials");
  Vec3 c = Vec3::Zero();
  for (const auto& p : fiducials) c += p;
  c /= static_cast<double>(n);

  // Principal axes of the fiducial configuration.
  Mat3 cov = Mat3::Zero();
  for (const auto& p : fiducials) cov += (p - c) * (p - c).transpose();
  Eigen::SelfAdjointEigenSolver<Mat3> eig(cov);
  const Mat3 axes = eig.eigenvectors();  // columns

  const Vec3 r = target - c;
  double sum = 0.0;
  for (int k = 0; k < 3; ++k) {
    const Vec3 ak = axes.col(k);
    // Squared distance from axis k = |x|^2 - (x . a_k)^2.
    const double dk2 = r.squaredNorm() - std::pow(r.dot(ak), 2);
    double fk2 = 0.0;
    for (const auto& p : fiducials) {
      const Vec3 x = p - c;
      fk2 += x.squaredNorm() - std::pow(x.dot(ak), 2);
    }
    fk2 /= static_cast<double>(n);
    if (fk2 < 1e-12) throw std::invalid_argument("predictedTre: degenerate (collinear) fiducials");
    sum += dk2 / fk2;
  }
  return std::sqrt(fle * fle / static_cast<double>(n) * (1.0 + sum / 3.0));
}

double predictedFre(std::size_t n, double fle) {
  if (n < 3) throw std::invalid_argument("predictedFre: need at least 3 fiducials");
  return fle * std::sqrt(1.0 - 2.0 / static_cast<double>(n));
}

}  // namespace stx
