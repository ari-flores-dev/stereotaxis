#pragma once
// Point-based (fiducial) registration and its error analysis.
//
// Given paired points p_i (moving) and q_i (fixed), find the rigid transform
// T(x) = R x + t minimising sum |T(p_i) - q_i|^2. This is the "orthogonal
// Procrustes" problem, solved in closed form with an SVD (Arun 1987,
// Horn 1987, Umeyama 1991). It is how a stereotactic frame's fiducials, or
// skin/bone markers, are registered to an image.
//
// Error vocabulary (Fitzpatrick, West & Maurer 1998):
//   FLE  fiducial localisation error: how badly each point was picked
//   FRE  fiducial registration error: RMS residual at the fiducials after fitting
//   TRE  target registration error:   error at a *target* (e.g. the STN), which
//        is what actually matters clinically, and is NOT the same as FRE.

#include <vector>

#include "stx/core/Types.h"

namespace stx {

struct PointRegistrationResult {
  Affine3 transform = Affine3::Identity();  // maps moving points onto fixed points
  double scale = 1.0;                       // 1 unless allowScaling
  double fre = 0.0;                         // RMS residual (mm)
  std::vector<double> residuals;            // |T(p_i) - q_i| per point (mm)
};

/// Least-squares rigid (or similarity, if allowScaling) fit of moving -> fixed.
/// Needs >= 3 non-collinear point pairs. Reflections are never returned.
PointRegistrationResult registerPoints(const std::vector<Vec3>& moving,
                                       const std::vector<Vec3>& fixed,
                                       bool allowScaling = false);

/// Expected RMS TRE at `target` for a rigid point registration with the given
/// fiducial configuration and RMS fiducial localisation error `fle`
/// (Fitzpatrick et al. 1998, eq. 46):
///
///   TRE^2(r) ~= FLE^2 / N * (1 + 1/3 * sum_k d_k^2 / f_k^2)
///
/// d_k: distance of the target from principal axis k of the fiducial cloud,
/// f_k: RMS distance of the fiducials from that axis.
double predictedTre(const std::vector<Vec3>& fiducials, const Vec3& target, double fle);

/// Expected RMS FRE for N fiducials: FRE^2 ~= (1 - 2/N) FLE^2.
double predictedFre(std::size_t n, double fle);

}  // namespace stx
