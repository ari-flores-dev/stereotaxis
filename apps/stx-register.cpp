// stx-register: fuse a moving image (e.g. CT) onto a fixed image (e.g. MRI).
//
//   stx-register FIXED MOVING [--affine] [--out transform.tfm]
//                [--resampled moving_in_fixed.nii.gz]
//                [--check-landmarks fixed.csv moving.csv]
//                [--init transform.tfm]
//
// Prints the transform, the mutual information before/after, and, if you give
// matching landmarks picked on both images, the residual error at each one.
// That residual is the honest measure of registration accuracy.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>

#include "stx/core/Landmarks.h"
#include "stx/io/ImageIO.h"
#include "stx/registration/ImageRegistration.h"

namespace {

int usage() {
  std::cerr << "usage: stx-register FIXED MOVING [--affine] [--out T.tfm] [--resampled OUT]\n"
               "                    [--check-landmarks FIXED.csv MOVING.csv] [--iterations N]\n"
               "                    [--sampling FRACTION] [--quiet]\n";
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) return usage();
  const std::string fixedPath = argv[1], movingPath = argv[2];
  std::string out = "transform.tfm", resampled, lmFixed, lmMoving;
  bool quiet = false;
  stx::RegistrationOptions opts;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--affine") opts.model = stx::TransformModel::Affine;
    else if (a == "--out" && i + 1 < argc) out = argv[++i];
    else if (a == "--resampled" && i + 1 < argc) resampled = argv[++i];
    else if (a == "--check-landmarks" && i + 2 < argc) {
      lmFixed = argv[++i];
      lmMoving = argv[++i];
    } else if (a == "--iterations" && i + 1 < argc) opts.iterations = std::stoi(argv[++i]);
    else if (a == "--sampling" && i + 1 < argc) opts.samplingFraction = std::stod(argv[++i]);
    else if (a == "--step" && i + 1 < argc) opts.maxStepMm = std::stod(argv[++i]);
    else if (a == "--init-moments") opts.initializeByMoments = true;
    else if (a == "--quiet") quiet = true;
    else return usage();
  }

  try {
    const stx::Volume fixed = stx::loadVolume(fixedPath);
    const stx::Volume moving = stx::loadVolume(movingPath);
    if (!quiet) {
      opts.onIteration = [](int level, int it, double value) {
        if (it % 10 == 0)
          std::cout << "  level " << level << "  iter " << std::setw(4) << it << "  -MI "
                    << std::setprecision(5) << value << '\n';
      };
    }

    std::cout << "Registering " << movingPath << " -> " << fixedPath << " ("
              << (opts.model == stx::TransformModel::Rigid ? "rigid" : "rigid + affine") << ")\n";
    const auto t0 = std::chrono::steady_clock::now();
    const auto res = stx::registerImages(fixed, moving, opts);
    const double secs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    std::cout << std::fixed << std::setprecision(4) << "\nDone in " << std::setprecision(1)
              << secs << " s, " << res.iterationsUsed << " iterations (" << res.stopReason
              << ")\n"
              << std::setprecision(4) << "Mutual information (-MI, lower = better): "
              << res.initialMetric << " -> " << res.finalMetric << '\n';

    const auto p = stx::decompose(res.fixedToMoving);
    std::cout << "Fixed -> moving transform (LPS mm):\n" << res.fixedToMoving.matrix() << '\n'
              << std::setprecision(2) << "  rotation    (" << p.rotationDeg.transpose()
              << ") deg about x, y, z\n"
              << "  translation (" << p.translationMm.transpose() << ") mm\n";
    if (opts.model == stx::TransformModel::Affine) {
      Eigen::JacobiSVD<stx::Mat3> svd(res.fixedToMoving.linear());
      std::cout << "  scale factors (" << svd.singularValues().transpose() << ")\n";
    }

    stx::saveTransform(res.fixedToMoving, out);
    std::cout << "Wrote " << out << " (ITK format; opens in 3D Slicer)\n";

    if (!resampled.empty()) {
      const float outside = static_cast<float>(
          std::min<double>(0.0, *std::min_element(moving.data(), moving.data() + moving.voxelCount())));
      stx::saveVolume(stx::resampleInto(moving, fixed, res.fixedToMoving, outside), resampled);
      std::cout << "Wrote " << resampled << " (moving image on the fixed grid)\n";
    }

    if (!lmFixed.empty()) {
      const auto f = stx::loadLandmarks(lmFixed), m = stx::loadLandmarks(lmMoving);
      std::cout << "\nLandmark check (moving landmark mapped into fixed space vs. fixed landmark):\n";
      double sum = 0;
      int n = 0;
      for (const auto& lf : f) {
        for (const auto& lm : m) {
          if (lm.label != lf.label) continue;
          const double e = (res.fixedToMoving.inverse() * lm.lps - lf.lps).norm();
          std::cout << "  " << std::setw(12) << std::left << lf.label << std::right << e << " mm\n";
          sum += e * e;
          ++n;
        }
      }
      if (n) std::cout << "  RMS over " << n << " landmarks: " << std::sqrt(sum / n) << " mm\n";
      else std::cout << "  no labels in common\n";
    }
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
