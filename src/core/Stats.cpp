#include "stx/core/Stats.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace stx {

IntensityStats computeStats(const Volume& v) {
  if (v.empty() || v.voxelCount() == 0) throw std::invalid_argument("computeStats: empty volume");
  const std::size_t n = v.voxelCount();
  const PixelType* p = v.data();

  IntensityStats s;
  s.min = s.max = p[0];
  // Welford's algorithm: numerically stable single-pass mean/variance.
  double mean = 0.0, m2 = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double x = p[i];
    s.min = std::min(s.min, x);
    s.max = std::max(s.max, x);
    const double d = x - mean;
    mean += d / static_cast<double>(i + 1);
    m2 += d * (x - mean);
  }
  s.mean = mean;
  s.stddev = n > 1 ? std::sqrt(m2 / static_cast<double>(n - 1)) : 0.0;

  // Percentiles from a fine histogram (exact sorting of 100M voxels is wasteful).
  constexpr int kBins = 4096;
  const auto h = histogram(v, kBins, s.min, s.max);
  const double width = (s.max - s.min) / kBins;
  auto percentile = [&](double q) {
    const double target = q * static_cast<double>(n);
    double cum = 0.0;
    for (int b = 0; b < kBins; ++b) {
      cum += h[b];
      if (cum >= target) return s.min + (b + 0.5) * width;
    }
    return s.max;
  };
  if (s.max > s.min) {
    s.p01 = percentile(0.01);
    s.p50 = percentile(0.50);
    s.p99 = percentile(0.99);
  } else {
    s.p01 = s.p50 = s.p99 = s.min;
  }
  return s;
}

std::vector<double> histogram(const Volume& v, int bins, double lo, double hi) {
  if (bins <= 0) throw std::invalid_argument("histogram: bins must be > 0");
  std::vector<double> h(static_cast<std::size_t>(bins), 0.0);
  const double scale = hi > lo ? bins / (hi - lo) : 0.0;
  const PixelType* p = v.data();
  for (std::size_t i = 0, n = v.voxelCount(); i < n; ++i) {
    int b = static_cast<int>((p[i] - lo) * scale);
    b = std::clamp(b, 0, bins - 1);
    h[static_cast<std::size_t>(b)] += 1.0;
  }
  return h;
}

double otsuThreshold(const Volume& v, int bins) {
  const auto s = computeStats(v);
  if (s.max <= s.min) return s.min;
  const auto h = histogram(v, bins, s.min, s.max);
  const double width = (s.max - s.min) / bins;

  double total = 0.0, sumAll = 0.0;
  for (int b = 0; b < bins; ++b) {
    total += h[b];
    sumAll += b * h[b];
  }

  double wB = 0.0, sumB = 0.0, bestVar = -1.0;
  int bestBin = 0;
  for (int b = 0; b < bins; ++b) {
    wB += h[b];
    if (wB == 0.0) continue;
    const double wF = total - wB;
    if (wF == 0.0) break;
    sumB += b * h[b];
    const double mB = sumB / wB;
    const double mF = (sumAll - sumB) / wF;
    const double between = wB * wF * (mB - mF) * (mB - mF);
    if (between > bestVar) {
      bestVar = between;
      bestBin = b;
    }
  }
  // Threshold sits at the upper edge of the last "background" bin.
  return s.min + (bestBin + 1) * width;
}

Modality guessModality(const IntensityStats& s) {
  if (s.min <= -500.0 && s.max >= 300.0) return Modality::CT;
  if (s.min >= -1.0) return Modality::MR;
  return Modality::Unknown;
}

const char* toString(Modality m) {
  switch (m) {
    case Modality::CT: return "CT";
    case Modality::MR: return "MR";
    default: return "unknown";
  }
}

}  // namespace stx
