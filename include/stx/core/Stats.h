#pragma once
// Intensity statistics used for display defaults, modality guesses and
// simple segmentation thresholds.

#include <vector>

#include "stx/core/Volume.h"

namespace stx {

struct IntensityStats {
  double min = 0, max = 0, mean = 0, stddev = 0;
  double p01 = 0, p50 = 0, p99 = 0;  // 1st, 50th, 99th percentiles
};

IntensityStats computeStats(const Volume& v);

/// Fixed-width histogram over [lo, hi]; values outside are clamped to the end bins.
std::vector<double> histogram(const Volume& v, int bins, double lo, double hi);

/// Otsu's threshold: the intensity that best splits the histogram into two
/// classes by maximising between-class variance. Good for "head vs. air".
double otsuThreshold(const Volume& v, int bins = 256);

enum class Modality { Unknown, CT, MR };

/// Heuristic: CT data in Hounsfield units contains air near -1000 HU.
Modality guessModality(const IntensityStats& s);
const char* toString(Modality m);

}  // namespace stx
