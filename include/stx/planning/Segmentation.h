#pragma once
// Simple tissue segmentation and distance maps for trajectory safety.

#include <vector>

#include "stx/core/Volume.h"

namespace stx {

/// 1D k-means on intensities inside `mask` (voxels with mask >= 0.5).
/// Returns k class centres in ascending order. On a T1 MRI with k = 3 these
/// are roughly CSF < grey matter < white matter.
std::vector<double> kMeansIntensities(const Volume& image, const Volume& mask, int k = 3,
                                      int iterations = 50);

/// Binary mask (1/0) of voxels inside `mask` whose intensity is closer to
/// centres[cls] than to any other centre.
Volume classMask(const Volume& image, const Volume& mask, const std::vector<double>& centres,
                 int cls);

/// Voxel-wise mask operations on volumes sharing a grid.
Volume maskOr(const Volume& a, const Volume& b);
Volume maskAnd(const Volume& a, const Volume& b);
/// 1 where label image equals any of `labels`.
Volume labelMask(const Volume& labels, const std::vector<int>& values);
/// 1 where image >= threshold.
Volume thresholdMask(const Volume& image, float threshold);

/// Euclidean distance (mm) from every voxel to the nearest foreground voxel
/// of `mask` (0 inside). Exact (Maurer et al. 2003), honours anisotropic spacing.
Volume distanceMap(const Volume& mask);

}  // namespace stx
