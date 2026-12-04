#include "stx/planning/Segmentation.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <itkSignedMaurerDistanceMapImageFilter.h>

namespace stx {
namespace {

void requireSameGrid(const Volume& a, const Volume& b) {
  if (a.size() != b.size() || (a.spacing() - b.spacing()).norm() > 1e-4 ||
      (a.origin() - b.origin()).norm() > 1e-3)
    throw std::invalid_argument("volumes must share the same voxel grid");
}

Volume like(const Volume& v) { return Volume::create(v.size(), v.spacing(), v.origin(), v.direction()); }

int nearest(const std::vector<double>& c, double x) {
  int best = 0;
  for (int i = 1; i < static_cast<int>(c.size()); ++i)
    if (std::abs(x - c[i]) < std::abs(x - c[best])) best = i;
  return best;
}

}  // namespace

std::vector<double> kMeansIntensities(const Volume& image, const Volume& mask, int k, int iterations) {
  requireSameGrid(image, mask);
  if (k < 2) throw std::invalid_argument("kMeansIntensities: k must be >= 2");
  std::vector<float> x;
  for (std::size_t i = 0; i < image.voxelCount(); ++i)
    if (mask.data()[i] >= 0.5f) x.push_back(image.data()[i]);
  if (x.size() < static_cast<std::size_t>(k)) throw std::invalid_argument("kMeansIntensities: mask too small");

  // Initialise centres at evenly spaced quantiles (deterministic).
  std::vector<float> sorted = x;
  std::sort(sorted.begin(), sorted.end());
  std::vector<double> c(static_cast<std::size_t>(k));
  for (int i = 0; i < k; ++i)
    c[i] = sorted[static_cast<std::size_t>((i + 0.5) / k * (sorted.size() - 1))];

  for (int it = 0; it < iterations; ++it) {
    std::vector<double> sum(k, 0.0);
    std::vector<std::size_t> n(k, 0);
    for (float v : x) {
      const int j = nearest(c, v);
      sum[j] += v;
      ++n[j];
    }
    double moved = 0;
    for (int j = 0; j < k; ++j) {
      if (n[j] == 0) continue;
      const double nc = sum[j] / static_cast<double>(n[j]);
      moved = std::max(moved, std::abs(nc - c[j]));
      c[j] = nc;
    }
    if (moved < 1e-6) break;
  }
  std::sort(c.begin(), c.end());
  return c;
}

Volume classMask(const Volume& image, const Volume& mask, const std::vector<double>& centres, int cls) {
  requireSameGrid(image, mask);
  Volume out = like(image);
  for (std::size_t i = 0; i < image.voxelCount(); ++i)
    out.data()[i] = (mask.data()[i] >= 0.5f && nearest(centres, image.data()[i]) == cls) ? 1.0f : 0.0f;
  return out;
}

Volume maskOr(const Volume& a, const Volume& b) {
  requireSameGrid(a, b);
  Volume out = like(a);
  for (std::size_t i = 0; i < a.voxelCount(); ++i)
    out.data()[i] = (a.data()[i] >= 0.5f || b.data()[i] >= 0.5f) ? 1.0f : 0.0f;
  return out;
}

Volume maskAnd(const Volume& a, const Volume& b) {
  requireSameGrid(a, b);
  Volume out = like(a);
  for (std::size_t i = 0; i < a.voxelCount(); ++i)
    out.data()[i] = (a.data()[i] >= 0.5f && b.data()[i] >= 0.5f) ? 1.0f : 0.0f;
  return out;
}

Volume labelMask(const Volume& labels, const std::vector<int>& values) {
  Volume out = like(labels);
  for (std::size_t i = 0; i < labels.voxelCount(); ++i) {
    const int l = static_cast<int>(std::lround(labels.data()[i]));
    out.data()[i] = std::find(values.begin(), values.end(), l) != values.end() ? 1.0f : 0.0f;
  }
  return out;
}

Volume thresholdMask(const Volume& image, float threshold) {
  Volume out = like(image);
  for (std::size_t i = 0; i < image.voxelCount(); ++i)
    out.data()[i] = image.data()[i] >= threshold ? 1.0f : 0.0f;
  return out;
}

Volume distanceMap(const Volume& mask) {
  bool any = false;
  for (std::size_t i = 0; i < mask.voxelCount() && !any; ++i) any = mask.data()[i] >= 0.5f;
  if (!any) {
    Volume out = like(mask);
    std::fill(out.data(), out.data() + out.voxelCount(), std::numeric_limits<float>::max());
    return out;
  }
  // Maurer's filter needs a binary image with the foreground value set explicitly.
  Volume bin = thresholdMask(mask, 0.5f);
  using F = itk::SignedMaurerDistanceMapImageFilter<ImageType, ImageType>;
  auto f = F::New();
  f->SetInput(bin.itk());
  f->SetBackgroundValue(0.0f);
  f->SetInsideIsPositive(false);
  f->SetSquaredDistance(false);
  f->SetUseImageSpacing(true);
  f->Update();
  ImageType::Pointer out = f->GetOutput();
  out->DisconnectPipeline();
  Volume d(out);
  // Signed: negative inside. We want 0 inside, distance outside.
  for (std::size_t i = 0; i < d.voxelCount(); ++i) d.data()[i] = std::max(0.0f, d.data()[i]);
  return d;
}

}  // namespace stx
