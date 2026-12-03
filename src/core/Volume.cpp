#include "stx/core/Volume.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace stx {

Volume::Volume(ImageType::Pointer image) : image_(std::move(image)) {
  if (!image_) throw std::invalid_argument("Volume: null image");
  cacheGeometry();
}

Volume Volume::create(const Size3& size, const Vec3& spacing, const Vec3& origin,
                      const Mat3& direction) {
  auto img = ImageType::New();
  ImageType::RegionType region;
  ImageType::SizeType sz;
  for (int a = 0; a < 3; ++a) {
    if (size[a] == 0) throw std::invalid_argument("Volume::create: zero size");
    if (!(spacing[a] > 0)) throw std::invalid_argument("Volume::create: spacing must be > 0");
    sz[a] = size[a];
  }
  region.SetSize(sz);
  img->SetRegions(region);

  ImageType::SpacingType sp;
  ImageType::PointType org;
  ImageType::DirectionType dir;
  for (int r = 0; r < 3; ++r) {
    sp[r] = spacing[r];
    org[r] = origin[r];
    for (int c = 0; c < 3; ++c) dir[r][c] = direction(r, c);
  }
  img->SetSpacing(sp);
  img->SetOrigin(org);
  img->SetDirection(dir);
  img->Allocate(true);
  return Volume(img);
}

void Volume::cacheGeometry() {
  const auto region = image_->GetLargestPossibleRegion();
  if (region.GetIndex()[0] != 0 || region.GetIndex()[1] != 0 || region.GetIndex()[2] != 0) {
    // Simplifies everything downstream; ITK readers always produce index 0.
    throw std::invalid_argument("Volume: image region must start at index 0");
  }
  for (int a = 0; a < 3; ++a) size_[a] = region.GetSize()[a];

  Mat3 m = direction() * spacing().asDiagonal();
  indexToLps_ = Affine3::Identity();
  indexToLps_.linear() = m;
  indexToLps_.translation() = origin();
  lpsToIndex_ = indexToLps_.inverse();
}

Size3 Volume::size() const { return size_; }
std::size_t Volume::voxelCount() const { return size_[0] * size_[1] * size_[2]; }

Vec3 Volume::spacing() const {
  const auto s = image_->GetSpacing();
  return {s[0], s[1], s[2]};
}

Vec3 Volume::origin() const {
  const auto o = image_->GetOrigin();
  return {o[0], o[1], o[2]};
}

Mat3 Volume::direction() const {
  const auto& d = image_->GetDirection();
  Mat3 m;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) m(r, c) = d[r][c];
  return m;
}

Affine3 Volume::indexToLps() const { return indexToLps_; }
Affine3 Volume::lpsToIndex() const { return lpsToIndex_; }
Affine3 Volume::indexToRas() const { return toRasOutput(indexToLps_); }

bool Volume::containsIndex(const Vec3& idx) const {
  for (int a = 0; a < 3; ++a) {
    if (!(idx[a] >= -0.5 && idx[a] <= static_cast<double>(size_[a]) - 0.5)) return false;
  }
  return true;
}

bool Volume::containsIndex(const Index3& idx) const {
  for (int a = 0; a < 3; ++a) {
    if (idx[a] < 0 || idx[a] >= static_cast<long>(size_[a])) return false;
  }
  return true;
}

std::array<Vec3, 8> Volume::cornersLps() const {
  std::array<Vec3, 8> out;
  for (int c = 0; c < 8; ++c) {
    Vec3 idx((c & 1) ? size_[0] - 1.0 : 0.0, (c & 2) ? size_[1] - 1.0 : 0.0,
             (c & 4) ? size_[2] - 1.0 : 0.0);
    out[c] = indexToLps_ * idx;
  }
  return out;
}

Vec3 Volume::centerLps() const {
  Vec3 idx((size_[0] - 1.0) / 2.0, (size_[1] - 1.0) / 2.0, (size_[2] - 1.0) / 2.0);
  return indexToLps_ * idx;
}

int Volume::voxelAxisForWorldAxis(int worldAxis) const {
  // Pick the direction-matrix column with the largest |component| along the
  // requested world axis. For nearly axis-aligned scans this is unambiguous.
  const Mat3 d = direction();
  int best = 0;
  for (int c = 1; c < 3; ++c) {
    if (std::abs(d(worldAxis, c)) > std::abs(d(worldAxis, best))) best = c;
  }
  return best;
}

std::string Volume::orientationCode() const {
  static const char pos[3] = {'L', 'P', 'S'};
  static const char neg[3] = {'R', 'A', 'I'};
  const Mat3 d = direction();
  std::string code;
  for (int c = 0; c < 3; ++c) {
    int r;
    d.col(c).cwiseAbs().maxCoeff(&r);
    code += d(r, c) >= 0 ? pos[r] : neg[r];
  }
  return code;
}

std::size_t Volume::linear(const Index3& idx) const {
  return static_cast<std::size_t>(idx[0]) +
         size_[0] * (static_cast<std::size_t>(idx[1]) +
                     size_[1] * static_cast<std::size_t>(idx[2]));
}

PixelType Volume::at(const Index3& idx) const { return data()[linear(idx)]; }
PixelType& Volume::at(const Index3& idx) { return data()[linear(idx)]; }
const PixelType* Volume::data() const { return image_->GetBufferPointer(); }
PixelType* Volume::data() { return image_->GetBufferPointer(); }

double Volume::sampleLps(const Vec3& lps) const { return sampleIndex(lpsToIndex_ * lps); }

double Volume::sampleIndex(const Vec3& idx) const {
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  if (!containsIndex(idx)) return nan;

  // Clamp into [0, n-1] so the half-voxel border samples the edge voxel.
  long i0[3];
  double t[3];
  for (int a = 0; a < 3; ++a) {
    const double hi = static_cast<double>(size_[a]) - 1.0;
    const double x = std::min(std::max(idx[a], 0.0), hi);
    i0[a] = static_cast<long>(std::floor(x));
    if (i0[a] >= static_cast<long>(size_[a]) - 1) i0[a] = std::max(0L, static_cast<long>(size_[a]) - 2);
    t[a] = size_[a] > 1 ? x - static_cast<double>(i0[a]) : 0.0;
  }

  double result = 0.0;
  for (int c = 0; c < 8; ++c) {
    Index3 p{i0[0] + (c & 1), i0[1] + ((c >> 1) & 1), i0[2] + ((c >> 2) & 1)};
    double w = 1.0;
    for (int a = 0; a < 3; ++a) {
      const long bit = (c >> a) & 1;
      if (size_[a] == 1) {
        if (bit) { w = 0.0; break; }
        p[a] = 0;
        continue;
      }
      w *= bit ? t[a] : 1.0 - t[a];
    }
    if (w != 0.0) result += w * at(p);
  }
  return result;
}

}  // namespace stx
