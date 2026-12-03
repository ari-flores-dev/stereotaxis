#pragma once
// A 3D scalar image (MRI, CT, ...) plus the geometry that places each voxel in
// patient space.
//
// Geometry model (identical to ITK and DICOM):
//
//     p_LPS = origin + D * diag(spacing) * idx
//
// where idx is a continuous voxel index (i, j, k), D is a 3x3 direction matrix
// whose columns are the unit vectors of the voxel axes in LPS, spacing is in mm
// and origin is the LPS position of voxel (0, 0, 0)'s centre.

#include <array>
#include <cstddef>
#include <string>

#include <itkImage.h>

#include "stx/core/Types.h"

namespace stx {

using PixelType = float;
using ImageType = itk::Image<PixelType, 3>;
using Index3 = std::array<long, 3>;
using Size3 = std::array<std::size_t, 3>;

class Volume {
 public:
  Volume() = default;
  explicit Volume(ImageType::Pointer image);

  /// Allocate a zero-filled volume with the given geometry.
  static Volume create(const Size3& size, const Vec3& spacing, const Vec3& origin,
                       const Mat3& direction = Mat3::Identity());

  bool empty() const { return !image_; }
  ImageType::Pointer itk() const { return image_; }

  // --- geometry ----------------------------------------------------------
  Size3 size() const;
  std::size_t voxelCount() const;
  Vec3 spacing() const;
  Vec3 origin() const;
  Mat3 direction() const;

  /// Continuous voxel index -> LPS (mm), as a 4x4 affine.
  Affine3 indexToLps() const;
  /// LPS (mm) -> continuous voxel index.
  Affine3 lpsToIndex() const;
  /// Continuous voxel index -> RAS (mm). Equivalent to a NIfTI sform/qform.
  Affine3 indexToRas() const;

  Vec3 indexToLps(const Vec3& idx) const { return indexToLps() * idx; }
  Vec3 lpsToIndex(const Vec3& lps) const { return lpsToIndex() * lps; }

  /// True if a continuous index lies inside the voxel grid (voxel centres span
  /// [0, n-1]; we accept the half-voxel border around them).
  bool containsIndex(const Vec3& idx) const;
  bool containsIndex(const Index3& idx) const;

  /// The 8 corners of the voxel-centre grid in LPS.
  std::array<Vec3, 8> cornersLps() const;
  /// LPS position of the grid's centre voxel.
  Vec3 centerLps() const;

  /// For world axis w (0=x, 1=y, 2=z) return the voxel axis most aligned with it.
  int voxelAxisForWorldAxis(int worldAxis) const;

  /// Three-letter orientation code, one letter per voxel axis, naming the
  /// anatomical direction that index increases toward (e.g. "LPS", "RAS", "LIP").
  std::string orientationCode() const;

  // --- voxel access ------------------------------------------------------
  PixelType at(const Index3& idx) const;
  PixelType& at(const Index3& idx);
  const PixelType* data() const;
  PixelType* data();

  /// Trilinear interpolation at an LPS point. Returns NaN outside the volume.
  double sampleLps(const Vec3& lps) const;
  /// Trilinear interpolation at a continuous index. Returns NaN outside.
  double sampleIndex(const Vec3& idx) const;

 private:
  std::size_t linear(const Index3& idx) const;
  void cacheGeometry();

  ImageType::Pointer image_;
  Size3 size_{0, 0, 0};
  Affine3 indexToLps_ = Affine3::Identity();
  Affine3 lpsToIndex_ = Affine3::Identity();
};

}  // namespace stx
