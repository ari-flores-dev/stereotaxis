#pragma once
// Common types and coordinate-system helpers.
//
// World coordinates in stereotaxis follow ITK/DICOM: millimetres in LPS
// (+x = patient Left, +y = Posterior, +z = Superior). Neuroimaging tools
// (NIfTI, FSL, MNI atlases, Slicer's UI) usually talk in RAS, which is LPS
// with the first two axes flipped. See docs/coordinates.md.

#include <Eigen/Dense>
#include <Eigen/Geometry>

namespace stx {

using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;
using Mat4 = Eigen::Matrix4d;
using Affine3 = Eigen::Affine3d;

/// The fixed matrix that converts between LPS and RAS (it is its own inverse).
inline const Mat3& lpsRasFlip() {
  static const Mat3 m = Eigen::Vector3d(-1.0, -1.0, 1.0).asDiagonal();
  return m;
}

inline Vec3 lpsToRas(const Vec3& lps) { return lpsRasFlip() * lps; }
inline Vec3 rasToLps(const Vec3& ras) { return lpsRasFlip() * ras; }

/// Convert a 4x4 transform that maps *into* LPS so that it maps into RAS.
inline Affine3 toRasOutput(const Affine3& toLps) {
  Affine3 flip = Affine3::Identity();
  flip.linear() = lpsRasFlip();
  return flip * toLps;
}

}  // namespace stx
