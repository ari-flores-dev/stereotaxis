#pragma once
// AC-PC (Talairach-style) coordinates, the language of classical stereotaxy.
//
// Built from three points picked on the patient's MRI:
//   AC   anterior commissure (posterior-superior edge, by the usual convention)
//   PC   posterior commissure (anterior-inferior edge)
//   MSP  any third point in the mid-sagittal plane, well above the AC-PC line
//        (e.g. on the falx or the interhemispheric fissure)
//
// Axes (right-handed, RAS-like so published targets can be typed in directly):
//   +y  anterior, along the PC -> AC line
//   +z  superior, in the mid-sagittal plane, perpendicular to y
//   +x  patient right  (x = y cross z)
// Origin: the mid-commissural point (MCP) by default, or AC or PC.
//
// Example: the classical indirect STN target is about x = +-12, y = -2,
// z = -4 mm from the MCP. Every patient differs, so these numbers are only a
// starting point to be refined on the images.

#include <string>
#include <vector>

#include "stx/core/Landmarks.h"
#include "stx/core/Types.h"

namespace stx {

enum class AcPcOrigin { MCP, AC, PC };

class AcPcFrame {
 public:
  /// All points in patient LPS mm. Throws if the points are degenerate or the
  /// AC-PC distance is implausible (outside 15..40 mm), which usually means
  /// AC and PC were swapped or mislabelled.
  AcPcFrame(const Vec3& acLps, const Vec3& pcLps, const Vec3& mspLps,
            AcPcOrigin origin = AcPcOrigin::MCP);

  /// Look up labels "AC", "PC" and "MSP" (case-insensitive) in a landmark list.
  static AcPcFrame fromLandmarks(const std::vector<Landmark>& lms,
                                 AcPcOrigin origin = AcPcOrigin::MCP);

  /// Patient LPS mm -> AC-PC mm.
  Vec3 fromLps(const Vec3& lps) const { return lpsToAcPc_ * lps; }
  /// AC-PC mm -> patient LPS mm.
  Vec3 toLps(const Vec3& acpc) const { return acPcToLps_ * acpc; }

  const Affine3& lpsToAcPc() const { return lpsToAcPc_; }
  const Affine3& acPcToLps() const { return acPcToLps_; }

  double acPcLength() const { return length_; }
  Vec3 acLps() const { return ac_; }
  Vec3 pcLps() const { return pc_; }
  Vec3 mcpLps() const { return 0.5 * (ac_ + pc_); }
  /// How far MSP was from being perpendicular-ready: angle (deg) between the
  /// AC-PC line and the AC->MSP direction. Below ~20 degrees the plane is poorly defined.
  double mspAngleDeg() const { return mspAngle_; }

 private:
  Vec3 ac_, pc_;
  double length_ = 0, mspAngle_ = 0;
  Affine3 lpsToAcPc_ = Affine3::Identity(), acPcToLps_ = Affine3::Identity();
};

/// A textbook indirect target, relative to the mid-commissural point.
struct IndirectTarget {
  std::string name;   // e.g. "STN_R"
  Vec3 acpc;          // AC-PC mm, MCP origin
  std::string note;   // where the numbers come from
};

/// Classical starting coordinates for STN, GPi and Vim (both sides), scaled
/// where the convention depends on AC-PC length (Vim). Education only.
std::vector<IndirectTarget> classicalTargets(double acPcLength);

}  // namespace stx
