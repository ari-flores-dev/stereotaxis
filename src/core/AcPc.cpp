#include "stx/core/AcPc.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>

namespace stx {

AcPcFrame::AcPcFrame(const Vec3& acLps, const Vec3& pcLps, const Vec3& mspLps, AcPcOrigin origin)
    : ac_(acLps), pc_(pcLps) {
  // Work in RAS so the resulting axes read naturally (x right, y anterior, z up).
  const Vec3 ac = lpsToRas(acLps), pc = lpsToRas(pcLps), msp = lpsToRas(mspLps);

  const Vec3 pcToAc = ac - pc;
  length_ = pcToAc.norm();
  if (length_ < 15.0 || length_ > 40.0)
    throw std::invalid_argument("AC-PC distance " + std::to_string(length_) +
                                " mm is implausible (expected ~23-28 mm). Check the AC/PC labels.");
  const Vec3 y = pcToAc / length_;

  const Vec3 acToMsp = msp - ac;
  if (acToMsp.norm() < 5.0) throw std::invalid_argument("MSP point is too close to AC");
  mspAngle_ = std::acos(std::clamp(std::abs(acToMsp.normalized().dot(y)), 0.0, 1.0)) * 180.0 / 3.14159265358979323846;
  if (mspAngle_ < 10.0)
    throw std::invalid_argument("MSP point is nearly on the AC-PC line; pick a point well above it");

  // Gram-Schmidt: z is the part of AC->MSP perpendicular to y.
  Vec3 z = acToMsp - acToMsp.dot(y) * y;
  z.normalize();
  if (z.z() < 0) z = -z;  // MSP below the AC-PC line: still point z superior
  const Vec3 x = y.cross(z);

  Vec3 originRas;
  switch (origin) {
    case AcPcOrigin::AC: originRas = ac; break;
    case AcPcOrigin::PC: originRas = pc; break;
    default: originRas = 0.5 * (ac + pc); break;
  }

  // acpc = R^T (ras - o), with R's columns = x, y, z expressed in RAS.
  Mat3 r;
  r.col(0) = x;
  r.col(1) = y;
  r.col(2) = z;
  Affine3 acPcToRas = Affine3::Identity();
  acPcToRas.linear() = r;
  acPcToRas.translation() = originRas;

  Affine3 rasToLps = Affine3::Identity();
  rasToLps.linear() = lpsRasFlip();
  acPcToLps_ = rasToLps * acPcToRas;
  lpsToAcPc_ = acPcToLps_.inverse();
}

AcPcFrame AcPcFrame::fromLandmarks(const std::vector<Landmark>& lms, AcPcOrigin origin) {
  auto find = [&](const char* want) -> Vec3 {
    for (const auto& lm : lms) {
      std::string l = lm.label;
      std::transform(l.begin(), l.end(), l.begin(), [](unsigned char c) { return std::toupper(c); });
      if (l == want) return lm.lps;
    }
    throw std::invalid_argument(std::string("landmark '") + want + "' not found");
  };
  return AcPcFrame(find("AC"), find("PC"), find("MSP"), origin);
}

std::vector<IndirectTarget> classicalTargets(double acPcLength) {
  // Typical textbook values (e.g. Starr 2002; Benabid; Hariz). They differ by
  // centre and by author; treat them only as a starting point for direct
  // targeting on MRI.
  const double vimY = -acPcLength / 2.0 + 0.25 * acPcLength;  // 25% of AC-PC anterior to PC
  std::vector<IndirectTarget> t;
  for (int side : {+1, -1}) {
    const std::string s = side > 0 ? "_R" : "_L";
    t.push_back({"STN" + s, Vec3(side * 12.0, -2.0, -4.0),
                 "12 mm lateral, 2 mm posterior, 4 mm inferior to MCP"});
    t.push_back({"GPi" + s, Vec3(side * 20.0, 2.0, -4.0),
                 "20 mm lateral, 2 mm anterior, 4 mm inferior to MCP"});
    t.push_back({"Vim" + s, Vec3(side * 14.0, vimY, 0.0),
                 "14 mm lateral, 25% of AC-PC length anterior to PC, on the AC-PC plane"});
  }
  return t;
}

}  // namespace stx
