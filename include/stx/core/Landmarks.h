#pragma once
// Named points in patient space (e.g. AC, PC, a target, an entry point).
// Stored as CSV in LPS millimetres so they stay valid for any image of the
// same patient in the same scanner space.

#include <filesystem>
#include <string>
#include <vector>

#include "stx/core/Types.h"

namespace stx {

struct Landmark {
  std::string label;
  Vec3 lps = Vec3::Zero();
};

/// CSV columns: label,x_lps,y_lps,z_lps (header line required, '#' lines ignored).
std::vector<Landmark> loadLandmarks(const std::filesystem::path& path);
void saveLandmarks(const std::filesystem::path& path, const std::vector<Landmark>& lms);
/// Append one landmark, writing the header first if the file is new or empty.
void appendLandmark(const std::filesystem::path& path, const Landmark& lm);

}  // namespace stx
