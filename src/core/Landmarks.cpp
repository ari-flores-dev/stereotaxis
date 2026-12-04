#include "stx/core/Landmarks.h"

#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace stx {
namespace {

constexpr const char* kHeader = "label,x_lps,y_lps,z_lps";

void writeRow(std::ostream& os, const Landmark& lm) {
  if (lm.label.find_first_of(",\n\r") != std::string::npos)
    throw std::invalid_argument("Landmark label may not contain commas or newlines: " + lm.label);
  os << lm.label << std::setprecision(10) << ',' << lm.lps.x() << ',' << lm.lps.y() << ','
     << lm.lps.z() << '\n';
}

}  // namespace

std::vector<Landmark> loadLandmarks(const std::filesystem::path& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open landmarks file: " + path.string());
  std::vector<Landmark> out;
  std::string line;
  bool sawHeader = false;
  int lineNo = 0;
  while (std::getline(in, line)) {
    ++lineNo;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty() || line[0] == '#') continue;
    if (!sawHeader) {
      if (line != kHeader)
        throw std::runtime_error(path.string() + ": expected header '" + kHeader + "'");
      sawHeader = true;
      continue;
    }
    std::stringstream ss(line);
    Landmark lm;
    std::string x, y, z;
    if (!std::getline(ss, lm.label, ',') || !std::getline(ss, x, ',') ||
        !std::getline(ss, y, ',') || !std::getline(ss, z, ','))
      throw std::runtime_error(path.string() + ":" + std::to_string(lineNo) + ": malformed row");
    try {
      lm.lps = Vec3(std::stod(x), std::stod(y), std::stod(z));
    } catch (const std::exception&) {
      throw std::runtime_error(path.string() + ":" + std::to_string(lineNo) + ": bad number");
    }
    out.push_back(std::move(lm));
  }
  return out;
}

void saveLandmarks(const std::filesystem::path& path, const std::vector<Landmark>& lms) {
  std::ofstream out(path);
  if (!out) throw std::runtime_error("Cannot write landmarks file: " + path.string());
  out << kHeader << '\n';
  for (const auto& lm : lms) writeRow(out, lm);
}

void appendLandmark(const std::filesystem::path& path, const Landmark& lm) {
  const bool needHeader =
      !std::filesystem::exists(path) || std::filesystem::file_size(path) == 0;
  std::ofstream out(path, std::ios::app);
  if (!out) throw std::runtime_error("Cannot write landmarks file: " + path.string());
  if (needHeader) out << kHeader << '\n';
  writeRow(out, lm);
}

}  // namespace stx
