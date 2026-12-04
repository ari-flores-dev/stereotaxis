#include "stx/atlas/Atlas.h"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "stx/io/ImageIO.h"

namespace stx {

Atlas::Atlas(Volume labels, std::map<int, std::string> names)
    : labels_(std::move(labels)), names_(std::move(names)) {}

std::map<int, std::string> Atlas::readLabelTable(const std::filesystem::path& tsv) {
  std::ifstream in(tsv);
  if (!in) throw std::runtime_error("Cannot open label table: " + tsv.string());
  std::map<int, std::string> out;
  std::string line;
  bool header = true;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    if (header) {  // e.g. "index\tname"
      header = false;
      continue;
    }
    std::stringstream ss(line);
    std::string idx, name;
    if (!std::getline(ss, idx, '\t') || !std::getline(ss, name, '\t'))
      throw std::runtime_error(tsv.string() + ": malformed row: " + line);
    out[std::stoi(idx)] = name;
  }
  return out;
}

Atlas Atlas::load(const std::filesystem::path& image, const std::filesystem::path& tsv) {
  return Atlas(loadVolume(image), readLabelTable(tsv));
}

std::vector<AtlasStructure> Atlas::structures() const {
  struct Acc {
    std::size_t n = 0;
    Vec3 sumIdx = Vec3::Zero();
  };
  std::map<int, Acc> acc;
  const auto sz = labels_.size();
  const PixelType* p = labels_.data();
  std::size_t i = 0;
  for (std::size_t k = 0; k < sz[2]; ++k)
    for (std::size_t j = 0; j < sz[1]; ++j)
      for (std::size_t x = 0; x < sz[0]; ++x, ++i) {
        const int l = static_cast<int>(std::lround(p[i]));
        if (l == 0) continue;
        auto& a = acc[l];
        ++a.n;
        a.sumIdx += Vec3(static_cast<double>(x), static_cast<double>(j), static_cast<double>(k));
      }

  const Vec3 sp = labels_.spacing();
  const double voxMm3 = sp.prod();
  std::vector<AtlasStructure> out;
  for (const auto& [label, a] : acc) {
    AtlasStructure s;
    s.label = label;
    const auto it = names_.find(label);
    s.name = it != names_.end() ? it->second : "label-" + std::to_string(label);
    s.voxels = a.n;
    s.volumeMm3 = static_cast<double>(a.n) * voxMm3;
    s.centroidLps = labels_.indexToLps(a.sumIdx / static_cast<double>(a.n));
    out.push_back(s);
  }
  return out;
}

std::optional<AtlasStructure> Atlas::find(const std::string& name) const {
  for (const auto& s : structures())
    if (s.name == name) return s;
  return std::nullopt;
}

std::string Atlas::nameAt(const Vec3& lps) const {
  const Vec3 idx = labels_.lpsToIndex(lps);
  const Index3 i{std::lround(idx[0]), std::lround(idx[1]), std::lround(idx[2])};
  if (!labels_.containsIndex(i)) return {};
  const int l = static_cast<int>(std::lround(labels_.at(i)));
  if (l == 0) return {};
  const auto it = names_.find(l);
  return it != names_.end() ? it->second : "label-" + std::to_string(l);
}

}  // namespace stx
