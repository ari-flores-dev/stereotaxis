#pragma once
// A labelled (segmentation) atlas: an integer label image plus a table of
// label names, e.g. MASSP (Bazin et al. 2020), which outlines STN, GPi, GPe,
// red nucleus, substantia nigra, thalamus, AC and PC in MNI152 2009c space.

#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "stx/core/Volume.h"

namespace stx {

struct AtlasStructure {
  int label = 0;
  std::string name;
  std::size_t voxels = 0;
  double volumeMm3 = 0;
  Vec3 centroidLps = Vec3::Zero();
};

class Atlas {
 public:
  Atlas() = default;
  /// `labels`: label image; `names`: label value -> name.
  Atlas(Volume labels, std::map<int, std::string> names);

  /// Load a label image and a TSV with columns "index<TAB>name" (header line
  /// required), the format TemplateFlow and BIDS use.
  static Atlas load(const std::filesystem::path& image, const std::filesystem::path& tsv);
  static std::map<int, std::string> readLabelTable(const std::filesystem::path& tsv);

  const Volume& labels() const { return labels_; }
  const std::map<int, std::string>& names() const { return names_; }

  /// Per-structure voxel count, volume and centroid (in the label image's space).
  /// Structures with zero voxels are omitted.
  std::vector<AtlasStructure> structures() const;
  std::optional<AtlasStructure> find(const std::string& name) const;
  /// Name of the structure at an LPS point, or "" for background/outside.
  std::string nameAt(const Vec3& lps) const;

  /// Same names, different label image (e.g. after warping to a patient).
  Atlas withLabels(Volume labels) const { return Atlas(std::move(labels), names_); }

 private:
  Volume labels_;
  std::map<int, std::string> names_;
};

}  // namespace stx
