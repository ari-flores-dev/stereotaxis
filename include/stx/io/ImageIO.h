#pragma once
// Loading and saving volumes. Supported: NIfTI (.nii, .nii.gz), NRRD (.nrrd,
// .nhdr), MetaImage (.mha, .mhd) and DICOM series (pass the directory).

#include <filesystem>
#include <string>
#include <vector>

#include "stx/core/Volume.h"

namespace stx {

struct DicomSeriesInfo {
  std::string uid;
  std::size_t fileCount = 0;
};

/// Load a volume from a file, or from a DICOM directory (first series found
/// unless seriesUid is given). Pixel values are converted to float; CT values
/// come out in Hounsfield units because ITK applies rescale slope/intercept.
Volume loadVolume(const std::filesystem::path& path, const std::string& seriesUid = {});

/// List the DICOM series in a directory (recursively).
std::vector<DicomSeriesInfo> listDicomSeries(const std::filesystem::path& dir);

/// Save a volume; the format is chosen from the file extension.
void saveVolume(const Volume& v, const std::filesystem::path& path, bool compress = true);

}  // namespace stx
