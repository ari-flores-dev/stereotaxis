#include "stx/io/ImageIO.h"

#include <algorithm>
#include <stdexcept>

#include <itkGDCMImageIO.h>
#include <itkGDCMSeriesFileNames.h>
#include <itkImageFileReader.h>
#include <itkImageFileWriter.h>
#include <itkImageSeriesReader.h>

namespace stx {
namespace fs = std::filesystem;

namespace {

itk::GDCMSeriesFileNames::Pointer makeSeriesNames(const fs::path& dir) {
  auto names = itk::GDCMSeriesFileNames::New();
  names->SetUseSeriesDetails(true);
  names->SetRecursive(true);
  names->SetDirectory(dir.string());
  return names;
}

Volume loadDicomSeries(const fs::path& dir, const std::string& seriesUid) {
  auto names = makeSeriesNames(dir);
  const auto& uids = names->GetSeriesUIDs();
  if (uids.empty()) throw std::runtime_error("No DICOM series found in " + dir.string());

  std::string uid = seriesUid.empty() ? uids.front() : seriesUid;
  if (!seriesUid.empty() && std::find(uids.begin(), uids.end(), seriesUid) == uids.end())
    throw std::runtime_error("DICOM series " + seriesUid + " not found in " + dir.string());

  auto reader = itk::ImageSeriesReader<ImageType>::New();
  reader->SetImageIO(itk::GDCMImageIO::New());
  reader->SetFileNames(names->GetFileNames(uid));
  reader->Update();
  return Volume(reader->GetOutput());
}

}  // namespace

std::vector<DicomSeriesInfo> listDicomSeries(const fs::path& dir) {
  auto names = makeSeriesNames(dir);
  std::vector<DicomSeriesInfo> out;
  for (const auto& uid : names->GetSeriesUIDs())
    out.push_back({uid, names->GetFileNames(uid).size()});
  return out;
}

Volume loadVolume(const fs::path& path, const std::string& seriesUid) {
  if (!fs::exists(path)) throw std::runtime_error("No such file or directory: " + path.string());
  try {
    if (fs::is_directory(path)) return loadDicomSeries(path, seriesUid);
    auto reader = itk::ImageFileReader<ImageType>::New();
    reader->SetFileName(path.string());
    reader->Update();
    return Volume(reader->GetOutput());
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error("Failed to read " + path.string() + ": " + e.GetDescription());
  }
}

void saveVolume(const Volume& v, const fs::path& path, bool compress) {
  if (v.empty()) throw std::invalid_argument("saveVolume: empty volume");
  try {
    auto writer = itk::ImageFileWriter<ImageType>::New();
    writer->SetFileName(path.string());
    writer->SetInput(v.itk());
    writer->SetUseCompression(compress);
    writer->Update();
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error("Failed to write " + path.string() + ": " + e.GetDescription());
  }
}

}  // namespace stx
