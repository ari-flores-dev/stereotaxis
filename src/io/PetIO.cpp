#include "stx/io/PetIO.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>

#include <gdcmAttribute.h>
#include <gdcmReader.h>
#include <gdcmSequenceOfItems.h>
#include <gdcmTrace.h>
#include <itkGDCMImageIO.h>
#include <itkGDCMSeriesFileNames.h>
#include <itkImageFileReader.h>
#include <itkImageIOFactory.h>
#include <itkImageSeriesReader.h>

namespace stx {
namespace fs = std::filesystem;

namespace {

constexpr double kNaN = PetInfo::kUnknown;

std::string lower(std::string s) {
  for (auto& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}

std::string trim(const std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return {};
  return s.substr(b, s.find_last_not_of(" \t\r\n") - b + 1);
}

double toNumber(const std::string& s) {
  try {
    std::size_t used = 0;
    const std::string t = trim(s);
    const double v = std::stod(t, &used);
    return used == t.size() ? v : kNaN;
  } catch (...) {
    return kNaN;
  }
}

// ---------------------------------------------------------------------------
// Minimal JSON lookups for BIDS sidecars.
// shortcut: finds top-level-looking "Key": value pairs by text search, without a
// real parser; fine for flat BIDS sidecars, switch to nlohmann/json if we ever
// need nested objects.
// ---------------------------------------------------------------------------
struct Json {
  std::string text;

  // Position just after `"key" :`, or npos.
  std::size_t valueAt(const std::string& key) const {
    const std::string quoted = "\"" + key + "\"";
    for (auto p = text.find(quoted); p != std::string::npos; p = text.find(quoted, p + 1)) {
      auto q = text.find_first_not_of(" \t\r\n", p + quoted.size());
      if (q != std::string::npos && text[q] == ':')
        return text.find_first_not_of(" \t\r\n", q + 1);
    }
    return std::string::npos;
  }
  bool has(const std::string& key) const { return valueAt(key) != std::string::npos; }

  double number(const std::string& key) const {
    const auto p = valueAt(key);
    if (p == std::string::npos) return kNaN;
    const auto e = text.find_first_of(",}\n", p);
    return toNumber(text.substr(p, e - p));
  }
  std::string string(const std::string& key) const {
    const auto p = valueAt(key);
    if (p == std::string::npos || text[p] != '"') return {};
    return text.substr(p + 1, text.find('"', p + 1) - p - 1);
  }
  bool boolean(const std::string& key, bool fallback) const {
    const auto p = valueAt(key);
    if (p == std::string::npos) return fallback;
    if (text.compare(p, 4, "true") == 0) return true;
    if (text.compare(p, 5, "false") == 0) return false;
    return fallback;
  }
  std::vector<double> numbers(const std::string& key) const {
    std::vector<double> out;
    const auto p = valueAt(key);
    if (p == std::string::npos || text[p] != '[') return out;
    std::stringstream ss(text.substr(p + 1, text.find(']', p) - p - 1));
    for (std::string item; std::getline(ss, item, ',');) out.push_back(toNumber(item));
    return out;
  }
};

double doseUnitToBq(const std::string& unit) {
  static const std::map<std::string, double> f{
      {"bq", 1.0},      {"kbq", 1e3},     {"mbq", 1e6},       {"gbq", 1e9},
      {"ci", 3.7e10},   {"mci", 3.7e7},   {"uci", 3.7e4},     {"\xc2\xb5" "ci", 3.7e4}};
  const auto it = f.find(lower(trim(unit)));
  return it == f.end() ? kNaN : it->second;
}

// ---------------------------------------------------------------------------
// A PET source: its metadata plus a way to fetch any one 3D frame.
// ---------------------------------------------------------------------------
struct Source {
  PetInfo info;
  std::function<Volume(int)> frame;
};

Source openNifti(const fs::path& path) {
  using Image4 = itk::Image<float, 4>;
  Source src;

  auto io = itk::ImageIOFactory::CreateImageIO(path.string().c_str(),
                                               itk::ImageIOFactory::IOFileModeEnum::ReadMode);
  if (!io) throw std::runtime_error("Unrecognised image format: " + path.string());
  io->SetFileName(path.string());
  io->ReadImageInformation();
  const unsigned nDims = io->GetNumberOfDimensions();
  if (nDims < 3 || nDims > 4)
    throw std::runtime_error(path.string() + " is " + std::to_string(nDims) +
                             "D; PET must be 3D or 4D");
  const int nFrames = nDims == 4 ? static_cast<int>(io->GetDimensions(3)) : 1;

  // BIDS sidecar: same name with .json instead of .nii / .nii.gz.
  std::string base = path.string();
  for (const char* ext : {".nii.gz", ".nii", ".nrrd", ".mha", ".mhd"})
    if (base.size() > std::strlen(ext) && base.compare(base.size() - std::strlen(ext),
                                                      std::string::npos, ext) == 0) {
      base.resize(base.size() - std::strlen(ext));
      break;
    }
  const fs::path sidecar = base + ".json";

  PetInfo& info = src.info;
  info.frames.assign(nFrames, PetFrame{kNaN, 0});
  if (fs::exists(sidecar)) {
    std::ifstream in(sidecar);
    std::stringstream ss;
    ss << in.rdbuf();
    const Json j{ss.str()};
    info.units = j.string("Units");
    info.tracer = j.string("TracerName");
    if (info.tracer.empty()) info.tracer = j.string("Radiopharmaceutical");
    info.radionuclide = j.string("TracerRadionuclide");
    info.halfLifeS = j.number("RadionuclideHalfLife");  // written by dcm2niix
    if (std::isnan(info.halfLifeS)) info.halfLifeS = radionuclideHalfLifeS(info.radionuclide);
    info.injectedDoseBq =
        j.number("InjectedRadioactivity") * doseUnitToBq(j.string("InjectedRadioactivityUnits"));
    info.weightKg = j.number("BodyWeight");  // not in the BIDS spec (it lives in
                                              // participants.tsv) but some converters add it
    double injection = j.number("InjectionStart");  // relative to TimeZero
    if (std::isnan(injection)) injection = 0;
    info.decayCorrected = j.boolean("ImageDecayCorrected", true);
    if (info.decayCorrected) info.decayReferenceS = j.number("ImageDecayCorrectionTime") - injection;

    const auto starts = j.numbers("FrameTimesStart");
    const auto durs = j.numbers("FrameDuration");
    if (!starts.empty() && static_cast<int>(starts.size()) != nFrames)
      throw std::runtime_error(sidecar.string() + ": FrameTimesStart has " +
                               std::to_string(starts.size()) + " entries but the image has " +
                               std::to_string(nFrames) + " frames");
    for (int t = 0; t < nFrames; ++t) {
      if (t < static_cast<int>(starts.size())) info.frames[t].startS = starts[t] - injection;
      if (t < static_cast<int>(durs.size())) info.frames[t].durationS = durs[t];
    }
  }

  // Read lazily (a dynamic scan can be ~1 GB as float) and once.
  // shortcut: reads the whole 4D image into memory as float; stream frames with
  // an ExtractImageFilter if files grow past what RAM allows.
  auto image = std::make_shared<Image4::Pointer>();
  src.frame = [path, image](int t) {
    if (!*image) {
      auto reader = itk::ImageFileReader<Image4>::New();
      reader->SetFileName(path.string());
      reader->Update();
      *image = reader->GetOutput();
    }
    const Image4& im = **image;
    const auto sz = im.GetLargestPossibleRegion().GetSize();
    Mat3 dir;
    Vec3 sp, org;
    for (int r = 0; r < 3; ++r) {
      sp[r] = im.GetSpacing()[r];
      org[r] = im.GetOrigin()[r];
      for (int c = 0; c < 3; ++c) dir(r, c) = im.GetDirection()[r][c];
    }
    Volume v = Volume::create({sz[0], sz[1], sz[2]}, sp, org, dir);
    const std::size_t n = v.voxelCount();
    std::copy_n(im.GetBufferPointer() + n * static_cast<std::size_t>(t), n, v.data());
    return v;
  };
  return src;
}

// --- DICOM ---------------------------------------------------------------

std::string dcmString(const gdcm::DataSet& ds, uint16_t group, uint16_t element) {
  const gdcm::Tag tag(group, element);
  if (!ds.FindDataElement(tag)) return {};
  const gdcm::ByteValue* bv = ds.GetDataElement(tag).GetByteValue();
  if (!bv) return {};
  std::string s(bv->GetPointer(), bv->GetLength());
  s.erase(std::find(s.begin(), s.end(), '\0'), s.end());
  return trim(s);
}

double dcmNumber(const gdcm::DataSet& ds, uint16_t group, uint16_t element) {
  return toNumber(dcmString(ds, group, element));
}

std::vector<double> dcmNumbers(const gdcm::DataSet& ds, uint16_t group, uint16_t element) {
  std::vector<double> out;
  std::stringstream ss(dcmString(ds, group, element));
  for (std::string item; std::getline(ss, item, '\\');) out.push_back(toNumber(item));
  return out;
}

// First item of a sequence (copied, so it outlives the sequence object).
gdcm::DataSet dcmFirstItem(const gdcm::DataSet& ds, uint16_t group, uint16_t element) {
  const gdcm::Tag tag(group, element);
  if (!ds.FindDataElement(tag)) return {};
  gdcm::SmartPointer<gdcm::SequenceOfItems> sq = ds.GetDataElement(tag).GetValueAsSQ();
  if (!sq || sq->GetNumberOfItems() == 0) return {};
  return sq->GetItem(1).GetNestedDataSet();
}

// Days since 1970-01-01 (Howard Hinnant's days_from_civil).
long daysFromCivil(long y, long m, long d) {
  y -= m <= 2;
  const long era = (y >= 0 ? y : y - 399) / 400;
  const long yoe = y - era * 400;
  const long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + doe - 719468;
}

// DICOM DA "YYYYMMDD" -> seconds since 1970, or 0 if missing (then only the
// time of day counts and we fix midnight wrap-around by hand).
double daSeconds(const std::string& da) {
  if (da.size() < 8) return 0;
  return 86400.0 * daysFromCivil(std::stol(da.substr(0, 4)), std::stol(da.substr(4, 2)),
                                 std::stol(da.substr(6, 2)));
}

// DICOM TM "HHMMSS.ffffff" (or old "HH:MM:SS") -> seconds of the day, NaN if missing.
double tmSeconds(std::string tm) {
  tm.erase(std::remove(tm.begin(), tm.end(), ':'), tm.end());
  if (tm.size() < 2) return kNaN;
  const double h = toNumber(tm.substr(0, 2));
  const double m = tm.size() >= 4 ? toNumber(tm.substr(2, 2)) : 0;
  const double s = tm.size() > 4 ? toNumber(tm.substr(4)) : 0;
  return h * 3600 + m * 60 + s;
}

// DICOM DT "YYYYMMDDHHMMSS.ffffff&ZZXX" -> seconds since 1970 (time zone ignored).
double dtSeconds(const std::string& dt) {
  if (dt.size() < 8) return kNaN;
  return daSeconds(dt.substr(0, 8)) + tmSeconds(dt.substr(8, dt.find_first_of("+-", 8) - 8));
}

struct SliceFile {
  std::string path;
  double position = 0;      // along the slice normal
  double acquisitionS = kNaN;  // absolute
  double durationS = 0;
};

Source openDicom(const fs::path& dir, const std::string& seriesUid) {
  auto names = itk::GDCMSeriesFileNames::New();
  names->SetUseSeriesDetails(true);
  names->SetRecursive(true);
  // Dynamic series repeat every slice position once per frame, which GDCM's
  // position sorter reports as an error per slice. We sort frames ourselves.
  const bool gdcmErrors = gdcm::Trace::GetErrorFlag();
  gdcm::Trace::ErrorOff();
  names->SetDirectory(dir.string());
  const auto uids = names->GetSeriesUIDs();
  gdcm::Trace::SetError(gdcmErrors);
  if (uids.empty()) throw std::runtime_error("No DICOM series found in " + dir.string());
  if (!seriesUid.empty() && std::find(uids.begin(), uids.end(), seriesUid) == uids.end())
    throw std::runtime_error("DICOM series " + seriesUid + " not found in " + dir.string());
  gdcm::Trace::ErrorOff();
  const auto files = names->GetFileNames(seriesUid.empty() ? uids.front() : seriesUid);
  gdcm::Trace::SetError(gdcmErrors);

  Source src;
  PetInfo& info = src.info;
  std::map<int, std::vector<SliceFile>> frames;  // frame number -> slices
  double seriesS = kNaN, injectionS = kNaN, earliestS = kNaN;
  std::string decayCorrection;

  for (std::size_t f = 0; f < files.size(); ++f) {
    gdcm::Reader reader;
    reader.SetFileName(files[f].c_str());
    if (!reader.ReadUpToTag(gdcm::Tag(0x7fe0, 0x0010)))
      throw std::runtime_error("Cannot read DICOM header of " + files[f]);
    const gdcm::DataSet& ds = reader.GetFile().GetDataSet();

    if (f == 0) {
      const std::string modality = dcmString(ds, 0x0008, 0x0060);
      if (modality != "PT")
        throw std::runtime_error(dir.string() + ": series modality is '" + modality +
                                 "', not PT (PET); use loadVolume for other images");
      info.units = dcmString(ds, 0x0054, 0x1001);
      decayCorrection = dcmString(ds, 0x0054, 0x1102);
      info.weightKg = dcmNumber(ds, 0x0010, 0x1030);
      info.philipsSuvFactor = dcmNumber(ds, 0x7053, 0x1000);
      const std::string seriesDate = dcmString(ds, 0x0008, 0x0021);
      seriesS = daSeconds(seriesDate) + tmSeconds(dcmString(ds, 0x0008, 0x0031));

      const gdcm::DataSet rp = dcmFirstItem(ds, 0x0054, 0x0016);
      info.tracer = dcmString(rp, 0x0018, 0x0031);
      info.injectedDoseBq = dcmNumber(rp, 0x0018, 0x1074);
      info.halfLifeS = dcmNumber(rp, 0x0018, 0x1075);
      info.radionuclide = dcmString(dcmFirstItem(rp, 0x0054, 0x0300), 0x0008, 0x0104);
      if (std::isnan(info.halfLifeS)) info.halfLifeS = radionuclideHalfLifeS(info.radionuclide);
      injectionS = dtSeconds(dcmString(rp, 0x0018, 0x1078));
      if (std::isnan(injectionS))
        injectionS = daSeconds(seriesDate) + tmSeconds(dcmString(rp, 0x0018, 0x1072));
    }

    // Dynamic scans: ImageIndex runs 1..frames*slices (PET Image module, type 1).
    int frame = 0;
    gdcm::Attribute<0x0054, 0x1330> imageIndex{};
    gdcm::Attribute<0x0054, 0x0081> nSlices{};
    if (ds.FindDataElement(imageIndex.GetTag()) && ds.FindDataElement(nSlices.GetTag())) {
      imageIndex.SetFromDataSet(ds);
      nSlices.SetFromDataSet(ds);
      if (imageIndex.GetValue() > 0 && nSlices.GetValue() > 0)
        frame = (imageIndex.GetValue() - 1) / nSlices.GetValue();
    }

    const auto ipp = dcmNumbers(ds, 0x0020, 0x0032), iop = dcmNumbers(ds, 0x0020, 0x0037);
    if (ipp.size() != 3 || iop.size() != 6)
      throw std::runtime_error(files[f] + ": missing image position/orientation");
    const Vec3 normal = Vec3(iop[0], iop[1], iop[2]).cross(Vec3(iop[3], iop[4], iop[5]));

    SliceFile s;
    s.path = files[f];
    s.position = normal.dot(Vec3(ipp[0], ipp[1], ipp[2]));
    std::string acqDate = dcmString(ds, 0x0008, 0x0022);
    if (acqDate.empty()) acqDate = dcmString(ds, 0x0008, 0x0021);
    s.acquisitionS = daSeconds(acqDate) + tmSeconds(dcmString(ds, 0x0008, 0x0032));
    s.durationS = dcmNumber(ds, 0x0018, 0x1242) / 1000.0;  // ms
    if (std::isnan(s.durationS)) s.durationS = 0;
    if (std::isnan(earliestS) || s.acquisitionS < earliestS) earliestS = s.acquisitionS;
    frames[frame].push_back(s);
  }

  // Seconds after injection; with time-of-day only, a scan after midnight
  // would come out negative.
  auto afterInjection = [&](double absS) {
    double d = absS - injectionS;
    if (d < -43200) d += 86400;
    return d;
  };

  std::vector<std::vector<std::string>> frameFiles;
  for (auto& [key, slices] : frames) {
    std::sort(slices.begin(), slices.end(),
              [](const SliceFile& a, const SliceFile& b) { return a.position < b.position; });
    for (std::size_t i = 1; i < slices.size(); ++i)
      if (std::abs(slices[i].position - slices[i - 1].position) < 1e-4)
        throw std::runtime_error(
            dir.string() + ": two slices at the same position in one frame (dynamic series "
                           "without ImageIndex/NumberOfSlices?)");
    if (!frameFiles.empty() && slices.size() != frameFiles.front().size())
      throw std::runtime_error(dir.string() + ": frames have different slice counts");
    double start = kNaN;
    for (const auto& s : slices)
      if (std::isnan(start) || s.acquisitionS < start) start = s.acquisitionS;
    info.frames.push_back({afterInjection(start), slices.front().durationS});
    std::vector<std::string> paths;
    for (const auto& s : slices) paths.push_back(s.path);
    frameFiles.push_back(std::move(paths));
  }

  if (decayCorrection == "NONE") {
    info.decayCorrected = false;
  } else if (decayCorrection == "ADMIN") {
    info.decayReferenceS = 0;
  } else {  // "START" (the usual case, and what the standard implies when absent)
    // shortcut: QIBA's rule of thumb. Series time is the scan start unless a
    // later re-reconstruction moved it past the acquisitions; GE's private
    // pre-processing time tag is not read.
    const double start = seriesS <= earliestS ? seriesS : earliestS;
    info.decayReferenceS = afterInjection(start);
  }

  src.frame = [frameFiles](int t) {
    auto reader = itk::ImageSeriesReader<ImageType>::New();
    reader->SetImageIO(itk::GDCMImageIO::New());  // applies each slice's own rescale slope
    reader->SetFileNames(frameFiles[t]);
    reader->Update();
    return Volume(reader->GetOutput());
  };
  return src;
}

Source open(const fs::path& path, const std::string& seriesUid) {
  if (!fs::exists(path)) throw std::runtime_error("No such file or directory: " + path.string());
  try {
    return fs::is_directory(path) ? openDicom(path, seriesUid) : openNifti(path);
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error("Failed to read " + path.string() + ": " + e.GetDescription());
  }
}

}  // namespace

double radionuclideHalfLifeS(const std::string& name) {
  // Mass number + element symbol, in whatever order and decoration
  // ("F18", "18F", "F-18", "^18^Fluorine").
  static const std::map<std::string, std::string> elementNames{
      {"fluorine", "F"}, {"carbon", "C"},  {"oxygen", "O"},    {"nitrogen", "N"},
      {"gallium", "GA"}, {"rubidium", "RB"}, {"copper", "CU"}, {"zirconium", "ZR"},
      {"iodine", "I"}};
  // Half-lives from NIST / DDEP, in seconds.
  static const std::map<std::string, double> halfLives{
      {"F18", 6586.2},   {"C11", 1220.04},   {"O15", 122.24},     {"N13", 597.9},
      {"GA68", 4062.6},  {"RB82", 75.45},    {"CU64", 45720.0},   {"ZR89", 282276.0},
      {"I124", 360806.4}};
  std::string digits, letters;
  for (char c : name) {
    if (std::isdigit(static_cast<unsigned char>(c))) digits += c;
    else if (std::isalpha(static_cast<unsigned char>(c)))
      letters += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  const auto el = elementNames.find(letters);
  std::string symbol = el != elementNames.end() ? el->second : letters;
  for (auto& c : symbol) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  const auto it = halfLives.find(symbol + digits);
  return it == halfLives.end() ? kNaN : it->second;
}

double toBqPerMl(const std::string& units) {
  static const std::map<std::string, double> f{
      {"bqml", 1.0},    {"bq/ml", 1.0},    {"bq/cc", 1.0},    {"bq/cm3", 1.0},
      {"kbq/ml", 1e3},  {"kbq/cc", 1e3},   {"mbq/ml", 1e6},   {"nci/ml", 37.0},
      {"nci/cc", 37.0}, {"uci/ml", 3.7e4}, {"uci/cc", 3.7e4}};
  const auto it = f.find(lower(trim(units)));
  return it == f.end() ? kNaN : it->second;
}

double decayCorrectionToInjection(double startS, double durationS, double halfLifeS) {
  const double lambda = std::log(2.0) / halfLifeS;
  const double x = lambda * durationS;
  // Mean of exp(-lambda t) over the frame is exp(-lambda start) (1 - exp(-x)) / x.
  const double frameAverage = x > 1e-12 ? x / -std::expm1(-x) : 1.0;
  return std::exp(lambda * startS) * frameAverage;
}

double suvFactor(const PetInfo& info) {
  std::string missing;
  if (!(info.weightKg > 0)) missing += " body weight (--weight-kg);";
  if (!(info.injectedDoseBq > 0)) missing += " injected dose (--dose-mbq);";
  if (std::isnan(info.decayReferenceS)) missing += " injection/scan times;";
  else if (info.decayReferenceS != 0 && !(info.halfLifeS > 0)) missing += " radionuclide half-life;";
  if (!missing.empty()) throw std::runtime_error("Cannot compute SUV, missing:" + missing);
  const double decayedDose =
      info.decayReferenceS == 0
          ? info.injectedDoseBq
          : info.injectedDoseBq * std::exp2(-info.decayReferenceS / info.halfLifeS);
  return info.weightKg * 1000.0 / decayedDose;
}

PetInfo readPetInfo(const fs::path& path, const std::string& seriesUid) {
  return open(path, seriesUid).info;
}

PetImage loadPet(const fs::path& path, const PetLoadOptions& opts) {
  Source src = open(path, opts.seriesUid);
  PetInfo& info = src.info;
  if (!std::isnan(opts.weightKg)) info.weightKg = opts.weightKg;
  if (!std::isnan(opts.injectedDoseBq)) info.injectedDoseBq = opts.injectedDoseBq;

  const int n = static_cast<int>(info.frames.size());
  const int first = opts.firstFrame, last = opts.lastFrame < 0 ? n - 1 : opts.lastFrame;
  if (first < 0 || first > last || last >= n)
    throw std::invalid_argument("Frame range " + std::to_string(first) + ".." +
                                std::to_string(last) + " is outside the " + std::to_string(n) +
                                " frame(s) of " + path.string());

  bool useDurations = true;
  for (int t = first; t <= last; ++t) useDurations &= info.frames[t].durationS > 0;

  PetImage out;
  double totalWeight = 0;
  try {
    for (int t = first; t <= last; ++t) {
      const Volume v = src.frame(t);
      double scale = 1.0;
      if (!info.decayCorrected) {
        const PetFrame& fr = info.frames[t];
        if (std::isnan(fr.startS) || !(info.halfLifeS > 0))
          throw std::runtime_error(
              "Frames are not decay-corrected and the frame times or half-life are unknown");
        scale = decayCorrectionToInjection(fr.startS, fr.durationS, info.halfLifeS);
      }
      const double w = useDurations ? info.frames[t].durationS : 1.0;
      if (out.volume.empty())
        out.volume = Volume::create(v.size(), v.spacing(), v.origin(), v.direction());
      else if (v.size() != out.volume.size())
        throw std::runtime_error("PET frames have different sizes");
      float* acc = out.volume.data();
      const float* in = v.data();
      for (std::size_t i = 0, nv = v.voxelCount(); i < nv; ++i)
        acc[i] += static_cast<float>(w * scale * in[i]);
      totalWeight += w;
    }
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error("Failed to read " + path.string() + ": " + e.GetDescription());
  }
  if (!info.decayCorrected) {  // everything is now referenced to the injection
    info.decayCorrected = true;
    info.decayReferenceS = 0;
  }

  double scale = 1.0 / totalWeight;
  const std::string unit = lower(info.units);
  if (opts.suv) {
    if (unit == "gml" || unit == "g/ml") {
      // already SUVbw
    } else if (unit == "cnts" && info.philipsSuvFactor > 0) {
      scale *= info.philipsSuvFactor;
    } else if (const double f = toBqPerMl(info.units); !std::isnan(f)) {
      scale *= f * suvFactor(info);
    } else {
      throw std::runtime_error("Cannot compute SUV from pixel units '" + info.units + "'");
    }
    out.units = "SUVbw (g/mL)";
  } else if (const double f = toBqPerMl(info.units); !std::isnan(f)) {
    scale *= f;
    out.units = "Bq/mL";
  } else {
    out.units = info.units.empty() ? "unknown" : info.units;
  }
  float* p = out.volume.data();
  for (std::size_t i = 0, nv = out.volume.voxelCount(); i < nv; ++i)
    p[i] = static_cast<float>(p[i] * scale);
  out.info = std::move(info);
  return out;
}

}  // namespace stx
