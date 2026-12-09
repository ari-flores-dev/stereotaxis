// PET loading: unit/half-life helpers, decay correction, SUV, 4D NIfTI with a
// BIDS sidecar, and a synthetic dynamic DICOM series written slice by slice
// (shuffled file names, a different rescale slope on every slice).

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <random>

#include <gdcmDataElement.h>
#include <gdcmSequenceOfItems.h>
#include <gdcmWriter.h>
#include <itkImageFileWriter.h>

#include "check.h"
#include "stx/io/PetIO.h"

using namespace stx;
namespace fs = std::filesystem;

namespace {

constexpr double kF18 = 6586.2;

void put(gdcm::DataSet& ds, uint16_t g, uint16_t e, gdcm::VR vr, std::string v) {
  if (v.size() % 2) v += vr == gdcm::VR::UI ? '\0' : ' ';
  gdcm::DataElement de(gdcm::Tag(g, e));
  de.SetVR(vr);
  de.SetByteValue(v.data(), static_cast<uint32_t>(v.size()));
  ds.Replace(de);
}

void putUS(gdcm::DataSet& ds, uint16_t g, uint16_t e, uint16_t v) {
  gdcm::DataElement de(gdcm::Tag(g, e));
  de.SetVR(gdcm::VR::US);
  de.SetByteValue(reinterpret_cast<const char*>(&v), 2);
  ds.Replace(de);
}

// One slice of a 2-frame x 3-slice PET series. Stored value at (i, j) is
// 10 * (k + 1) + i + j; real activity is stored * slope.
constexpr unsigned kCols = 4, kRows = 5, kSlices = 3;
double slope(int frame, int slice) { return std::array<double, 3>{1.0, 0.5, 2.0}[slice] * (frame + 1); }
double activity(int frame, int slice, int i, int j) {
  return (10.0 * (slice + 1) + i + j) * slope(frame, slice);
}

void writeSlice(const fs::path& path, int frame, int slice) {
  gdcm::Writer w;  // owns the File (SetFile would take ownership of a stack object)
  gdcm::File& file = w.GetFile();
  gdcm::DataSet& ds = file.GetDataSet();
  put(ds, 0x0008, 0x0016, gdcm::VR::UI, "1.2.840.10008.5.1.4.1.1.128");
  put(ds, 0x0008, 0x0018, gdcm::VR::UI,
      "1.2.826.0.1.3680043.2.1125.9." + std::to_string(frame * 10 + slice + 1));
  put(ds, 0x0008, 0x0021, gdcm::VR::DA, "20261209");
  put(ds, 0x0008, 0x0022, gdcm::VR::DA, "20261209");
  put(ds, 0x0008, 0x0031, gdcm::VR::TM, "103000");
  put(ds, 0x0008, 0x0032, gdcm::VR::TM, frame == 0 ? "103000" : "103100");
  put(ds, 0x0008, 0x0060, gdcm::VR::CS, "PT");
  put(ds, 0x0010, 0x1030, gdcm::VR::DS, "70");
  put(ds, 0x0018, 0x0050, gdcm::VR::DS, "3");
  put(ds, 0x0018, 0x1242, gdcm::VR::IS, frame == 0 ? "60000" : "120000");
  put(ds, 0x0020, 0x000d, gdcm::VR::UI, "1.2.826.0.1.3680043.2.1125.1");
  put(ds, 0x0020, 0x000e, gdcm::VR::UI, "1.2.826.0.1.3680043.2.1125.2");
  put(ds, 0x0020, 0x0011, gdcm::VR::IS, "1");
  put(ds, 0x0020, 0x0013, gdcm::VR::IS, std::to_string(frame * 10 + slice + 1));
  put(ds, 0x0020, 0x0032, gdcm::VR::DS, "-10\\20\\" + std::to_string(3 * slice));
  put(ds, 0x0020, 0x0037, gdcm::VR::DS, "1\\0\\0\\0\\1\\0");
  put(ds, 0x0020, 0x0052, gdcm::VR::UI, "1.2.826.0.1.3680043.2.1125.3");
  putUS(ds, 0x0028, 0x0002, 1);
  put(ds, 0x0028, 0x0004, gdcm::VR::CS, "MONOCHROME2");
  putUS(ds, 0x0028, 0x0010, kRows);
  putUS(ds, 0x0028, 0x0011, kCols);
  put(ds, 0x0028, 0x0030, gdcm::VR::DS, "2\\2");
  putUS(ds, 0x0028, 0x0100, 16);
  putUS(ds, 0x0028, 0x0101, 16);
  putUS(ds, 0x0028, 0x0102, 15);
  putUS(ds, 0x0028, 0x0103, 1);
  put(ds, 0x0028, 0x1052, gdcm::VR::DS, "0");
  std::ostringstream sl;
  sl << slope(frame, slice);
  put(ds, 0x0028, 0x1053, gdcm::VR::DS, sl.str());
  putUS(ds, 0x0054, 0x0081, kSlices);
  putUS(ds, 0x0054, 0x0101, 2);
  put(ds, 0x0054, 0x1001, gdcm::VR::CS, "BQML");
  put(ds, 0x0054, 0x1102, gdcm::VR::CS, "START");
  putUS(ds, 0x0054, 0x1330, static_cast<uint16_t>(frame * kSlices + slice + 1));

  gdcm::Item item;
  item.SetVLToUndefined();
  gdcm::DataSet& rp = item.GetNestedDataSet();
  put(rp, 0x0018, 0x0031, gdcm::VR::LO, "Fluorodeoxyglucose");
  put(rp, 0x0018, 0x1072, gdcm::VR::TM, "100000");
  put(rp, 0x0018, 0x1074, gdcm::VR::DS, "370000000");
  put(rp, 0x0018, 0x1075, gdcm::VR::DS, "6586.2");
  gdcm::SmartPointer<gdcm::SequenceOfItems> sq = new gdcm::SequenceOfItems;
  sq->SetLengthToUndefined();
  sq->AddItem(item);
  gdcm::DataElement seq(gdcm::Tag(0x0054, 0x0016));
  seq.SetVR(gdcm::VR::SQ);
  seq.SetValue(*sq);
  seq.SetVLToUndefined();
  ds.Replace(seq);

  std::vector<int16_t> px(kRows * kCols);
  for (unsigned j = 0; j < kRows; ++j)
    for (unsigned i = 0; i < kCols; ++i) px[j * kCols + i] = static_cast<int16_t>(10 * (slice + 1) + i + j);
  gdcm::DataElement pd(gdcm::Tag(0x7fe0, 0x0010));
  pd.SetVR(gdcm::VR::OW);
  pd.SetByteValue(reinterpret_cast<const char*>(px.data()), static_cast<uint32_t>(px.size() * 2));
  ds.Replace(pd);

  file.GetHeader().SetDataSetTransferSyntax(gdcm::TransferSyntax::ExplicitVRLittleEndian);
  w.SetCheckFileMetaInformation(true);
  w.SetFileName(path.string().c_str());
  if (!w.Write()) throw std::runtime_error("cannot write " + path.string());
}

void testHelpers() {
  CHECK_NEAR(radionuclideHalfLifeS("F18"), kF18, 0);
  CHECK_NEAR(radionuclideHalfLifeS("^18^Fluorine"), kF18, 0);
  CHECK_NEAR(radionuclideHalfLifeS("11C"), 1220.04, 0);
  CHECK_NEAR(radionuclideHalfLifeS("C-11"), 1220.04, 0);
  CHECK(std::isnan(radionuclideHalfLifeS("Unobtainium-999")));
  CHECK_NEAR(toBqPerMl("BQML"), 1, 0);
  CHECK_NEAR(toBqPerMl("kBq/mL"), 1000, 0);
  CHECK(std::isnan(toBqPerMl("GML")));

  CHECK_NEAR(decayCorrectionToInjection(0, 0, kF18), 1.0, 1e-12);
  CHECK_NEAR(decayCorrectionToInjection(kF18, 0, kF18), 2.0, 1e-12);
  // Frame average: compare with a numerical integral of 2^(-t/T).
  const double s = 600, d = 1200;
  double mean = 0;
  const int n = 100000;
  for (int i = 0; i < n; ++i) mean += std::exp2(-(s + (i + 0.5) * d / n) / kF18) / n;
  CHECK_NEAR(decayCorrectionToInjection(s, d, kF18) * mean, 1.0, 1e-9);

  PetInfo info;
  info.weightKg = 70;
  info.injectedDoseBq = 370e6;
  info.halfLifeS = kF18;
  info.decayReferenceS = kF18;  // one half-life later: half the dose left
  CHECK_NEAR(suvFactor(info), 70000.0 / 185e6, 1e-15);
  info.weightKg = PetInfo::kUnknown;
  CHECK_THROWS(suvFactor(info));
}

void testNifti() {
  using Image4 = itk::Image<float, 4>;
  auto img = Image4::New();
  Image4::SizeType sz{{3, 4, 2, 2}};
  img->SetRegions(Image4::RegionType(sz));
  Image4::SpacingType sp;
  sp[0] = 2; sp[1] = 2; sp[2] = 3; sp[3] = 1;
  img->SetSpacing(sp);
  img->Allocate();
  float* p = img->GetBufferPointer();
  const std::size_t n3 = 3 * 4 * 2;
  std::fill(p, p + n3, 100.0f);           // frame 0
  std::fill(p + n3, p + 2 * n3, 300.0f);  // frame 1
  const fs::path nii = check::tmpDir() / "sub-01_pet.nii.gz";
  auto w = itk::ImageFileWriter<Image4>::New();
  w->SetFileName(nii.string());
  w->SetInput(img);
  w->Update();

  auto sidecar = [&](bool decayCorrected) {
    std::ofstream(check::tmpDir() / "sub-01_pet.json")
        << "{\n  \"Units\": \"kBq/mL\",\n  \"TracerName\": \"FDG\",\n"
           "  \"TracerRadionuclide\": \"F18\",\n  \"InjectedRadioactivity\": 370,\n"
           "  \"InjectedRadioactivityUnits\": \"MBq\",\n  \"TimeZero\": \"10:00:00\",\n"
           "  \"InjectionStart\": -60,\n  \"ScanStart\": 0,\n"
           "  \"FrameTimesStart\": [0, 60],\n  \"FrameDuration\": [60, 180],\n"
           "  \"ImageDecayCorrected\": "
        << (decayCorrected ? "true" : "false") << ",\n  \"ImageDecayCorrectionTime\": 0\n}\n";
  };

  sidecar(true);
  const PetInfo info = readPetInfo(nii);
  CHECK(info.frames.size() == 2);
  CHECK_NEAR(info.frames[1].startS, 120, 1e-9);  // relative to injection, not TimeZero
  CHECK_NEAR(info.frames[1].durationS, 180, 1e-9);
  CHECK_NEAR(info.injectedDoseBq, 370e6, 1e-3);
  CHECK_NEAR(info.halfLifeS, kF18, 0);
  CHECK_NEAR(info.decayReferenceS, 60, 1e-9);

  PetLoadOptions o;
  PetImage all = loadPet(nii, o);
  CHECK(all.units == "Bq/mL");
  CHECK(all.volume.size() == (Size3{3, 4, 2}));
  CHECK_VEC_NEAR(all.volume.spacing(), Vec3(2, 2, 3), 1e-6);
  CHECK_NEAR(all.volume.at({1, 1, 1}), 1000.0 * (100 * 60 + 300 * 180) / 240.0, 1e-2);

  o.firstFrame = o.lastFrame = 1;
  CHECK_NEAR(loadPet(nii, o).volume.at({0, 0, 0}), 300000.0, 1e-2);

  o.suv = true;
  CHECK_THROWS(loadPet(nii, o));  // no weight in the sidecar
  o.weightKg = 70;
  const double expectSuv = 300000.0 * 70000.0 / (370e6 * std::exp2(-60 / kF18));
  CHECK_NEAR(loadPet(nii, o).volume.at({2, 3, 1}), expectSuv, 1e-4);

  o.lastFrame = 5;
  CHECK_THROWS(loadPet(nii, o));

  // Not decay-corrected: each frame is corrected to the injection time.
  sidecar(false);
  PetLoadOptions raw;
  raw.firstFrame = raw.lastFrame = 1;
  const PetImage r = loadPet(nii, raw);
  CHECK_NEAR(r.volume.at({0, 0, 0}), 300000.0 * decayCorrectionToInjection(120, 180, kF18), 1e-1);
  CHECK_NEAR(r.info.decayReferenceS, 0, 0);
}

void testDicom() {
  const fs::path dir = check::tmpDir() / "pet_dicom";
  fs::remove_all(dir);
  fs::create_directories(dir);
  std::vector<std::pair<int, int>> order;
  for (int t = 0; t < 2; ++t)
    for (int k = 0; k < static_cast<int>(kSlices); ++k) order.push_back({t, k});
  std::shuffle(order.begin(), order.end(), std::mt19937(7));
  for (std::size_t f = 0; f < order.size(); ++f)
    writeSlice(dir / ("IM" + std::to_string(f)), order[f].first, order[f].second);

  const PetInfo info = readPetInfo(dir);
  CHECK(info.units == "BQML");
  CHECK(info.tracer == "Fluorodeoxyglucose");
  CHECK_NEAR(info.injectedDoseBq, 370e6, 1e-3);
  CHECK_NEAR(info.halfLifeS, kF18, 0);
  CHECK_NEAR(info.weightKg, 70, 0);
  CHECK_NEAR(info.decayReferenceS, 1800, 1e-6);  // series 10:30, injection 10:00
  CHECK(info.frames.size() == 2);
  if (info.frames.size() == 2) {
    CHECK_NEAR(info.frames[0].startS, 1800, 1e-6);
    CHECK_NEAR(info.frames[1].startS, 1860, 1e-6);
    CHECK_NEAR(info.frames[1].durationS, 120, 1e-6);
  }

  PetLoadOptions o;
  o.firstFrame = o.lastFrame = 1;
  const PetImage f1 = loadPet(dir, o);
  CHECK(f1.volume.size() == (Size3{kCols, kRows, kSlices}));
  CHECK_VEC_NEAR(f1.volume.spacing(), Vec3(2, 2, 3), 1e-6);
  CHECK_VEC_NEAR(f1.volume.origin(), Vec3(-10, 20, 0), 1e-6);
  for (int k = 0; k < static_cast<int>(kSlices); ++k)
    CHECK_NEAR(f1.volume.at({3, 2, k}), activity(1, k, 3, 2), 1e-4);

  PetLoadOptions m;  // all frames, duration weighted (60 s and 120 s)
  m.suv = true;
  const PetImage mean = loadPet(dir, m);
  const double bq = (60 * activity(0, 1, 2, 4) + 120 * activity(1, 1, 2, 4)) / 180;
  CHECK_NEAR(mean.volume.at({2, 4, 1}), bq * 70000.0 / (370e6 * std::exp2(-1800 / kF18)), 1e-5);
  CHECK(mean.units == "SUVbw (g/mL)");
}

}  // namespace

int main() {
  testHelpers();
  testNifti();
  testDicom();
  return check::finish();
}
