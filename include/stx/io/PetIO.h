#pragma once
// Loading PET (positron emission tomography) images.
//
// A PET voxel holds the concentration of a radioactive tracer, usually in
// Bq/mL. Two things make PET loading more than "read the pixels":
//
//  1. Dynamic scans are 4D: a series of 3D frames taken over minutes to hours
//     after the injection. We collapse them to one 3D volume, either a single
//     frame or the duration-weighted mean of a range of frames.
//  2. Raw Bq/mL depends on how much tracer was injected and how big the
//     person is. The standardised uptake value (body-weight SUV)
//
//         SUVbw = C [Bq/mL] * weight [g] / injected dose [Bq, decay-corrected]
//
//     removes both, so 1.0 means "tracer spread evenly through the body"
//     (assuming tissue density 1 g/mL). Computing it needs the dose, the
//     injection time, the half-life and the weight, which DICOM keeps in its
//     radiopharmaceutical tags and BIDS keeps in the _pet.json sidecar.
//
// Inputs: a DICOM directory (static or dynamic series) or a 3D/4D NIfTI file
// with an optional BIDS sidecar next to it (sub-01_pet.nii.gz +
// sub-01_pet.json).
//
// Research use only: SUV computed here has not been validated against a
// vendor workstation and must not be used for diagnosis.

#include <filesystem>
#include <limits>
#include <string>
#include <vector>

#include "stx/core/Volume.h"

namespace stx {

struct PetFrame {
  double startS = 0;     // frame start, seconds after the injection started
  double durationS = 0;  // 0 if unknown
};

/// Everything a PET file tells us about the acquisition. NaN = not recorded.
struct PetInfo {
  static constexpr double kUnknown = std::numeric_limits<double>::quiet_NaN();

  std::string units;         // as stored: DICOM "BQML", "GML", "CNTS"; BIDS "Bq/mL", ...
  std::string tracer;        // e.g. "Fluorodeoxyglucose", "[11C]PS13"
  std::string radionuclide;  // e.g. "F18", "11C", "^18^Fluorine"
  double halfLifeS = kUnknown;
  double injectedDoseBq = kUnknown;  // at injection time
  double weightKg = kUnknown;
  /// Pixel values are decay-corrected to this time (seconds after injection).
  /// DICOM DecayCorrection START: series start; ADMIN: 0.
  double decayReferenceS = kUnknown;
  bool decayCorrected = true;  // false: DICOM "NONE" or BIDS ImageDecayCorrected=false
  double philipsSuvFactor = kUnknown;  // private (7053,1000) for Philips "CNTS" data
  std::vector<PetFrame> frames;        // one per 3D frame, in acquisition order
};

struct PetLoadOptions {
  std::string seriesUid;  // DICOM only: which series (default: first found)
  int firstFrame = 0;     // range of frames to average, inclusive, 0-based;
  int lastFrame = -1;     // -1 = last frame
  bool suv = false;       // convert to body-weight SUV (needs dose, weight, half-life)
  double weightKg = PetInfo::kUnknown;        // overrides the file's value
  double injectedDoseBq = PetInfo::kUnknown;  // overrides the file's value
};

struct PetImage {
  Volume volume;       // the selected frame, or the mean of the selected frames
  PetInfo info;        // with overrides applied
  std::string units;   // units of `volume`: "Bq/mL", "SUVbw (g/mL)" or the raw unit
};

/// Load a PET image. Frames that were not decay-corrected are corrected to
/// the injection time before averaging, so frames of a dynamic scan are
/// comparable. Throws if the options ask for something the data can't give
/// (e.g. SUV without a weight).
PetImage loadPet(const std::filesystem::path& path, const PetLoadOptions& opts = {});

/// Read only the metadata (and the number of frames).
PetInfo readPetInfo(const std::filesystem::path& path, const std::string& seriesUid = {});

/// Factor that turns Bq/mL (decay-corrected to info.decayReferenceS) into
/// SUVbw. Throws std::runtime_error naming whatever is missing.
double suvFactor(const PetInfo& info);

/// Multiplier converting this unit to Bq/mL, or NaN if it is not an activity
/// concentration (e.g. "GML" is already SUV, "CNTS" are raw counts).
double toBqPerMl(const std::string& units);

/// Half-life in seconds of a common PET radionuclide ("F18", "18F",
/// "^18^Fluorine", "C-11", ...), or NaN if unknown.
double radionuclideHalfLifeS(const std::string& name);

/// Factor that decay-corrects a frame [startS, startS + durationS] (seconds
/// after injection, not yet corrected) to the injection time: the frame's mean
/// activity times this equals the activity at injection.
double decayCorrectionToInjection(double startS, double durationS, double halfLifeS);

}  // namespace stx
