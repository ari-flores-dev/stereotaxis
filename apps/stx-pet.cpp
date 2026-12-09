// stx-pet: load a PET scan (DICOM directory or 3D/4D NIfTI + BIDS sidecar),
// collapse dynamic frames, optionally convert to SUV, and optionally fuse it
// onto an MRI with rigid mutual-information registration.
//
//   stx-pet PET [--series UID] [--frames A:B | --frame N] [--suv]
//               [--weight-kg W] [--dose-mbq D] [--out pet.nii.gz]
//               [--register-to MRI [--transform pet_to_mri.tfm]
//                                  [--resampled pet_in_mri.nii.gz]]
//
// Research use only. Not for diagnosis or treatment planning.

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "stx/core/Stats.h"
#include "stx/io/ImageIO.h"
#include "stx/io/PetIO.h"
#include "stx/registration/ImageRegistration.h"

namespace {

int usage() {
  std::cerr
      << "usage: stx-pet PET [--series UID] [--frames A:B | --frame N] [--suv]\n"
         "               [--weight-kg W] [--dose-mbq D] [--out pet.nii.gz]\n"
         "               [--register-to MRI [--transform T.tfm] [--resampled OUT]]\n"
         "PET is a DICOM directory or a NIfTI file (a BIDS _pet.json next to it is read).\n"
         "Frames are 0-based; the default is the duration-weighted mean of all frames.\n";
  return 2;
}

std::string orDash(double v, double scale = 1.0, int precision = 2) {
  if (std::isnan(v)) return "-";
  std::ostringstream s;
  s << std::fixed << std::setprecision(precision) << v * scale;
  return s.str();
}

std::string orDash(const std::string& s) { return s.empty() ? "-" : s; }

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  const std::string petPath = argv[1];
  stx::PetLoadOptions opts;
  std::string out, mri, transformOut = "pet_to_mri.tfm", resampled;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    const bool more = i + 1 < argc;
    if (a == "--series" && more) opts.seriesUid = argv[++i];
    else if (a == "--frame" && more) opts.firstFrame = opts.lastFrame = std::stoi(argv[++i]);
    else if (a == "--frames" && more) {
      const std::string r = argv[++i];
      const auto colon = r.find(':');
      if (colon == std::string::npos) return usage();
      opts.firstFrame = std::stoi(r.substr(0, colon));
      opts.lastFrame = colon + 1 < r.size() ? std::stoi(r.substr(colon + 1)) : -1;
    } else if (a == "--suv") opts.suv = true;
    else if (a == "--weight-kg" && more) opts.weightKg = std::stod(argv[++i]);
    else if (a == "--dose-mbq" && more) opts.injectedDoseBq = std::stod(argv[++i]) * 1e6;
    else if (a == "--out" && more) out = argv[++i];
    else if (a == "--register-to" && more) mri = argv[++i];
    else if (a == "--transform" && more) transformOut = argv[++i];
    else if (a == "--resampled" && more) resampled = argv[++i];
    else return usage();
  }

  try {
    const stx::PetImage pet = stx::loadPet(petPath, opts);
    const stx::PetInfo& info = pet.info;
    const auto sz = pet.volume.size();
    const stx::Vec3 sp = pet.volume.spacing();
    std::cout << "PET                   " << petPath << '\n'
              << "Size (voxels)         " << sz[0] << " x " << sz[1] << " x " << sz[2]
              << "   spacing " << sp.x() << " x " << sp.y() << " x " << sp.z() << " mm   "
              << pet.volume.orientationCode() << '\n'
              << "Tracer                " << orDash(info.tracer) << "   radionuclide "
              << orDash(info.radionuclide) << "   half-life " << orDash(info.halfLifeS, 1 / 60.0)
              << " min\n"
              << "Injected dose         " << orDash(info.injectedDoseBq, 1e-6) << " MBq\n"
              << "Body weight           " << orDash(info.weightKg) << " kg\n"
              << "Stored units          " << orDash(info.units) << '\n'
              << "Decay-corrected to    " << orDash(info.decayReferenceS, 1 / 60.0)
              << " min after injection\n";

    const auto& fr = info.frames;
    std::cout << "Frames                " << fr.size();
    if (fr.size() > 1) {
      std::cout << "   (start, duration in min after injection)\n";
      for (std::size_t t = 0; t < fr.size(); ++t) {
        const bool used = static_cast<int>(t) >= opts.firstFrame &&
                          (opts.lastFrame < 0 || static_cast<int>(t) <= opts.lastFrame);
        std::cout << (used ? "  * " : "    ") << std::setw(3) << t << "  " << std::setw(8)
                  << orDash(fr[t].startS, 1 / 60.0) << "  " << std::setw(7)
                  << orDash(fr[t].durationS, 1 / 60.0) << '\n';
      }
      std::cout << "  (* = averaged, weighted by frame duration)\n";
    } else {
      std::cout << '\n';
    }

    const auto s = stx::computeStats(pet.volume);
    std::cout << std::setprecision(4) << "Values (" << pet.units << ")   min " << s.min
              << "  p50 " << s.p50 << "  p99 " << s.p99 << "  max " << s.max << '\n';

    if (!out.empty()) {
      stx::saveVolume(pet.volume, out);
      std::cout << "Wrote " << out << '\n';
    }

    if (!mri.empty()) {
      const stx::Volume fixed = stx::loadVolume(mri);
      stx::RegistrationOptions ro;  // rigid Mattes MI: right for PET and MRI of one head
      // PET and MRI fields of view are usually both centred on the head, but
      // PET voxels are big, so start coarse.
      ro.shrinkFactors = {4, 2, 1};
      ro.smoothingSigmasMm = {4.0, 2.0, 0.0};
      std::cout << "\nRegistering PET -> " << mri << " (rigid, mutual information)...\n";
      const auto res = stx::registerImages(fixed, pet.volume, ro);
      const auto p = stx::decompose(res.fixedToMoving);
      std::cout << std::setprecision(4) << "-MI " << res.initialMetric << " -> "
                << res.finalMetric << " (" << res.stopReason << ")\n"
                << std::setprecision(2) << "  rotation    (" << p.rotationDeg.transpose()
                << ") deg\n  translation (" << p.translationMm.transpose() << ") mm\n";
      stx::saveTransform(res.fixedToMoving, transformOut);
      std::cout << "Wrote " << transformOut << " (MRI -> PET, ITK format)\n";
      if (!resampled.empty()) {
        stx::saveVolume(stx::resampleInto(pet.volume, fixed, res.fixedToMoving), resampled);
        std::cout << "Wrote " << resampled << " (PET on the MRI grid)\n";
      }
    }
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
