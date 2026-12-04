// stx-atlas: warp a patient's T1 to MNI space and bring the DBS-relevant
// atlas structures (STN, GPi, ...) onto the patient.
//
//   stx-atlas PATIENT_T1 [--out-dir DIR] [--template T1] [--atlas LABELS --labels TSV]
//                        [--affine-only] [--reuse-warp] [--acpc landmarks.csv]
//
// Writes into DIR (default "atlas_out"):
//   warp/                    affine.tfm + displacement fields (reusable)
//   atlas_in_patient.nii.gz  atlas labels on the patient's grid (view with --labels)
//   template_in_patient.nii.gz  the template T1 warped to the patient (check fit)
//   targets.csv              key structure centroids + atlas AC/PC/MSP as landmarks
//
// Also derives AC-PC coordinates automatically from the atlas's AC and PC
// labels, and compares atlas STN/GPi with the classical indirect targets.

#include <chrono>
#include <map>
#include <sstream>
#include <iomanip>
#include <iostream>

#include "stx/atlas/Atlas.h"
#include "stx/core/AcPc.h"
#include "stx/core/Landmarks.h"
#include "stx/io/ImageIO.h"
#include "stx/registration/TemplateWarp.h"

namespace fs = std::filesystem;

namespace {

int usage() {
  std::cerr << "usage: stx-atlas PATIENT_T1 [--out-dir DIR] [--template T1.nii.gz]\n"
               "                 [--atlas LABELS.nii.gz --labels TABLE.tsv]\n"
               "                 [--affine-only] [--reuse-warp] [--acpc LANDMARKS.csv]\n";
  return 2;
}

void row(const std::string& name, const stx::Vec3& mniLps, const stx::Vec3& patLps,
         const std::string& extra = "") {
  const stx::Vec3 m = stx::lpsToRas(mniLps), p = stx::lpsToRas(patLps);
  std::cout << std::left << std::setw(31) << name << std::right << std::fixed
            << std::setprecision(1) << "MNI RAS (" << std::setw(6) << m.x() << std::setw(7)
            << m.y() << std::setw(7) << m.z() << ")   patient RAS (" << std::setw(7) << p.x()
            << std::setw(8) << p.y() << std::setw(8) << p.z() << ")" << extra << '\n';
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  const std::string patientPath = argv[1];
  fs::path outDir = "atlas_out";
  std::string templ = "data/mni/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz";
  std::string atlasImg = "data/atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.nii.gz";
  std::string atlasTsv = "data/atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv";
  std::string manualAcpc;
  bool affineOnly = false, reuse = false;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--out-dir" && i + 1 < argc) outDir = argv[++i];
    else if (a == "--template" && i + 1 < argc) templ = argv[++i];
    else if (a == "--atlas" && i + 1 < argc) atlasImg = argv[++i];
    else if (a == "--labels" && i + 1 < argc) atlasTsv = argv[++i];
    else if (a == "--acpc" && i + 1 < argc) manualAcpc = argv[++i];
    else if (a == "--affine-only") affineOnly = true;
    else if (a == "--reuse-warp") reuse = true;
    else return usage();
  }

  try {
    const stx::Volume patient = stx::loadVolume(patientPath);
    const stx::Volume templateT1 = stx::loadVolume(templ);
    const stx::Atlas atlas = stx::Atlas::load(atlasImg, atlasTsv);
    fs::create_directories(outDir);

    // --- warp -------------------------------------------------------------
    stx::TemplateWarp warp;
    if (reuse && fs::exists(outDir / "warp" / "affine.tfm")) {
      warp = stx::TemplateWarp::load(outDir / "warp");
      std::cout << "Reusing warp in " << (outDir / "warp") << '\n';
    } else {
      stx::TemplateWarpOptions opts;
      opts.affineOnly = affineOnly;
      const auto t0 = std::chrono::steady_clock::now();
      opts.log = [t0](const std::string& s) {
        const double sec =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "[" << std::setw(5) << std::fixed << std::setprecision(0) << sec << " s] "
                  << s << std::endl;
      };
      warp = stx::registerToTemplate(patient, templateT1, opts);
      warp.save(outDir / "warp");
    }

    stx::saveVolume(warp.labelsToPatient(atlas.labels(), patient), outDir / "atlas_in_patient.nii.gz");
    stx::saveVolume(warp.imageToPatient(templateT1, patient), outDir / "template_in_patient.nii.gz");

    // --- structures -------------------------------------------------------
    std::cout << "\nKey structures (atlas centroid, mapped point-wise into the patient)\n";
    std::vector<stx::Landmark> out;
    const char* key[] = {"left-subthalamic-nuclei",       "right-subthalamic-nuclei",
                         "left-globus-pallidus-interna",  "right-globus-pallidus-interna",
                         "left-red-nucleus",              "right-red-nucleus",
                         "left-substantia-nigra",         "right-substantia-nigra",
                         "anterior-commissure",           "posterior-commissure"};
    std::map<std::string, stx::Vec3> patientPts;
    for (const char* name : key) {
      const auto s = atlas.find(name);
      if (!s) {
        std::cout << "  (" << name << " not in this atlas)\n";
        continue;
      }
      const stx::Vec3 p = warp.toPatient(s->centroidLps);
      patientPts[name] = p;
      std::ostringstream extra;
      extra << "   " << std::fixed << std::setprecision(0) << s->volumeMm3 << " mm3";
      row(name, s->centroidLps, p, extra.str());
      out.push_back({name, p});
    }

    // --- automatic AC-PC from the atlas -----------------------------------
    if (patientPts.count("anterior-commissure") && patientPts.count("posterior-commissure")) {
      // A midline point high above the commissures in MNI space.
      const stx::Vec3 mspMni = stx::rasToLps(stx::Vec3(0.0, -10.0, 45.0));
      const stx::Vec3 msp = warp.toPatient(mspMni);
      const stx::Vec3 ac = patientPts["anterior-commissure"], pc = patientPts["posterior-commissure"];
      out.push_back({"AC", ac});
      out.push_back({"PC", pc});
      out.push_back({"MSP", msp});
      const stx::AcPcFrame frame(ac, pc, msp);
      std::cout << std::setprecision(1) << "\nAtlas-derived AC-PC: length " << frame.acPcLength()
                << " mm (label centroids; the classical AC/PC points are the bundle edges, ~1-2 mm away)\n"
                << "Atlas structures in AC-PC coordinates (x right, y anterior, z up; MCP origin):\n";
      for (const char* name : {"right-subthalamic-nuclei", "left-subthalamic-nuclei",
                               "right-globus-pallidus-interna", "left-globus-pallidus-interna"}) {
        if (!patientPts.count(name)) continue;
        const stx::Vec3 a = frame.fromLps(patientPts[name]);
        std::cout << "  " << std::left << std::setw(30) << name << std::right << "(" << std::setw(6)
                  << a.x() << std::setw(7) << a.y() << std::setw(7) << a.z() << ")\n";
      }
      std::cout << "  classical STN (+-12, -2, -4), GPi (+-20, +2, -4)\n";

      if (!manualAcpc.empty()) {
        const auto manual = stx::AcPcFrame::fromLandmarks(stx::loadLandmarks(manualAcpc));
        std::cout << "Manual vs atlas: AC differs by " << (manual.acLps() - ac).norm()
                  << " mm, PC by " << (manual.pcLps() - pc).norm() << " mm\n";
      }
    }

    stx::saveLandmarks(outDir / "targets.csv", out);
    std::cout << "\nWrote " << outDir.string() << "/{warp/, atlas_in_patient.nii.gz, "
              << "template_in_patient.nii.gz, targets.csv}\n"
              << "View: stx-viewer " << patientPath << " --labels "
              << (outDir / "atlas_in_patient.nii.gz").string() << "\n"
              << "Research/education only. Atlas registration errors of 1-3 mm are normal.\n";
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
