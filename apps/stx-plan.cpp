// stx-plan: plan a safe straight trajectory to a deep target.
//
//   stx-plan PATIENT_T1 --atlas-dir atlas_out [--target NAME | --target-lps X Y Z]
//            [--entry-lps X Y Z] [--out-dir plan_out] [--step DEG]
//
// Needs the output of `stx-atlas` for the same T1 (the warp, atlas labels
// and atlas AC/PC/MSP). Then:
//   1. brings the template brain and head masks onto the patient
//   2. segments the patient's CSF (k-means on T1 intensity inside the brain)
//      and adds the atlas ventricles: these are the structures to avoid
//   3. checks the ventricle masks' topology (Betti numbers)
//   4. computes an exact distance map from the risk mask
//   5. scores a given entry, or searches entry angles for the safest path
// Writes trajectory.csv (target + entry), risk_mask.nii.gz,
// risk_distance.nii.gz and probe_eye.nii.gz (resampled in trajectory
// coordinates: target at the origin, z along the path).

#include <iomanip>
#include <iostream>
#include <optional>

#include "stx/atlas/Atlas.h"
#include "stx/core/AcPc.h"
#include "stx/core/Landmarks.h"
#include "stx/core/Topology.h"
#include "stx/io/ImageIO.h"
#include "stx/planning/Segmentation.h"
#include "stx/planning/Trajectory.h"
#include "stx/registration/TemplateWarp.h"

namespace fs = std::filesystem;

namespace {

int usage() {
  std::cerr << "usage: stx-plan PATIENT_T1 --atlas-dir DIR [--target NAME | --target-lps X Y Z]\n"
               "                [--entry-lps X Y Z] [--out-dir DIR] [--step DEG]\n"
               "                [--brain-mask M] [--head-mask M] [--labels TSV]\n";
  return 2;
}

void printCandidate(int rank, const stx::Candidate& c, double radius) {
  const stx::Vec3 e = stx::lpsToRas(c.trajectory.entry);
  std::cout << std::fixed << std::setprecision(1) << std::setw(3) << rank << "  sag " << std::setw(5)
            << c.angles.sagittalDeg << "  cor " << std::setw(5) << c.angles.coronalDeg << "  len "
            << std::setw(5) << c.score.lengthMm << "  min dist " << std::setw(5)
            << c.score.minDistanceMm << " mm at depth " << std::setw(5) << c.score.depthAtMinMm
            << "  clearance " << std::setw(5) << c.score.clearanceMm(radius) << "  entry RAS ("
            << e.x() << ", " << e.y() << ", " << e.z() << ")\n";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  const std::string patientPath = argv[1];
  fs::path atlasDir, outDir = "plan_out";
  std::string targetName = "right-subthalamic-nuclei";
  std::optional<stx::Vec3> targetLps, entryLps;
  std::string brainMaskPath = "data/mni/tpl-MNI152NLin2009cAsym_res-01_desc-brain_mask.nii.gz";
  std::string headMaskPath = "data/mni/tpl-MNI152NLin2009cAsym_res-01_desc-head_mask.nii.gz";
  std::string labelTsv = "data/atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv";
  stx::PlannerOptions popts;
  auto vec = [&](int& i) {
    if (i + 3 >= argc) throw std::invalid_argument("expected X Y Z");
    stx::Vec3 v(std::stod(argv[i + 1]), std::stod(argv[i + 2]), std::stod(argv[i + 3]));
    i += 3;
    return v;
  };
  try {
    for (int i = 2; i < argc; ++i) {
      const std::string a = argv[i];
      if (a == "--atlas-dir" && i + 1 < argc) atlasDir = argv[++i];
      else if (a == "--out-dir" && i + 1 < argc) outDir = argv[++i];
      else if (a == "--target" && i + 1 < argc) targetName = argv[++i];
      else if (a == "--target-lps") targetLps = vec(i);
      else if (a == "--entry-lps") entryLps = vec(i);
      else if (a == "--step" && i + 1 < argc) popts.stepDeg = std::stod(argv[++i]);
      else if (a == "--brain-mask" && i + 1 < argc) brainMaskPath = argv[++i];
      else if (a == "--head-mask" && i + 1 < argc) headMaskPath = argv[++i];
      else if (a == "--labels" && i + 1 < argc) labelTsv = argv[++i];
      else return usage();
    }
    if (atlasDir.empty()) return usage();

    const stx::Volume patient = stx::loadVolume(patientPath);
    const stx::TemplateWarp warp = stx::TemplateWarp::load(atlasDir / "warp");
    const auto lms = stx::loadLandmarks(atlasDir / "targets.csv");
    const stx::AcPcFrame frame = stx::AcPcFrame::fromLandmarks(lms);
    fs::create_directories(outDir);

    // --- 1. masks on the patient grid -----------------------------------------
    std::cout << "Warping template brain and head masks onto the patient...\n";
    const stx::Volume brain =
        stx::thresholdMask(warp.imageToPatient(stx::loadVolume(brainMaskPath), patient), 0.5f);
    const stx::Volume head =
        stx::thresholdMask(warp.imageToPatient(stx::loadVolume(headMaskPath), patient), 0.5f);

    // --- 2. risk structures ---------------------------------------------------
    const auto centres = stx::kMeansIntensities(patient, brain, 3);
    std::cout << std::fixed << std::setprecision(1) << "T1 tissue classes (k-means): CSF "
              << centres[0] << ", grey " << centres[1] << ", white " << centres[2] << '\n';
    const stx::Volume csf = stx::classMask(patient, brain, centres, 0);
    const stx::Atlas atlas(stx::loadVolume(atlasDir / "atlas_in_patient.nii.gz"),
                           stx::Atlas::readLabelTable(labelTsv));
    auto labelOf = [&](const std::string& name) {
      for (const auto& [l, n] : atlas.names())
        if (n == name) return l;
      return -1;
    };
    std::vector<int> ventricleLabels;
    for (const char* n : {"left-lateral-ventricle", "right-lateral-ventricle", "third-ventricle",
                          "fourth-ventricle"})
      if (labelOf(n) > 0) ventricleLabels.push_back(labelOf(n));
    const stx::Volume ventricles = stx::labelMask(atlas.labels(), ventricleLabels);
    const stx::Volume risk = stx::maskOr(csf, ventricles);
    stx::saveVolume(risk, outDir / "risk_mask.nii.gz");

    // --- 3. topology QC of the atlas ventricles -------------------------------
    std::cout << "\nVentricle mask topology (expect b0=1, b1=0, b2=0 for each):\n";
    for (const char* n : {"left-lateral-ventricle", "right-lateral-ventricle", "third-ventricle"}) {
      const int l = labelOf(n);
      if (l < 0) continue;
      const stx::Betti b = stx::topology(stx::labelMask(atlas.labels(), {l}));
      std::cout << "  " << std::left << std::setw(26) << n << std::right << "pieces " << b.b0
                << "  tunnels " << b.b1 << "  cavities " << b.b2 << "  (Euler " << b.euler << ")"
                << ((b.b0 == 1 && b.b1 == 0 && b.b2 == 0) ? "" : "  <- check segmentation") << '\n';
    }

    // --- 4. distance map ------------------------------------------------------
    std::cout << "\nComputing distance map...\n";
    const stx::Volume dist = stx::distanceMap(risk);
    stx::saveVolume(dist, outDir / "risk_distance.nii.gz");

    // --- 5. target ------------------------------------------------------------
    stx::Vec3 target;
    if (targetLps) {
      target = *targetLps;
    } else {
      bool found = false;
      for (const auto& lm : lms)
        if (lm.label == targetName) {
          target = lm.lps;
          found = true;
        }
      if (!found) throw std::invalid_argument("target '" + targetName + "' not in targets.csv");
    }
    const stx::Vec3 tAcPc = frame.fromLps(target);
    const int side = tAcPc.x() >= 0 ? +1 : -1;
    std::cout << std::setprecision(1) << "Target " << (targetLps ? "point" : targetName)
              << "  AC-PC (" << tAcPc.x() << ", " << tAcPc.y() << ", " << tAcPc.z() << ")  side "
              << (side > 0 ? "right" : "left") << "\n\n";

    stx::Trajectory chosen;
    if (entryLps) {
      chosen = {target, *entryLps};
      const auto s = stx::scorePath(dist, chosen, &brain, 0.5, popts.skipNearTargetMm);
      const auto a = stx::anglesInAcPc(chosen, frame);
      printCandidate(0, {chosen, a, s}, popts.deviceRadiusMm);
    } else {
      std::cout << "Searching entry angles (sagittal " << popts.sagittalMinDeg << "-"
                << popts.sagittalMaxDeg << ", coronal " << popts.coronalMinDeg << "-"
                << popts.coronalMaxDeg << ", step " << popts.stepDeg << " deg)\n";
      const auto best = stx::planTrajectories(target, side, frame, dist, head, &brain, popts);
      if (best.empty()) throw std::runtime_error("no trajectory found (is the head mask OK?)");
      int r = 1;
      for (const auto& c : best) printCandidate(r++, c, popts.deviceRadiusMm);
      chosen = best.front().trajectory;
    }

    stx::saveLandmarks(outDir / "trajectory.csv", {{"target", chosen.target}, {"entry", chosen.entry}});
    stx::saveVolume(stx::trajectoryAlignedVolume(patient, chosen, 30.0, 0.5, 10.0, /*localFrame=*/true), outDir / "probe_eye.nii.gz");
    std::cout << "\nWrote " << outDir.string()
              << "/{trajectory.csv, risk_mask.nii.gz, risk_distance.nii.gz, probe_eye.nii.gz}\n"
              << "View: stx-viewer " << patientPath << " --trajectory "
              << (outDir / "trajectory.csv").string() << " --overlay "
              << (outDir / "risk_mask.nii.gz").string() << "\n"
              << "Probe's-eye: stx-viewer " << (outDir / "probe_eye.nii.gz").string()
              << " --cursor 0 0 0\n"
              << "  (trajectory coordinates: target at 0,0,0, z = depth toward the entry;\n"
              << "   axial view = looking down the path; ignore the L/R/A/P letters)\n"
              << "CSF is a proxy for vessels; real planning uses contrast MRI or angiography.\n"
              << "Research/education only.\n";
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
