// stx-stim: model deep brain stimulation along a planned trajectory.
//
//   stx-stim PATIENT_T1 --atlas-dir atlas_out --trajectory plan_out/trajectory.csv
//            [--lead 3389|3387] [--contact K] [--contact-at-target K]
//            [--amplitude V | --current-ma MA] [--pulse-width US] [--fiber UM]
//            [--threshold V_PER_MM] [--homogeneous S_PER_M] [--encapsulation MM]
//            [--spacing MM] [--half-width MM] [--no-axons] [--out-dir stim_out]
//
//   1. places the lead on the trajectory (contact K's centre on the target)
//   2. builds tissue conductivity: k-means CSF / grey / white on the T1 plus
//      the atlas ventricles (or one homogeneous value)
//   3. solves div(sigma grad V) = 0 for 1 V on the active contact (finite
//      volumes + conjugate gradient), gives the impedance, then scales to the
//      requested voltage or current (the problem is linear)
//   4. VTA = tissue where |E| >= threshold (default 0.2 V/mm); which atlas
//      structures it covers
//   5. axon model: activation thresholds of myelinated axons crossing the
//      lead, the fibre-based activation radius, and the |E| at threshold
// Writes potential.nii.gz (lead grid), efield.nii.gz and vta.nii.gz (patient
// grid), lead.csv, lead_trajectory.csv and axon_thresholds.csv.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>

#include "stx/atlas/Atlas.h"
#include "stx/core/Landmarks.h"
#include "stx/io/ImageIO.h"
#include "stx/planning/Segmentation.h"
#include "stx/registration/ImageRegistration.h"
#include "stx/registration/TemplateWarp.h"
#include "stx/stimulation/Axon.h"
#include "stx/stimulation/FieldSolver.h"

namespace fs = std::filesystem;

namespace {

// Low-frequency conductivities (S/m), SimNIBS standard values.
constexpr double kCsfS = 1.654, kGreyS = 0.275, kWhiteS = 0.126;
constexpr double kPi = 3.14159265358979323846;

int usage() {
  std::cerr
      << "usage: stx-stim PATIENT_T1 --atlas-dir DIR --trajectory CSV\n"
         "                [--lead 3389|3387] [--contact K] [--contact-at-target K]\n"
         "                [--amplitude V | --current-ma MA] [--pulse-width US] [--fiber UM]\n"
         "                [--threshold V_PER_MM] [--homogeneous S_PER_M] [--encapsulation MM]\n"
         "                [--spacing MM] [--half-width MM] [--no-axons] [--out-dir DIR]\n"
         "                [--brain-mask M] [--labels TSV]\n";
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  const std::string patientPath = argv[1];
  fs::path atlasDir, trajectoryPath, outDir = "stim_out";
  std::string leadName = "3389";
  int contact = 1;
  std::optional<int> contactAtTarget;
  double amplitudeV = -3.0, threshold = 0.2;
  std::optional<double> currentMa, homogeneous;
  bool axons = true;
  stx::AxonParams axon;
  stx::PulseParams pulse;
  stx::LeadDomainOptions dom;
  std::string brainMaskPath = "data/mni/tpl-MNI152NLin2009cAsym_res-01_desc-brain_mask.nii.gz";
  std::string labelTsv = "data/atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv";
  try {
    for (int i = 2; i < argc; ++i) {
      const std::string a = argv[i];
      auto next = [&]() -> std::string {
        if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
        return argv[++i];
      };
      if (a == "--atlas-dir") atlasDir = next();
      else if (a == "--trajectory") trajectoryPath = next();
      else if (a == "--out-dir") outDir = next();
      else if (a == "--lead") leadName = next();
      else if (a == "--contact") contact = std::stoi(next());
      else if (a == "--contact-at-target") contactAtTarget = std::stoi(next());
      else if (a == "--amplitude") amplitudeV = std::stod(next());
      else if (a == "--current-ma") currentMa = std::stod(next());
      else if (a == "--pulse-width") pulse.widthUs = std::stod(next());
      else if (a == "--fiber") axon.fiberDiameterUm = std::stod(next());
      else if (a == "--threshold") threshold = std::stod(next());
      else if (a == "--homogeneous") homogeneous = std::stod(next());
      else if (a == "--encapsulation") dom.encapsulationMm = std::stod(next());
      else if (a == "--spacing") dom.spacingMm = std::stod(next());
      else if (a == "--half-width") dom.halfWidthMm = std::stod(next());
      else if (a == "--no-axons") axons = false;
      else if (a == "--brain-mask") brainMaskPath = next();
      else if (a == "--labels") labelTsv = next();
      else return usage();
    }
    if (atlasDir.empty() || trajectoryPath.empty()) return usage();

    // --- 1. lead ---------------------------------------------------------------
    const stx::LeadModel lead = stx::LeadModel::byName(leadName);
    stx::Trajectory traj;
    for (const auto& lm : stx::loadLandmarks(trajectoryPath)) {
      if (lm.label == "target") traj.target = lm.lps;
      if (lm.label == "entry") traj.entry = lm.lps;
    }
    if (traj.length() < 1) throw std::invalid_argument("trajectory needs 'target' and 'entry' rows");
    const auto placement =
        stx::LeadPlacement::onTrajectory(traj, lead, contactAtTarget.value_or(contact));
    if (contact < 0 || contact >= lead.contacts) throw std::invalid_argument("bad --contact");
    const stx::Vec3 active = placement.contactCentre(lead, contact);
    fs::create_directories(outDir);
    std::cout << std::fixed << std::setprecision(2) << lead.name << ", contact " << contact
              << " active (" << (currentMa ? "current" : "voltage") << " controlled: "
              << (currentMa ? *currentMa : amplitudeV) << (currentMa ? " mA" : " V") << ", "
              << pulse.widthUs << " us)\n";

    // --- 2. conductivity ------------------------------------------------------
    const stx::Volume patient = stx::loadVolume(patientPath);
    const stx::Atlas atlas(stx::loadVolume(atlasDir / "atlas_in_patient.nii.gz"),
                           stx::Atlas::readLabelTable(labelTsv));
    stx::Volume sigma;
    if (!homogeneous) {
      std::cout << "Tissue classes (k-means on T1) -> conductivity: CSF " << kCsfS << ", grey "
                << kGreyS << ", white " << kWhiteS << " S/m\n";
      const stx::TemplateWarp warp = stx::TemplateWarp::load(atlasDir / "warp");
      const stx::Volume brain =
          stx::thresholdMask(warp.imageToPatient(stx::loadVolume(brainMaskPath), patient), 0.5f);
      const auto centres = stx::kMeansIntensities(patient, brain, 3);
      std::vector<int> vent;
      for (const auto& [l, n] : atlas.names())
        if (n.find("ventricle") != std::string::npos) vent.push_back(l);
      const stx::Volume ventricles = stx::labelMask(atlas.labels(), vent);
      sigma = stx::Volume::create(patient.size(), patient.spacing(), patient.origin(),
                                  patient.direction());
      for (int cls = 0; cls < 3; ++cls) {
        const stx::Volume m = stx::classMask(patient, brain, centres, cls);
        const double s = cls == 0 ? kCsfS : cls == 1 ? kGreyS : kWhiteS;
        for (std::size_t i = 0; i < sigma.voxelCount(); ++i)
          if (m.data()[i] > 0.5f) sigma.data()[i] = static_cast<float>(s);
      }
      for (std::size_t i = 0; i < sigma.voxelCount(); ++i)
        if (ventricles.data()[i] > 0.5f) sigma.data()[i] = static_cast<float>(kCsfS);
    } else {
      std::cout << "Homogeneous tissue, " << *homogeneous << " S/m\n";
    }
    const double defaultS = homogeneous.value_or(kGreyS);
    const auto lc = stx::buildLeadConductor(lead, placement, homogeneous ? nullptr : &sigma,
                                            defaultS, {{contact, 1.0}}, dom);
    {
      // Tissue mix within 5 mm of the active contact.
      int n = 0, csf = 0, grey = 0, white = 0;
      const auto* s = lc.conductor.conductivity.data();
      const auto* t = lc.tissue.data();
      const stx::Size3 sz = lc.tissue.size();
      for (std::size_t k = 0; k < sz[2]; ++k)
        for (std::size_t j = 0; j < sz[1]; ++j)
          for (std::size_t i = 0; i < sz[0]; ++i) {
            const std::size_t idx = i + sz[0] * (j + sz[1] * k);
            if (t[idx] < 0.5f) continue;
            const stx::Vec3 p = lc.tissue.indexToLps(stx::Vec3(double(i), double(j), double(k)));
            if ((p - active).norm() > 5.0) continue;
            ++n;
            if (std::abs(s[idx] - kCsfS) < 1e-3) ++csf;
            else if (std::abs(s[idx] - kWhiteS) < 1e-3) ++white;
            else ++grey;
          }
      if (!homogeneous && n)
        std::cout << std::setprecision(0) << "Tissue within 5 mm of the contact: CSF "
                  << 100.0 * csf / n << "%, grey " << 100.0 * grey / n << "%, white "
                  << 100.0 * white / n << "%\n";
    }

    // --- 3. solve ---------------------------------------------------------------
    const stx::Size3 gs = lc.tissue.size();
    std::cout << std::setprecision(2) << "Grid " << gs[0] << " x " << gs[1] << " x " << gs[2]
              << " at " << dom.spacingMm << " mm (" << (gs[0] * gs[1] * gs[2]) / 1000000.0
              << " M voxels), far-field boundary\nSolving div(sigma grad V) = 0 ...\n";
    stx::SolverOptions so;
    so.farFieldCentreLps = active;
    so.onIteration = [](int it, double r) {
      if (it % 500 == 0) std::cout << "  CG iteration " << it << "  residual " << std::scientific
                                   << std::setprecision(1) << r << std::fixed << '\n';
    };
    const auto sol = stx::solvePotential(lc.conductor, so);
    const double iUnit = stx::electrodeCurrent(lc.conductor, sol.potential, contact + 1, so);
    const double impedance = 1.0 / iUnit;
    const double scale = currentMa ? (*currentMa * 1e-3) / iUnit : amplitudeV;  // volts on contact
    std::cout << std::setprecision(0) << "  " << sol.iterations << " iterations, residual "
              << std::scientific << std::setprecision(1) << sol.relativeResidual << std::fixed
              << (sol.converged ? "" : "  (NOT converged)") << '\n'
              << std::setprecision(0) << "Impedance " << impedance << " ohm"
              << std::setprecision(2) << "  ->  " << scale << " V drives " << scale * iUnit * 1e3
              << " mA\n";
    stx::Volume potential = sol.potential;
    for (std::size_t i = 0; i < potential.voxelCount(); ++i)
      potential.data()[i] = static_cast<float>(potential.data()[i] * scale);
    stx::saveVolume(potential, outDir / "potential.nii.gz");

    // --- 4. E-field VTA ---------------------------------------------------------
    const stx::Volume E = stx::fieldMagnitude(potential, lc.tissue);
    const double voxMm3 = std::pow(dom.spacingMm, 3);
    std::size_t nVta = 0;
    for (std::size_t i = 0; i < E.voxelCount(); ++i) nVta += E.data()[i] >= threshold;
    // Radius at the active contact's mid-plane, averaged over 16 directions.
    const stx::Mat3 D = lc.tissue.direction();
    double radiusSum = 0;
    for (int a = 0; a < 16; ++a) {
      const stx::Vec3 dir = std::cos(a * kPi / 8) * D.col(0) + std::sin(a * kPi / 8) * D.col(1);
      double r = lead.radiusMm();
      while (r < dom.halfWidthMm && E.sampleLps(active + (r + 0.05) * dir) >= threshold) r += 0.05;
      radiusSum += r;
    }
    const double eRadius = radiusSum / 16;
    std::cout << std::setprecision(1) << "\nE-field VTA (|E| >= " << std::setprecision(2)
              << threshold << " V/mm): " << std::setprecision(1) << nVta * voxMm3
              << " mm^3, radius at the contact " << eRadius << " mm\n";
    const stx::Volume Epatient = stx::resampleInto(E, patient, stx::Affine3::Identity(), 0.0f);
    stx::saveVolume(Epatient, outDir / "efield.nii.gz");
    stx::saveVolume(stx::thresholdMask(Epatient, static_cast<float>(threshold)),
                    outDir / "vta.nii.gz");

    // Atlas structures inside the VTA, counted on the fine lead grid.
    const stx::Volume labLead = stx::resampleInto(atlas.labels(), E, stx::Affine3::Identity(),
                                                  0.0f, /*nearest=*/true);
    std::map<int, std::size_t> hits;
    for (std::size_t i = 0; i < E.voxelCount(); ++i)
      if (E.data()[i] >= threshold) ++hits[static_cast<int>(std::lround(labLead.data()[i]))];
    std::map<int, double> structVol;
    for (const auto& s : atlas.structures()) structVol[s.label] = s.volumeMm3;
    std::vector<std::pair<double, int>> order;
    for (const auto& [l, n] : hits)
      if (l > 0) order.push_back({n * voxMm3, l});
    std::sort(order.rbegin(), order.rend());
    std::cout << "Structures in the VTA:\n";
    for (const auto& [v, l] : order) {
      if (v < 0.5) continue;
      std::cout << "  " << std::left << std::setw(30) << (atlas.names().count(l) ? atlas.names().at(l) : std::to_string(l)) << std::right
                << std::setw(7) << v << " mm^3";
      if (structVol[l] > 0) std::cout << "  (" << std::setw(4) << 100.0 * v / structVol[l] << "% of it)";
      std::cout << '\n';
    }

    // --- 5. axons ------------------------------------------------------------------
    if (axons) {
      std::cout << std::setprecision(1) << "\nAxon model: " << axon.fiberDiameterUm
                << " um myelinated fibres crossing the lead (along the lead grid's x axis),\n"
                << "  CRRSS nodes, " << pulse.widthUs << " us "
                << (scale < 0 ? "cathodic" : "anodic") << " pulse. Thresholds:\n";
      struct Row { double y, z, thr, eAtThr; };
      std::vector<double> ys, zs;
      for (double y = 1.0; y <= 7.0 + 1e-9; y += 0.5) ys.push_back(y);
      const double zc = lead.contactCentreMm(contact);
      for (double z = zc - 6; z <= zc + 6 + 1e-9; z += 0.5) zs.push_back(z);
      std::vector<Row> rows(ys.size() * zs.size());
      const stx::Volume& unitV = sol.potential;
      const stx::Volume unitE = stx::fieldMagnitude(unitV, lc.tissue);
      const double maxAmp = 25.0;  // volts on the contact
#pragma omp parallel for schedule(dynamic)
      for (long q = 0; q < static_cast<long>(rows.size()); ++q) {
        const double y = ys[static_cast<std::size_t>(q) % ys.size()];
        const double z = zs[static_cast<std::size_t>(q) / ys.size()];
        const stx::Vec3 c = placement.pointAt(z) + y * D.col(1);
        std::vector<double> ve;
        for (const auto& n : stx::axonNodes(c, D.col(0), axon)) {
          double v = unitV.sampleLps(n);
          // Beyond the grid, continue with the far-field point-source potential
          // V = I / (4 pi sigma r) that the boundary condition assumes.
          if (std::isnan(v)) v = iUnit / (4 * kPi * defaultS * (n - active).norm() * 1e-3);
          ve.push_back(v);
        }
        // Threshold in volts on the contact (unit solution = 1 V).
        const double thr = stx::activationThreshold(ve, scale < 0 ? -1 : 1, axon, pulse, maxAmp, 0.02);
        rows[static_cast<std::size_t>(q)] = {y, z - zc, thr, thr * unitE.sampleLps(c)};
      }
      std::ofstream csv(outDir / "axon_thresholds.csv");
      csv << "distance_from_axis_mm,height_above_contact_mm,threshold_V,threshold_mA,E_at_threshold_V_per_mm\n";
      for (const auto& r : rows)
        csv << r.y << ',' << r.z << ',' << r.thr << ',' << r.thr * iUnit * 1e3 << ','
            << r.eAtThr << '\n';
      // Activation radius at the contact's mid-plane, and an axisymmetric volume.
      const double amp = std::abs(scale);
      double fibreRadius = 0, fibreVol = 0;
      std::vector<double> eThr;
      for (const auto& r : rows) {
        if (r.thr <= amp) {
          fibreVol += kPi * ((r.y + 0.25) * (r.y + 0.25) - (r.y - 0.25) * (r.y - 0.25)) * 0.5;
          if (std::abs(r.z) < 1e-9) fibreRadius = std::max(fibreRadius, r.y);
        }
        if (std::abs(r.z) <= 0.75 && std::isfinite(r.thr)) eThr.push_back(r.eAtThr);
      }
      std::cout << "  distance (mm)  threshold at contact level\n";
      for (const auto& r : rows)
        if (std::abs(r.z) < 1e-9 && std::fmod(r.y, 1.0) < 1e-9)
          std::cout << "  " << std::setw(8) << r.y << "      " << std::setprecision(2)
                    << std::setw(6) << r.thr << " V = " << std::setw(6) << r.thr * iUnit * 1e3
                    << " mA   (|E| there " << r.eAtThr << " V/mm)\n"
                    << std::setprecision(1);
      std::sort(eThr.begin(), eThr.end());
      const double eMed = eThr.empty() ? 0 : eThr[eThr.size() / 2];
      std::cout << "Fibre activation at " << amp << " V: radius " << fibreRadius
                << " mm at the contact, axisymmetric volume " << std::setprecision(0) << fibreVol
                << " mm^3\n"
                << std::setprecision(2) << "|E| at threshold near the contact (median): " << eMed
                << " V/mm  (the E-field VTA used " << threshold << ")\n";
    }

    // --- outputs for the viewer --------------------------------------------------
    std::vector<stx::Landmark> lms{{"tip", placement.tip}};
    for (int k = 0; k < lead.contacts; ++k)
      lms.push_back({"contact" + std::to_string(k), placement.contactCentre(lead, k)});
    stx::saveLandmarks(outDir / "lead.csv", lms);
    stx::saveLandmarks(outDir / "lead_trajectory.csv", {{"target", placement.tip}, {"entry", traj.entry}});
    const stx::Vec3 a = active;
    std::cout << "\nWrote " << outDir.string()
              << "/{potential, efield, vta}.nii.gz, lead.csv, lead_trajectory.csv"
              << (axons ? ", axon_thresholds.csv" : "") << "\nView: stx-viewer " << patientPath
              << " --overlay " << (outDir / "efield.nii.gz").string() << " --overlay-range "
              << threshold << " 2 --trajectory " << (outDir / "lead_trajectory.csv").string()
              << std::setprecision(1) << " --cursor " << a.x() << ' ' << a.y() << ' ' << a.z()
              << "\nModel only: research/education, not for clinical programming.\n";
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
