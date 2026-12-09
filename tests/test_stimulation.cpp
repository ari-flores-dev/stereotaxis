// Step 4: lead geometry, the finite-volume field solver against analytic
// solutions, and the axon cable model's textbook behaviour.

#include <cmath>
#include <iostream>

#include "check.h"
#include "stx/stimulation/Axon.h"
#include "stx/stimulation/FieldSolver.h"
#include "stx/stimulation/Lead.h"

using namespace stx;

namespace {

constexpr double kPi = 3.14159265358979323846;

void testLeadGeometry() {
  const LeadModel l = LeadModel::medtronic3389();
  CHECK_NEAR(l.contactCentreMm(0), 2.25, 1e-12);
  CHECK_NEAR(l.contactCentreMm(3), 8.25, 1e-12);
  CHECK(l.contactAt(1.0) == -1);   // insulated tip
  CHECK(l.contactAt(4.0) == 1);
  CHECK(l.contactAt(3.25) == -1);  // gap between 0 and 1
  CHECK_NEAR(LeadModel::medtronic3387().contactCentreMm(3), 2.25 + 9.0, 1e-12);
  CHECK_THROWS(LeadModel::byName("9999"));

  const Trajectory t{Vec3(10, 0, 0), Vec3(10, 0, 80)};
  const auto p = LeadPlacement::onTrajectory(t, l, 1);
  CHECK_VEC_NEAR(p.contactCentre(l, 1), t.target, 1e-12);
  CHECK_VEC_NEAR(p.tip, Vec3(10, 0, -4.25), 1e-12);
}

// Two slabs in series between plate electrodes: a 1D problem with an exact
// discrete answer (a resistor chain).
void testSeriesSlabs() {
  const long nz = 21;
  Volume sigma = Volume::create({3, 3, nz}, Vec3::Ones(), Vec3::Zero());
  Volume lab = Volume::create({3, 3, nz}, Vec3::Ones(), Vec3::Zero());
  for (long k = 0; k < nz; ++k)
    for (long j = 0; j < 3; ++j)
      for (long i = 0; i < 3; ++i) {
        sigma.at({i, j, k}) = k < 10 ? 1.0f : 3.0f;
        if (k == 0) lab.at({i, j, k}) = 1;
        if (k == nz - 1) lab.at({i, j, k}) = 2;
      }
  VolumeConductor vc{sigma, lab, {1.0, 0.0}};
  SolverOptions o;
  o.boundary = OuterBoundary::Insulated;
  o.tolerance = 1e-12;
  const auto sol = solvePotential(vc, o);
  CHECK(sol.converged);
  // Faces: 9 at sigma 1, one at harmonic(1, 3) = 1.5, 10 at sigma 3.
  const double R = 9.0 / 1 + 1 / 1.5 + 10.0 / 3;  // 13, per (1 mm^2 / 1 mm) column
  CHECK_NEAR(sol.potential.at({1, 1, 9}), 1.0 - 9.0 / R, 1e-6);  // stored as float
  CHECK_NEAR(sol.potential.at({0, 2, 15}), (5.0 / 3) / R, 1e-6);
  const double I = 9 * 1e-3 / R;  // 9 columns, A/h = 1 mm = 1e-3 m
  CHECK_NEAR(electrodeCurrent(vc, sol.potential, 1, o), I, 1e-6 * I);
  CHECK_NEAR(electrodeCurrent(vc, sol.potential, 2, o), -I, 1e-6 * I);
}

// A spherical electrode in an infinite homogeneous medium: V = V0 a / r and
// I = 4 pi sigma a V0. Checks the far-field boundary and the current.
void testSphere() {
  const double h = 0.25, a = 2.0, sig = 0.2;
  const long n = 81;  // +-10 mm
  const Vec3 origin = Vec3::Constant(-10.0);
  Volume sigma = Volume::create({81, 81, 81}, Vec3::Constant(h), origin);
  Volume lab = Volume::create({81, 81, 81}, Vec3::Constant(h), origin);
  for (long k = 0; k < n; ++k)
    for (long j = 0; j < n; ++j)
      for (long i = 0; i < n; ++i) {
        sigma.at({i, j, k}) = static_cast<float>(sig);
        if (sigma.indexToLps(Vec3(i, j, k)).norm() <= a) lab.at({i, j, k}) = 1;
      }
  VolumeConductor vc{sigma, lab, {1.0}};
  SolverOptions farField;
  farField.tolerance = 1e-8;
  const auto sol = solvePotential(vc, farField);
  CHECK(sol.converged);
  for (double r : {3.0, 5.0, 8.0}) {
    const double v = sol.potential.sampleLps(Vec3(r, 0, 0));
    CHECK_NEAR(v, a / r, 0.06 * a / r);
  }
  const double I = electrodeCurrent(vc, sol.potential, 1, farField);
  const double Iexact = 4 * kPi * sig * a * 1e-3;
  std::cout << "sphere: I = " << I << " A, exact " << Iexact << " A, CG iterations "
            << sol.iterations << '\n';
  CHECK_NEAR(I, Iexact, 0.06 * Iexact);
  // A grounded box 8 mm from the electrode draws more current than infinity.
  SolverOptions gnd = farField;
  gnd.boundary = OuterBoundary::Ground;
  const auto solG = solvePotential(vc, gnd);
  CHECK(electrodeCurrent(vc, solG.potential, 1, gnd) > 1.1 * I);
  // |E| = V0 a / r^2 (V/mm) away from the electrode.
  Volume valid = Volume::create(sigma.size(), sigma.spacing(), sigma.origin());
  for (std::size_t i = 0; i < valid.voxelCount(); ++i) valid.data()[i] = lab.data()[i] < 0.5f;
  const Volume E = fieldMagnitude(sol.potential, valid);
  CHECK_NEAR(E.sampleLps(Vec3(0, 5, 0)), a / 25, 0.08 * a / 25);
}

void testFieldOfLinearPotential() {
  Mat3 R = Eigen::AngleAxisd(0.4, Vec3(1, 2, 3).normalized()).toRotationMatrix();
  Volume v = Volume::create({12, 10, 8}, Vec3(0.5, 0.7, 1.1), Vec3(3, -2, 5), R);
  Volume ok = Volume::create(v.size(), v.spacing(), v.origin(), R);
  const Vec3 grad(0.3, -0.1, 0.2);
  for (long k = 0; k < 8; ++k)
    for (long j = 0; j < 10; ++j)
      for (long i = 0; i < 12; ++i) {
        v.at({i, j, k}) = static_cast<float>(grad.dot(v.indexToLps(Vec3(i, j, k))));
        ok.at({i, j, k}) = 1;
      }
  const Volume E = fieldMagnitude(v, ok);
  CHECK_NEAR(E.at({0, 0, 0}), grad.norm(), 1e-4);
  CHECK_NEAR(E.at({6, 5, 4}), grad.norm(), 1e-4);
  CHECK_NEAR(E.at({11, 9, 7}), grad.norm(), 1e-4);
}

void testLeadInHomogeneousTissue() {
  const LeadModel l = LeadModel::medtronic3389();
  LeadPlacement p;
  p.tip = Vec3(1, 2, 3);
  p.axis = Vec3(0.3, -0.2, 1).normalized();
  LeadDomainOptions o;
  o.halfWidthMm = 8;
  o.belowTipMm = 5;
  o.aboveContactsMm = 5;
  const auto lc = buildLeadConductor(l, p, nullptr, 0.2, {{1, 1.0}}, o);
  SolverOptions so;
  so.farFieldCentreLps = p.contactCentre(l, 1);
  const auto sol = solvePotential(lc.conductor, so);
  CHECK(sol.converged);
  const double I = electrodeCurrent(lc.conductor, sol.potential, 2, so);
  const double Z = 1.0 / I;
  std::cout << "3389 contact 1, 0.2 S/m: impedance " << Z << " ohm, CG iterations "
            << sol.iterations << '\n';
  CHECK(Z > 300 && Z < 2000);
  // Rotational symmetry about the lead axis.
  const Mat3 D = lc.tissue.direction();
  const Vec3 c = p.contactCentre(l, 1);
  const double vx = sol.potential.sampleLps(c + 2.0 * D.col(0));
  const double vy = sol.potential.sampleLps(c - 2.0 * D.col(1));
  CHECK_NEAR(vx, vy, 0.02 * vx);
  // Floating contact 0 sits between the active contact and ground.
  const double v0 = sol.potential.sampleLps(p.contactCentre(l, 0));
  CHECK(v0 > 0.05 && v0 < 1.0);
  // Insulation carries no potential of its own; tissue next to the active
  // contact is close to its potential.
  CHECK(sol.potential.sampleLps(c + 0.9 * D.col(0)) > 0.6);
}

// Point current source above an axon: Ve = I / (4 pi sigma r).
std::vector<double> pointSourceVe(double distanceMm, const AxonParams& p) {
  std::vector<double> ve;
  for (const Vec3& n : axonNodes(Vec3(0, 0, 0), Vec3::UnitX(), p)) {
    const double r = (n - Vec3(0, distanceMm, 0)).norm();
    ve.push_back(1e-3 / (4 * kPi * 0.2 * r * 1e-3));  // volts per mA in 0.2 S/m
  }
  return ve;
}

void testAxon() {
  AxonParams p;
  const auto ve1 = pointSourceVe(1.0, p), ve2 = pointSourceVe(2.0, p);
  // At rest without stimulus.
  CHECK(std::abs(simulateAxon(ve1, 0.0, p).peakMv) < 1e-6);
  CHECK(!simulateAxon(ve1, 0.0, p).fired);
  // Activating function: negative under a positive Ve peak, so a cathodic
  // (negative) pulse depolarises the node nearest the electrode.
  const auto f = activatingFunction(ve1, p);
  CHECK(f[static_cast<std::size_t>(p.nodes / 2)] < 0);

  const double c1 = activationThreshold(ve1, -1, p), c2 = activationThreshold(ve2, -1, p);
  const double a1 = activationThreshold(ve1, +1, p);
  PulseParams wide;
  wide.widthUs = 200;
  const double c1wide = activationThreshold(ve1, -1, p, wide);
  AxonParams big = p;
  big.fiberDiameterUm = 10.0;
  const double c2big = activationThreshold(pointSourceVe(2.0, big), -1, big);
  std::cout << "axon thresholds (mA, 5.7 um, 60 us): cathodic 1 mm " << c1 << ", 2 mm " << c2
            << ", anodic 1 mm " << a1 << "; 200 us " << c1wide << "; 10 um at 2 mm " << c2big
            << '\n';
  CHECK(std::isfinite(c1) && c1 > 0.01 && c1 < 5);
  CHECK(c2 > 2 * c1);         // farther = harder (roughly ~ r^2)
  CHECK(a1 > 2 * c1);         // anodic needs several times more
  CHECK(c1wide < c1);         // strength-duration
  CHECK(c2big < c2);          // bigger fibres are easier to excite
  // Just above threshold the AP starts at the node under the electrode.
  const auto r = simulateAxon(ve1, -1.05 * c1, p);
  CHECK(r.fired);
  CHECK(std::abs(r.initiationNode - p.nodes / 2) <= 1);
}

}  // namespace

int main() {
  testLeadGeometry();
  testSeriesSlabs();
  testFieldOfLinearPotential();
  testSphere();
  testLeadInHomogeneousTissue();
  testAxon();
  return check::finish();
}
