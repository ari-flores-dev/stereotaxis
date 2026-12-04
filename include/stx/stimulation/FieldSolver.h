#pragma once
// Electric potential in tissue around stimulating electrodes.
//
// At DBS frequencies tissue behaves as a resistor (the quasi-static
// approximation), so the potential V (volts) obeys the steady current
// conservation law
//
//     div( sigma grad V ) = 0     in the tissue
//
// with sigma the conductivity (S/m). Active contacts hold a prescribed
// potential (Dirichlet), insulation carries no current, and the far boundary
// either is grounded, insulated, or behaves as if the domain went on forever.
//
// We discretise on the voxel grid with the finite-volume method: each voxel
// is a node of a resistor network. Two neighbours i, j sharing a face of
// area A at distance h are joined by the conductance
//
//     G_ij = sigma_face * A / h,   sigma_face = 2 sigma_i sigma_j / (sigma_i + sigma_j)
//
// (harmonic mean = two half-voxel resistors in series, which is what keeps
// current conserved across tissue boundaries). Kirchhoff's current law at
// every free voxel gives a sparse, symmetric positive definite system
// A V = b, solved with the Jacobi-preconditioned conjugate gradient method.
// See docs/stimulation.md.

#include <functional>
#include <vector>

#include "stx/core/Volume.h"
#include "stx/stimulation/Lead.h"

namespace stx {

enum class OuterBoundary {
  Ground,     // V = 0 on the box faces (the return electrode is the box)
  Insulated,  // no current leaves the box (bipolar settings)
  FarField,   // V decays like 1/r beyond the box: sigma dV/dn = -sigma V / r.
              // Approximates an infinite medium with a distant return
              // electrode (monopolar DBS: the IPG case in the chest).
};

/// A discretised volume conductor.
struct VolumeConductor {
  Volume conductivity;  // S/m per voxel. 0 = insulator (no current).
  Volume electrodes;    // 0 = free voxel; k >= 1 = held at electrodeVolts[k - 1]
  std::vector<double> electrodeVolts;
};

struct SolverOptions {
  OuterBoundary boundary = OuterBoundary::FarField;
  Vec3 farFieldCentreLps = Vec3::Zero();  // where "r" is measured from (FarField)
  double tolerance = 1e-6;                // relative residual |b - A V| / |b|
  int maxIterations = 20000;
  std::function<void(int iteration, double relResidual)> onIteration;  // every 100 its
};

struct FieldSolution {
  Volume potential;  // volts
  int iterations = 0;
  double relativeResidual = 0;
  bool converged = false;
};

FieldSolution solvePotential(const VolumeConductor& vc, const SolverOptions& opts = {});

/// Net current (amperes) flowing out of electrode `label` into the rest of
/// the conductor and through the outer boundary. Impedance = V / I.
double electrodeCurrent(const VolumeConductor& vc, const Volume& potential, int label,
                        const SolverOptions& opts = {});

/// |E| = |grad V| in V/mm at every voxel where valid >= 0.5 (0 elsewhere).
/// Central differences, one-sided next to invalid voxels or the grid edge.
Volume fieldMagnitude(const Volume& potential, const Volume& valid);

// --- a lead in tissue ------------------------------------------------------

struct LeadDomainOptions {
  double spacingMm = 0.25;
  double halfWidthMm = 12.0;   // box half-width across the lead
  double belowTipMm = 8.0;     // box extent below the tip
  double aboveContactsMm = 10.0;
  double metalS = 1000.0;      // contact conductivity (inactive contacts float)
  double encapsulationMm = 0;  // optional fibrous sheath around the lead
  double encapsulationS = 0.1;
};

/// Activation settings: contact index -> potential (V). Inactive contacts are
/// left as free, highly conductive metal, so they float (equipotential, zero
/// net current) as real unconnected contacts do.
struct ContactSetting {
  int contact = 0;
  double volts = 1.0;
};

struct LeadConductor {
  VolumeConductor conductor;  // on the lead-aligned grid
  Volume tissue;              // 1 = tissue voxel (not lead, not metal)
  LeadModel lead;
  LeadPlacement placement;
};

/// Build the lead-aligned grid (voxel axes x, y across the lead and z along
/// it, so the lead is a staircase cylinder centred on the grid axis), fill
/// it with tissue conductivity sampled (nearest neighbour) from
/// `tissueConductivity` (any grid, S/m; voxels outside it get defaultS; pass
/// nullptr for homogeneous tissue), and burn in the lead.
LeadConductor buildLeadConductor(const LeadModel& lead, const LeadPlacement& placement,
                                 const Volume* tissueConductivity, double defaultS,
                                 const std::vector<ContactSetting>& active,
                                 const LeadDomainOptions& opts = {});

}  // namespace stx
