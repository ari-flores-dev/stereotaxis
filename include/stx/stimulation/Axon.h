#pragma once
// Does a given stimulus fire a given axon? A myelinated-axon cable model.
//
// McNeal (1976) model: the myelin is a perfect insulator, so only the nodes
// of Ranvier matter. Node n has membrane potential V_n (mV, relative to rest)
// and sits in the extracellular potential Ve_n set by the electrode. Current
// flows along the axon between neighbouring nodes through the axoplasm
// (conductance Ga), so
//
//   C dV_n/dt = Ga (V_{n-1} - 2 V_n + V_{n+1})
//             + Ga (Ve_{n-1} - 2 Ve_n + Ve_{n+1})   <- the stimulus
//             - I_ion(V_n, m_n, h_n)
//
// The second difference of Ve, scaled by Ga/C, is Rattay's ACTIVATING
// FUNCTION: where it is positive the stimulus depolarises the membrane.
// Cathodic (negative) contacts make it positive under the electrode, which is
// why they activate axons at lower amplitudes than anodic ones.
//
// The nodal membrane uses Hodgkin-Huxley style gating with the CRRSS
// kinetics fitted to rabbit (mammalian) nodes at 37 C (Chiu et al. 1979,
// Sweeney et al. 1987), as used by Rattay:
//
//   I_ion = gNa m^2 h (V - ENa) + gL (V - EL)
//
// Integration is semi-implicit: gating variables by exponential Euler,
// voltages by backward Euler (a tridiagonal solve per step, as in NEURON).

#include <vector>

#include "stx/core/Types.h"

namespace stx {

struct AxonParams {
  double fiberDiameterUm = 5.7;   // outer (myelinated) diameter
  double axonToFiberRatio = 0.7;  // axon (inner) diameter / fibre diameter
  double internodeToFiber = 100;  // node spacing L = 100 * D
  double nodeLengthUm = 1.0;
  double axoplasmOhmCm = 110;     // rho_i
  double membraneUFcm2 = 2.5;     // nodal capacitance
  // Long enough (41 nodes = 23 mm at 5.7 um) that the sealed ends sit in a
  // nearly uniform potential: an end node feels the FIRST difference of Ve,
  // so short axons get spuriously excited at their ends.
  int nodes = 41;

  double axonDiameterUm() const { return axonToFiberRatio * fiberDiameterUm; }
  double internodeMm() const { return internodeToFiber * fiberDiameterUm * 1e-3; }
};

struct PulseParams {
  double widthUs = 60;      // monophasic rectangular pulse
  double delayUs = 50;      // rest before the pulse
  double durationUs = 1500; // total simulated time
  double dtUs = 0.5;
};

struct AxonResponse {
  bool fired = false;          // an action potential reached the axon's ends
  double peakMv = 0;           // highest membrane potential at any node
  int initiationNode = -1;     // first node past +50 mV
  double initiationMs = 0;
};

/// Node positions (LPS) of an axon centred at `centre` running along `dir`.
std::vector<Vec3> axonNodes(const Vec3& centre, const Vec3& dir, const AxonParams& p);

/// Simulate one pulse. `veVolts` is the extracellular potential at each node
/// for a unit stimulus; the actual potential is amplitude * veVolts.
AxonResponse simulateAxon(const std::vector<double>& veVolts, double amplitude,
                          const AxonParams& p = {}, const PulseParams& pulse = {});

/// Lowest |amplitude| (same sign as `polarity`) that fires the axon, found
/// by scanning upward (x1.25 steps from maxAmplitude/1000) and then bisecting
/// to `relTol`. Returns +infinity if nothing up to maxAmplitude fires.
double activationThreshold(const std::vector<double>& veVolts, double polarity,
                           const AxonParams& p = {}, const PulseParams& pulse = {},
                           double maxAmplitude = 20.0, double relTol = 0.01);

/// Activating function (mV/ms per unit amplitude) at each node:
/// (Ga / C) * second difference of Ve. Zero at the two end nodes.
std::vector<double> activatingFunction(const std::vector<double>& veVolts, const AxonParams& p = {});

}  // namespace stx
