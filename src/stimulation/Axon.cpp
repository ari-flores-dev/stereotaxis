#include "stx/stimulation/Axon.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace stx {
namespace {

constexpr double kPi = 3.14159265358979323846;

// CRRSS rate functions (1/ms), V in mV relative to rest (-80 mV).
double alphaM(double V) { return (97.0 + 0.363 * V) / (1.0 + std::exp((31.0 - V) / 5.3)); }
double betaM(double V) { return alphaM(V) / std::exp((V - 23.8) / 4.17); }
double betaH(double V) { return 15.6 / (1.0 + std::exp((24.0 - V) / 10.0)); }
double alphaH(double V) { return betaH(V) / std::exp((V - 5.5) / 5.0); }

constexpr double kGNa = 1445.0;  // mS/cm^2
constexpr double kGL = 128.0;    // mS/cm^2
constexpr double kENa = 115.0;   // mV relative to rest
constexpr double kEL = -0.01;    // mV relative to rest

// Electrical constants of one node, in units that need no conversion:
// nF, uS, mV, ms, nA  (uS * mV = nA, nF * mV/ms = nA).
struct NodeElectrics {
  double C, gNa, gL, Ga;
  explicit NodeElectrics(const AxonParams& p) {
    const double dCm = p.axonDiameterUm() * 1e-4;  // cm
    const double area = kPi * dCm * p.nodeLengthUm * 1e-4;  // cm^2
    C = p.membraneUFcm2 * area * 1e3;  // uF -> nF
    gNa = kGNa * area * 1e3;           // mS -> uS
    gL = kGL * area * 1e3;
    const double L = p.internodeMm() * 0.1;  // cm
    Ga = kPi * dCm * dCm / (4.0 * p.axoplasmOhmCm * L) * 1e6;  // S -> uS
  }
};

}  // namespace

std::vector<Vec3> axonNodes(const Vec3& centre, const Vec3& dir, const AxonParams& p) {
  std::vector<Vec3> out;
  const Vec3 d = dir.normalized();
  const double L = p.internodeMm();
  for (int n = 0; n < p.nodes; ++n) out.push_back(centre + (n - 0.5 * (p.nodes - 1)) * L * d);
  return out;
}

std::vector<double> activatingFunction(const std::vector<double>& ve, const AxonParams& p) {
  const NodeElectrics e(p);
  std::vector<double> f(ve.size(), 0.0);
  for (std::size_t n = 1; n + 1 < ve.size(); ++n)
    f[n] = e.Ga / e.C * 1e3 * (ve[n - 1] - 2 * ve[n] + ve[n + 1]);  // V -> mV
  return f;
}

AxonResponse simulateAxon(const std::vector<double>& veVolts, double amplitude,
                          const AxonParams& p, const PulseParams& pulse) {
  const std::size_t N = veVolts.size();
  if (N < 3) throw std::invalid_argument("axon needs at least 3 nodes");
  const NodeElectrics e(p);
  const double dt = pulse.dtUs * 1e-3;  // ms
  const double t0 = pulse.delayUs * 1e-3, t1 = (pulse.delayUs + pulse.widthUs) * 1e-3;
  const double tEnd = pulse.durationUs * 1e-3;

  // Stimulus term Ga * second difference of Ve (sealed ends: one neighbour).
  std::vector<double> stim(N, 0.0);
  for (std::size_t n = 0; n < N; ++n) {
    const double ve = 1e3 * amplitude * veVolts[n];  // mV
    double s = 0;
    if (n > 0) s += 1e3 * amplitude * veVolts[n - 1] - ve;
    if (n + 1 < N) s += 1e3 * amplitude * veVolts[n + 1] - ve;
    stim[n] = e.Ga * s;
  }

  std::vector<double> V(N, 0.0), m(N), h(N);
  const double m0 = alphaM(0) / (alphaM(0) + betaM(0)), h0 = alphaH(0) / (alphaH(0) + betaH(0));
  std::fill(m.begin(), m.end(), m0);
  std::fill(h.begin(), h.end(), h0);
  // C dV/dt = -(I_ion(V) - I_ion(0)): subtracting the (tiny) resting current
  // makes V = 0 exactly the resting state.
  const double restCurrent = e.gNa * m0 * m0 * h0 * (0 - kENa) + e.gL * (0 - kEL);

  std::vector<double> a(N), b(N), c(N), d(N), cp(N), dp(N);
  AxonResponse res;
  bool reachedLow = false, reachedHigh = false;
  const std::size_t lowEnd = 1, highEnd = N - 2;
  for (double t = 0; t < tEnd; t += dt) {
    const bool on = t + 0.5 * dt >= t0 && t + 0.5 * dt < t1;
    for (std::size_t n = 0; n < N; ++n) {
      // Exponential Euler for the gates at the current voltage.
      const double am = alphaM(V[n]), bm = betaM(V[n]), ah = alphaH(V[n]), bh = betaH(V[n]);
      const double mInf = am / (am + bm), hInf = ah / (ah + bh);
      m[n] = mInf + (m[n] - mInf) * std::exp(-dt * (am + bm));
      h[n] = hInf + (h[n] - hInf) * std::exp(-dt * (ah + bh));
      // Backward Euler row: (C/dt + g + Ga*k) V' - Ga V'_nbrs = C/dt V + gNa' ENa + gL EL + stim
      const double gna = e.gNa * m[n] * m[n] * h[n];
      const int k = (n > 0) + (n + 1 < N);
      a[n] = n > 0 ? -e.Ga : 0.0;
      c[n] = n + 1 < N ? -e.Ga : 0.0;
      b[n] = e.C / dt + gna + e.gL + e.Ga * k;
      d[n] = e.C / dt * V[n] + gna * kENa + e.gL * kEL + restCurrent +
             (on ? stim[n] : 0.0);
    }
    // Thomas algorithm.
    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];
    for (std::size_t n = 1; n < N; ++n) {
      const double den = b[n] - a[n] * cp[n - 1];
      cp[n] = c[n] / den;
      dp[n] = (d[n] - a[n] * dp[n - 1]) / den;
    }
    V[N - 1] = dp[N - 1];
    for (std::size_t n = N - 1; n-- > 0;) V[n] = dp[n] - cp[n] * V[n + 1];

    for (std::size_t n = 0; n < N; ++n) {
      if (V[n] > res.peakMv) res.peakMv = V[n];
      if (V[n] > 50.0 && res.initiationNode < 0) {
        res.initiationNode = static_cast<int>(n);
        res.initiationMs = t + dt - t0;
      }
    }
    if (V[lowEnd] > 50.0) reachedLow = true;
    if (V[highEnd] > 50.0) reachedHigh = true;
  }
  res.fired = reachedLow || reachedHigh;
  return res;
}

double activationThreshold(const std::vector<double>& ve, double polarity, const AxonParams& p,
                           const PulseParams& pulse, double maxAmplitude, double relTol) {
  // Firing is not monotonic in amplitude: far above threshold the virtual
  // anodes either side of the activated node can block the action potential
  // ("cathodic block"). So scan UP from a small amplitude to the first one
  // that fires, then bisect between it and the last one that didn't.
  const double sgn = polarity < 0 ? -1.0 : 1.0;
  double lo = 0, hi = maxAmplitude * 1e-3;
  while (!simulateAxon(ve, sgn * hi, p, pulse).fired) {
    lo = hi;
    hi *= 1.25;
    if (lo >= maxAmplitude) return std::numeric_limits<double>::infinity();
  }
  while (hi - lo > relTol * hi) {
    const double mid = 0.5 * (lo + hi);
    if (simulateAxon(ve, sgn * mid, p, pulse).fired) hi = mid;
    else lo = mid;
  }
  return hi;
}

}  // namespace stx
