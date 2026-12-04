#include "stx/stimulation/FieldSolver.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "stx/registration/ImageRegistration.h"

namespace stx {
namespace {

// Grid bookkeeping shared by the solver and the current calculation.
struct Grid {
  long n[3];
  long stride[3];
  double h[3];      // spacing (mm)
  double coef[3];   // A / h for a face normal to each axis, in metres (mm * 1e-3)
  std::size_t count;

  explicit Grid(const Volume& v) {
    const Size3 s = v.size();
    const Vec3 sp = v.spacing();
    for (int a = 0; a < 3; ++a) {
      n[a] = static_cast<long>(s[a]);
      h[a] = sp[a];
    }
    stride[0] = 1;
    stride[1] = n[0];
    stride[2] = n[0] * n[1];
    coef[0] = h[1] * h[2] / h[0] * 1e-3;
    coef[1] = h[0] * h[2] / h[1] * 1e-3;
    coef[2] = h[0] * h[1] / h[2] * 1e-3;
    count = static_cast<std::size_t>(n[0] * n[1] * n[2]);
  }
  void coords(std::size_t idx, long c[3]) const {
    const long i = static_cast<long>(idx);
    c[0] = i % n[0];
    c[1] = (i / n[0]) % n[1];
    c[2] = i / stride[2];
  }
};

double harmonic(double a, double b) { return (a > 0 && b > 0) ? 2 * a * b / (a + b) : 0.0; }

// Conductance (S) from voxel idx through the outer box faces it touches.
double boundaryConductance(const Grid& g, const Volume& vol, std::size_t idx, double sigma,
                           const SolverOptions& o) {
  if (o.boundary == OuterBoundary::Insulated || sigma <= 0) return 0.0;
  long c[3];
  g.coords(idx, c);
  double total = 0;
  for (int a = 0; a < 3; ++a)
    for (int side : {-1, +1}) {
      if (!((side < 0 && c[a] == 0) || (side > 0 && c[a] == g.n[a] - 1))) continue;
      const double area = g.coef[a] * g.h[a];  // A in mm * 1e-3 * mm ... A/h*h
      double dist = 0.5 * g.h[a];              // centre to face (mm)
      if (o.boundary == OuterBoundary::FarField) {
        // V ~ 1/r outside the box, so the outward normal derivative at the
        // face is dV/dn = -V cos(theta) / r, theta = angle between the face
        // normal and the radius. Matching that to the half-voxel gradient
        // gives a conductance to "infinity" of sigma A / (r / cos(theta) + h/2).
        Vec3 fi(static_cast<double>(c[0]), static_cast<double>(c[1]), static_cast<double>(c[2]));
        fi[a] += 0.5 * side;
        const Vec3 rv = vol.indexToLps(fi) - o.farFieldCentreLps;
        const Vec3 normal = side * vol.direction().col(a);
        const double cosT = rv.dot(normal) / rv.norm();
        if (cosT <= 1e-6) continue;  // face does not look away from the source
        dist += rv.norm() / cosT;
      }
      // sigma [S/m] * A [mm^2] / dist [mm] = sigma * A/dist * 1e-3 S; `area`
      // already carries the 1e-3.
      total += sigma * area / dist;
    }
  return total;
}

void checkSameGrid(const Volume& a, const Volume& b) {
  if (a.size() != b.size()) throw std::invalid_argument("conductivity and electrode grids differ");
}

}  // namespace

FieldSolution solvePotential(const VolumeConductor& vc, const SolverOptions& o) {
  checkSameGrid(vc.conductivity, vc.electrodes);
  const Grid g(vc.conductivity);
  const std::size_t N = g.count;
  const float* sig = vc.conductivity.data();
  const float* lab = vc.electrodes.data();

  auto fixedValue = [&](std::size_t i) -> double {
    const long l = std::lround(lab[i]);
    if (l < 1 || static_cast<std::size_t>(l) > vc.electrodeVolts.size())
      throw std::invalid_argument("electrode label without a voltage");
    return vc.electrodeVolts[static_cast<std::size_t>(l - 1)];
  };
  std::vector<unsigned char> isFree(N);
  for (std::size_t i = 0; i < N; ++i) isFree[i] = sig[i] > 0 && lab[i] < 0.5f;

  // Face conductances to the +1 neighbour on each axis, the diagonal and b.
  std::vector<double> gf[3], diag(N, 0.0), b(N, 0.0);
  for (auto& v : gf) v.assign(N, 0.0);
#pragma omp parallel for schedule(static)
  for (long ii = 0; ii < static_cast<long>(N); ++ii) {
    const auto i = static_cast<std::size_t>(ii);
    long c[3];
    g.coords(i, c);
    for (int a = 0; a < 3; ++a)
      if (c[a] + 1 < g.n[a]) gf[a][i] = harmonic(sig[i], sig[i + g.stride[a]]) * g.coef[a];
  }
#pragma omp parallel for schedule(static)
  for (long ii = 0; ii < static_cast<long>(N); ++ii) {
    const auto i = static_cast<std::size_t>(ii);
    if (!isFree[i]) continue;
    long c[3];
    g.coords(i, c);
    double d = boundaryConductance(g, vc.conductivity, i, sig[i], o), rhs = 0;
    for (int a = 0; a < 3; ++a) {
      const auto s = static_cast<std::size_t>(g.stride[a]);
      if (c[a] + 1 < g.n[a] && gf[a][i] > 0) {
        d += gf[a][i];
        if (!isFree[i + s]) rhs += gf[a][i] * fixedValue(i + s);
      }
      if (c[a] > 0 && gf[a][i - s] > 0) {
        d += gf[a][i - s];
        if (!isFree[i - s]) rhs += gf[a][i - s] * fixedValue(i - s);
      }
    }
    diag[i] = d;
    b[i] = rhs;
  }

  // y = A x on free voxels (x is kept 0 on all other voxels).
  auto apply = [&](const std::vector<double>& x, std::vector<double>& y) {
#pragma omp parallel for schedule(static)
    for (long ii = 0; ii < static_cast<long>(N); ++ii) {
      const auto i = static_cast<std::size_t>(ii);
      if (!isFree[i]) {
        y[i] = 0;
        continue;
      }
      long c[3];
      g.coords(i, c);
      double s = diag[i] * x[i];
      for (int a = 0; a < 3; ++a) {
        const auto st = static_cast<std::size_t>(g.stride[a]);
        if (c[a] + 1 < g.n[a]) s -= gf[a][i] * x[i + st];
        if (c[a] > 0) s -= gf[a][i - st] * x[i - st];
      }
      y[i] = s;
    }
  };
  auto dot = [&](const std::vector<double>& p, const std::vector<double>& q) {
    double s = 0;
#pragma omp parallel for reduction(+ : s) schedule(static)
    for (long i = 0; i < static_cast<long>(N); ++i) s += p[static_cast<std::size_t>(i)] * q[static_cast<std::size_t>(i)];
    return s;
  };

  // Jacobi-preconditioned conjugate gradient, starting from V = 0.
  std::vector<double> x(N, 0.0), r = b, z(N), p(N), q(N);
  auto precondition = [&]() {
#pragma omp parallel for schedule(static)
    for (long ii = 0; ii < static_cast<long>(N); ++ii) {
      const auto i = static_cast<std::size_t>(ii);
      z[i] = diag[i] > 0 ? r[i] / diag[i] : 0.0;
    }
  };
  const double bnorm = std::sqrt(dot(b, b));
  FieldSolution sol;
  if (bnorm == 0) {
    sol.converged = true;
  } else {
    precondition();
    p = z;
    double rz = dot(r, z);
    for (int it = 1; it <= o.maxIterations; ++it) {
      apply(p, q);
      const double alpha = rz / dot(p, q);
#pragma omp parallel for schedule(static)
      for (long ii = 0; ii < static_cast<long>(N); ++ii) {
        const auto i = static_cast<std::size_t>(ii);
        x[i] += alpha * p[i];
        r[i] -= alpha * q[i];
      }
      const double rel = std::sqrt(dot(r, r)) / bnorm;
      sol.iterations = it;
      sol.relativeResidual = rel;
      if (o.onIteration && it % 100 == 0) o.onIteration(it, rel);
      if (rel < o.tolerance) {
        sol.converged = true;
        break;
      }
      precondition();
      const double rzNew = dot(r, z);
      const double beta = rzNew / rz;
      rz = rzNew;
#pragma omp parallel for schedule(static)
      for (long ii = 0; ii < static_cast<long>(N); ++ii) {
        const auto i = static_cast<std::size_t>(ii);
        p[i] = z[i] + beta * p[i];
      }
    }
  }

  sol.potential = Volume::create(vc.conductivity.size(), vc.conductivity.spacing(),
                                 vc.conductivity.origin(), vc.conductivity.direction());
  float* out = sol.potential.data();
  for (std::size_t i = 0; i < N; ++i)
    out[i] = static_cast<float>(isFree[i] ? x[i] : (lab[i] >= 0.5f ? fixedValue(i) : 0.0));
  return sol;
}

double electrodeCurrent(const VolumeConductor& vc, const Volume& potential, int label,
                        const SolverOptions& o) {
  checkSameGrid(vc.conductivity, vc.electrodes);
  checkSameGrid(vc.conductivity, potential);
  const Grid g(vc.conductivity);
  const float* sig = vc.conductivity.data();
  const float* lab = vc.electrodes.data();
  const float* V = potential.data();
  double I = 0;
  for (std::size_t i = 0; i < g.count; ++i) {
    if (std::lround(lab[i]) != label) continue;
    long c[3];
    g.coords(i, c);
    for (int a = 0; a < 3; ++a)
      for (int side : {-1, +1}) {
        const long cn = c[a] + side;
        if (cn < 0 || cn >= g.n[a]) continue;
        const std::size_t j = side > 0 ? i + static_cast<std::size_t>(g.stride[a])
                                       : i - static_cast<std::size_t>(g.stride[a]);
        if (std::lround(lab[j]) == label) continue;
        I += harmonic(sig[i], sig[j]) * g.coef[a] * (static_cast<double>(V[i]) - V[j]);
      }
    I += boundaryConductance(g, vc.conductivity, i, sig[i], o) * V[i];
  }
  return I;
}

Volume fieldMagnitude(const Volume& potential, const Volume& valid) {
  checkSameGrid(potential, valid);
  const Grid g(potential);
  const Mat3 D = potential.direction();
  const float* V = potential.data();
  const float* ok = valid.data();
  Volume out = Volume::create(potential.size(), potential.spacing(), potential.origin(), D);
  float* E = out.data();
#pragma omp parallel for schedule(static)
  for (long ii = 0; ii < static_cast<long>(g.count); ++ii) {
    const auto i = static_cast<std::size_t>(ii);
    if (ok[i] < 0.5f) continue;
    long c[3];
    g.coords(i, c);
    Vec3 gi;  // derivative along each voxel axis, V/mm
    for (int a = 0; a < 3; ++a) {
      const auto s = static_cast<std::size_t>(g.stride[a]);
      const bool up = c[a] + 1 < g.n[a], dn = c[a] > 0;
      if (up && dn) gi[a] = (V[i + s] - V[i - s]) / (2 * g.h[a]);
      else if (up) gi[a] = (V[i + s] - V[i]) / g.h[a];
      else if (dn) gi[a] = (V[i] - V[i - s]) / g.h[a];
      else gi[a] = 0;
    }
    E[i] = static_cast<float>((D * gi).norm());
  }
  return out;
}

LeadConductor buildLeadConductor(const LeadModel& lead, const LeadPlacement& pl,
                                 const Volume* tissueS, double defaultS,
                                 const std::vector<ContactSetting>& active,
                                 const LeadDomainOptions& o) {
  const double h = o.spacingMm;
  const Vec3 w = pl.axis.normalized();
  const Vec3 helper = std::abs(w.z()) < 0.9 ? Vec3::UnitZ() : Vec3::UnitY();
  const Vec3 u = helper.cross(w).normalized();
  const Vec3 v = w.cross(u);
  Mat3 dir;
  dir.col(0) = u;
  dir.col(1) = v;
  dir.col(2) = w;
  // An even number of steps across puts a voxel centre on the lead axis.
  const auto halfSteps = static_cast<long>(std::lround(o.halfWidthMm / h));
  const auto nxy = static_cast<std::size_t>(2 * halfSteps + 1);
  const double top = lead.contactEndMm(lead.contacts - 1) + o.aboveContactsMm;
  const auto nz = static_cast<std::size_t>(std::lround((top + o.belowTipMm) / h)) + 1;
  const double hw = static_cast<double>(halfSteps) * h;
  const Vec3 origin = pl.tip - hw * u - hw * v - o.belowTipMm * w;

  LeadConductor out;
  out.lead = lead;
  out.placement = pl;
  Volume grid = Volume::create({nxy, nxy, nz}, Vec3::Constant(h), origin, dir);
  Volume sigma = tissueS ? resampleInto(*tissueS, grid, Affine3::Identity(),
                                        static_cast<float>(defaultS), /*nearest=*/true)
                         : grid;
  Volume labels = Volume::create(grid.size(), grid.spacing(), grid.origin(), dir);
  Volume tissue = Volume::create(grid.size(), grid.spacing(), grid.origin(), dir);

  std::vector<double> volts(static_cast<std::size_t>(lead.contacts), 0.0);
  std::vector<int> isActive(static_cast<std::size_t>(lead.contacts), 0);
  for (const auto& a : active) {
    if (a.contact < 0 || a.contact >= lead.contacts) throw std::invalid_argument("bad contact index");
    volts[static_cast<std::size_t>(a.contact)] = a.volts;
    isActive[static_cast<std::size_t>(a.contact)] = 1;
  }
  out.conductor.electrodeVolts = volts;

  const double R = lead.radiusMm();
  float* s = sigma.data();
  float* l = labels.data();
  float* t = tissue.data();
  for (std::size_t k = 0; k < nz; ++k)
    for (std::size_t j = 0; j < nxy; ++j)
      for (std::size_t i = 0; i < nxy; ++i) {
        const std::size_t idx = i + nxy * (j + nxy * k);
        const double x = -hw + static_cast<double>(i) * h, y = -hw + static_cast<double>(j) * h;
        const double z = -o.belowTipMm + static_cast<double>(k) * h;  // from the tip
        const double r = std::hypot(x, y);
        if (!tissueS) s[idx] = static_cast<float>(defaultS);
        if (!(s[idx] > 0)) s[idx] = static_cast<float>(defaultS);
        if (r <= R && z >= 0) {
          const int c = lead.contactAt(z);
          if (c < 0) {
            s[idx] = 0.0f;  // insulation
          } else {
            s[idx] = static_cast<float>(o.metalS);
            if (isActive[static_cast<std::size_t>(c)]) l[idx] = static_cast<float>(c + 1);
          }
          continue;
        }
        if (o.encapsulationMm > 0 && r <= R + o.encapsulationMm && z >= -o.encapsulationMm)
          s[idx] = static_cast<float>(o.encapsulationS);
        t[idx] = 1.0f;
      }
  out.conductor.conductivity = sigma;
  out.conductor.electrodes = labels;
  out.tissue = tissue;
  return out;
}

}  // namespace stx
