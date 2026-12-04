#include "stx/core/Topology.h"

#include <array>
#include <vector>

namespace stx {
namespace {

// Padded occupancy grid: one voxel of background on every side, so that
// "outside" is a single connected background region.
struct Grid {
  long nx, ny, nz;
  std::vector<unsigned char> v;
  unsigned char operator()(long i, long j, long k) const {
    if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return 0;
    return v[static_cast<std::size_t>(i + nx * (j + ny * k))];
  }
};

Grid padded(const Volume& m, float thr) {
  const auto s = m.size();
  Grid g{static_cast<long>(s[0]) + 2, static_cast<long>(s[1]) + 2, static_cast<long>(s[2]) + 2, {}};
  g.v.assign(static_cast<std::size_t>(g.nx * g.ny * g.nz), 0);
  for (long k = 0; k < static_cast<long>(s[2]); ++k)
    for (long j = 0; j < static_cast<long>(s[1]); ++j)
      for (long i = 0; i < static_cast<long>(s[0]); ++i)
        if (m.at({i, j, k}) >= thr)
          g.v[static_cast<std::size_t>((i + 1) + g.nx * ((j + 1) + g.ny * (k + 1)))] = 1;
  return g;
}

// Flood-fill component count over cells with value == want, using either
// 26-connectivity (foreground) or 6-connectivity (background). Using
// complementary connectivities is what makes the counts match the cubical
// complex's topology.
long components(const Grid& g, unsigned char want, bool conn26) {
  std::vector<unsigned char> seen(g.v.size(), 0);
  std::vector<std::array<long, 3>> offs;
  for (long dz = -1; dz <= 1; ++dz)
    for (long dy = -1; dy <= 1; ++dy)
      for (long dx = -1; dx <= 1; ++dx) {
        const long nz = (dx != 0) + (dy != 0) + (dz != 0);
        if (nz == 0) continue;
        if (!conn26 && nz != 1) continue;
        offs.push_back({dx, dy, dz});
      }
  long count = 0;
  std::vector<std::array<long, 3>> stack;
  for (long k = 0; k < g.nz; ++k)
    for (long j = 0; j < g.ny; ++j)
      for (long i = 0; i < g.nx; ++i) {
        const auto idx = static_cast<std::size_t>(i + g.nx * (j + g.ny * k));
        if (g.v[idx] != want || seen[idx]) continue;
        ++count;
        seen[idx] = 1;
        stack.push_back({i, j, k});
        while (!stack.empty()) {
          const auto p = stack.back();
          stack.pop_back();
          for (const auto& o : offs) {
            const long a = p[0] + o[0], b = p[1] + o[1], c = p[2] + o[2];
            if (a < 0 || b < 0 || c < 0 || a >= g.nx || b >= g.ny || c >= g.nz) continue;
            const auto q = static_cast<std::size_t>(a + g.nx * (b + g.ny * c));
            if (g.v[q] == want && !seen[q]) {
              seen[q] = 1;
              stack.push_back({a, b, c});
            }
          }
        }
      }
  return count;
}

}  // namespace

long eulerCharacteristic(const Volume& mask, float threshold) {
  const Grid g = padded(mask, threshold);
  // A lattice cell (vertex, edge, face) belongs to the complex if any voxel
  // cube touching it is foreground. Voxel (i,j,k) spans [i,i+1]^3 in lattice units.
  long V = 0, E = 0, F = 0, C = 0;
  for (long k = 0; k <= g.nz; ++k)
    for (long j = 0; j <= g.ny; ++j)
      for (long i = 0; i <= g.nx; ++i) {
        // Vertex at lattice point (i,j,k): touched by voxels (i-1..i, j-1..j, k-1..k).
        bool v = false;
        for (int c = 0; c < 8 && !v; ++c) v = g(i - (c & 1), j - ((c >> 1) & 1), k - ((c >> 2) & 1));
        V += v;
        // Edges from (i,j,k) along x, y, z: each touched by 4 voxels.
        E += g(i, j, k) || g(i, j - 1, k) || g(i, j, k - 1) || g(i, j - 1, k - 1);  // along x
        E += g(i, j, k) || g(i - 1, j, k) || g(i, j, k - 1) || g(i - 1, j, k - 1);  // along y
        E += g(i, j, k) || g(i - 1, j, k) || g(i, j - 1, k) || g(i - 1, j - 1, k);  // along z
        // Faces with corner (i,j,k): normal x, y, z, each touched by 2 voxels.
        F += g(i, j, k) || g(i - 1, j, k);  // normal x
        F += g(i, j, k) || g(i, j - 1, k);  // normal y
        F += g(i, j, k) || g(i, j, k - 1);  // normal z
        C += g(i, j, k);
      }
  return V - E + F - C;
}

long countComponents(const Volume& mask, float threshold) {
  return components(padded(mask, threshold), 1, true);
}

Betti topology(const Volume& mask, float threshold) {
  const Grid g = padded(mask, threshold);
  Betti b;
  b.euler = eulerCharacteristic(mask, threshold);
  b.b0 = components(g, 1, true);
  // Background pieces other than the one outside region are enclosed cavities.
  b.b2 = components(g, 0, false) - 1;
  // Euler-Poincare: chi = b0 - b1 + b2.
  b.b1 = b.b0 + b.b2 - b.euler;
  return b;
}

}  // namespace stx
