#include "check.h"
#include "stx/core/Topology.h"

using namespace stx;

namespace {

Volume grid(long n) { return Volume::create({static_cast<std::size_t>(n), static_cast<std::size_t>(n), static_cast<std::size_t>(n)}, Vec3::Ones(), Vec3::Zero()); }

void box(Volume& v, long i0, long i1, long j0, long j1, long k0, long k1, float val) {
  for (long k = k0; k <= k1; ++k)
    for (long j = j0; j <= j1; ++j)
      for (long i = i0; i <= i1; ++i) v.at({i, j, k}) = val;
}

void expect(const Volume& v, long b0, long b1, long b2) {
  const Betti b = topology(v);
  CHECK(b.b0 == b0);
  CHECK(b.b1 == b1);
  CHECK(b.b2 == b2);
  CHECK(b.euler == b0 - b1 + b2);
  if (b.b0 != b0 || b.b1 != b1 || b.b2 != b2)
    std::cerr << "  got (" << b.b0 << ", " << b.b1 << ", " << b.b2 << "), chi " << b.euler << "\n";
}

}  // namespace

int main() {
  {  // Empty.
    Volume v = grid(5);
    expect(v, 0, 0, 0);
  }
  {  // One voxel: a solid cube, chi = 8 - 12 + 6 - 1 = 1.
    Volume v = grid(5);
    v.at({2, 2, 2}) = 1;
    CHECK(eulerCharacteristic(v) == 1);
    expect(v, 1, 0, 0);
  }
  {  // Solid block, touching the volume border (padding must handle this).
    Volume v = grid(6);
    box(v, 0, 5, 0, 3, 0, 2, 1);
    expect(v, 1, 0, 0);
  }
  {  // Two separate blobs, and two blobs touching only at a corner (26-connected = 1).
    Volume v = grid(8);
    v.at({1, 1, 1}) = 1;
    v.at({5, 5, 5}) = 1;
    expect(v, 2, 0, 0);
    Volume w = grid(8);
    w.at({1, 1, 1}) = 1;
    w.at({2, 2, 2}) = 1;
    expect(w, 1, 0, 0);
  }
  {  // Hollow box: one cavity.
    Volume v = grid(7);
    box(v, 1, 5, 1, 5, 1, 5, 1);
    v.at({3, 3, 3}) = 0;
    expect(v, 1, 0, 1);
  }
  {  // Square ring (a voxel "doughnut"): one tunnel.
    Volume v = grid(7);
    box(v, 1, 5, 1, 5, 3, 3, 1);
    box(v, 2, 4, 2, 4, 3, 3, 0);
    expect(v, 1, 1, 0);
  }
  {  // Two rings joined: genus 2 -> two tunnels.
    Volume v = grid(11);
    box(v, 1, 9, 1, 5, 5, 5, 1);
    box(v, 2, 4, 2, 4, 5, 5, 0);
    box(v, 6, 8, 2, 4, 5, 5, 0);
    expect(v, 1, 2, 0);
  }
  CHECK(countComponents(grid(3)) == 0);
  return check::finish();
}
