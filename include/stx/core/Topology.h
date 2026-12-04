#pragma once
// Topology of binary segmentations: Euler characteristic and Betti numbers.
//
// A segmentation (e.g. "lateral ventricle") is treated as the union of closed
// unit cubes, one per foreground voxel, a *cubical complex*. Its shape is
// summarised by three integers:
//
//   b0  connected pieces          (26-connectivity for the foreground)
//   b1  tunnels / handles         (a doughnut has 1)
//   b2  enclosed cavities         (a hollow ball has 1)
//
// and the Euler characteristic  chi = V - E + F - C = b0 - b1 + b2,
// counting the complex's vertices, edges, square faces and cubes.
//
// Why care: a healthy ventricle mask should be one piece with no tunnels or
// cavities (1, 0, 0). Holes, handles or stray islands are segmentation errors,
// and when the mask is used to keep a trajectory away from the ventricle,
// they make the safety check wrong. Topology catches them, where volume and
// Dice scores can't.

#include "stx/core/Volume.h"

namespace stx {

struct Betti {
  long b0 = 0, b1 = 0, b2 = 0;
  long euler = 0;
};

/// Voxels with value >= threshold are foreground.
long eulerCharacteristic(const Volume& mask, float threshold = 0.5f);
Betti topology(const Volume& mask, float threshold = 0.5f);

/// Number of 26-connected foreground components (b0).
long countComponents(const Volume& mask, float threshold = 0.5f);

}  // namespace stx
