#include <fstream>

#include "check.h"
#include "stx/atlas/Atlas.h"

using namespace stx;

int main() {
  // 10x10x10 grid, 2 mm voxels, origin at (-9, -9, -9).
  Volume lab = Volume::create({10, 10, 10}, Vec3(2, 2, 2), Vec3(-9, -9, -9));
  // Label 3: a 2x2x2 block at i,j,k in {1,2}; label 7: one voxel at (8,8,8).
  for (long k = 1; k <= 2; ++k)
    for (long j = 1; j <= 2; ++j)
      for (long i = 1; i <= 2; ++i) lab.at({i, j, k}) = 3.0f;
  lab.at({8, 8, 8}) = 7.0f;

  const auto tsv = check::tmpDir() / "labels.tsv";
  {
    std::ofstream out(tsv);
    out << "index\tname\n3\tleft-subthalamic-nuclei\n7\tright-red-nucleus\n9\tunused\n";
  }
  const Atlas atlas(lab, Atlas::readLabelTable(tsv));

  const auto s = atlas.structures();
  CHECK(s.size() == 2);  // label 9 has no voxels
  const auto stn = atlas.find("left-subthalamic-nuclei");
  CHECK(stn.has_value());
  if (stn) {
    CHECK(stn->voxels == 8);
    CHECK_NEAR(stn->volumeMm3, 64.0, 1e-9);
    // Centroid at index (1.5,1.5,1.5) -> -9 + 2*1.5 = -6 on each axis.
    CHECK_VEC_NEAR(stn->centroidLps, Vec3(-6, -6, -6), 1e-12);
  }
  CHECK(atlas.nameAt(Vec3(-7, -7, -5)) == "left-subthalamic-nuclei");
  CHECK(atlas.nameAt(Vec3(7, 7, 7)) == "right-red-nucleus");
  CHECK(atlas.nameAt(Vec3(0, 0, 0)).empty());
  CHECK(atlas.nameAt(Vec3(100, 0, 0)).empty());
  CHECK(!atlas.find("nope").has_value());
  return check::finish();
}
