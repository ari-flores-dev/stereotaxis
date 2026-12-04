// stx-info: print everything we know about a volume's geometry and intensities.
//
//   stx-info data/sample/MR-head.nrrd
//   stx-info path/to/dicom_dir [--series UID]
//   stx-info --list-series path/to/dicom_dir

#include <cstring>
#include <iomanip>
#include <iostream>

#include "stx/core/Stats.h"
#include "stx/io/ImageIO.h"

namespace {

void printMatrix(const char* title, const stx::Mat4& m) {
  std::cout << title << '\n';
  for (int r = 0; r < 4; ++r) {
    std::cout << "  [";
    for (int c = 0; c < 4; ++c) std::cout << std::setw(11) << m(r, c) << (c < 3 ? " " : "");
    std::cout << " ]\n";
  }
}

void printVec(const char* label, const stx::Vec3& v) {
  std::cout << std::left << std::setw(22) << label << std::right << "(" << v.x() << ", " << v.y()
            << ", " << v.z() << ")\n";
}

int usage() {
  std::cerr << "usage: stx-info <image file | DICOM dir> [--series UID]\n"
               "       stx-info --list-series <DICOM dir>\n";
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  try {
    if (std::strcmp(argv[1], "--list-series") == 0) {
      if (argc < 3) return usage();
      for (const auto& s : stx::listDicomSeries(argv[2]))
        std::cout << s.uid << "  (" << s.fileCount << " files)\n";
      return 0;
    }
    std::string series;
    for (int i = 2; i < argc; ++i) {
      if (std::strcmp(argv[i], "--series") == 0 && i + 1 < argc) series = argv[++i];
      else return usage();
    }

    const stx::Volume v = stx::loadVolume(argv[1], series);
    std::cout << std::fixed << std::setprecision(4);
    const auto sz = v.size();
    std::cout << "File                  " << argv[1] << '\n'
              << "Size (voxels)         " << sz[0] << " x " << sz[1] << " x " << sz[2] << '\n';
    printVec("Spacing (mm)", v.spacing());
    printVec("Origin (LPS mm)", v.origin());
    std::cout << "Orientation           " << v.orientationCode()
              << "   (letter = direction each voxel axis increases toward)\n";

    const stx::Mat3 d = v.direction();
    std::cout << "Direction (columns = voxel axes in LPS)\n";
    for (int r = 0; r < 3; ++r)
      std::cout << "  [" << std::setw(9) << d(r, 0) << " " << std::setw(9) << d(r, 1) << " "
                << std::setw(9) << d(r, 2) << " ]\n";
    std::cout << "Direction det         " << d.determinant()
              << (d.determinant() < 0 ? "   (left-handed voxel grid)" : "") << '\n';

    printMatrix("Index -> LPS (mm)", v.indexToLps().matrix());
    printMatrix("Index -> RAS (mm)  [same as NIfTI sform]", v.indexToRas().matrix());

    const auto corners = v.cornersLps();
    stx::Vec3 lo = corners[0], hi = corners[0];
    for (const auto& c : corners) {
      lo = lo.cwiseMin(c);
      hi = hi.cwiseMax(c);
    }
    printVec("Bounds min (LPS)", lo);
    printVec("Bounds max (LPS)", hi);
    printVec("Extent (mm)", hi - lo);
    printVec("Centre (LPS)", v.centerLps());
    printVec("Centre (RAS)", stx::lpsToRas(v.centerLps()));

    const auto s = stx::computeStats(v);
    std::cout << std::setprecision(2) << "Intensity             min " << s.min << "  max " << s.max
              << "  mean " << s.mean << "  sd " << s.stddev << '\n'
              << "Percentiles           p1 " << s.p01 << "  p50 " << s.p50 << "  p99 " << s.p99
              << '\n'
              << "Otsu threshold        " << stx::otsuThreshold(v) << '\n'
              << "Modality (guess)      " << stx::toString(stx::guessModality(s)) << '\n';
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
