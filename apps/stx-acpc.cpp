// stx-acpc: build AC-PC coordinates from picked landmarks and print the
// classical indirect targets in patient space.
//
//   stx-acpc landmarks.csv [--origin mcp|ac|pc] [--targets-out targets.csv]
//   stx-acpc landmarks.csv --point X Y Z     # AC-PC mm -> patient LPS/RAS
//
// landmarks.csv must contain points labelled AC, PC and MSP (pick them with
// stx-viewer's `p` key). Writing --targets-out gives a CSV you can load back
// into stx-viewer with --landmarks to see where the textbook targets land.

#include <iomanip>
#include <iostream>

#include "stx/core/AcPc.h"

namespace {

int usage() {
  std::cerr << "usage: stx-acpc LANDMARKS.csv [--origin mcp|ac|pc] [--targets-out FILE.csv]\n"
               "                [--point X Y Z]\n";
  return 2;
}

void printRow(const std::string& name, const stx::Vec3& acpc, const stx::Vec3& lps) {
  const stx::Vec3 ras = stx::lpsToRas(lps);
  std::cout << std::setw(8) << std::left << name << std::right << std::fixed
            << std::setprecision(1) << "  AC-PC (" << std::setw(6) << acpc.x() << std::setw(7)
            << acpc.y() << std::setw(7) << acpc.z() << ")   LPS (" << std::setw(7) << lps.x()
            << std::setw(8) << lps.y() << std::setw(8) << lps.z() << ")   RAS (" << std::setw(7)
            << ras.x() << std::setw(8) << ras.y() << std::setw(8) << ras.z() << ")\n";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  stx::AcPcOrigin origin = stx::AcPcOrigin::MCP;
  std::string targetsOut;
  bool havePoint = false;
  stx::Vec3 point;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--origin" && i + 1 < argc) {
      const std::string o = argv[++i];
      if (o == "ac") origin = stx::AcPcOrigin::AC;
      else if (o == "pc") origin = stx::AcPcOrigin::PC;
      else if (o != "mcp") return usage();
    } else if (a == "--targets-out" && i + 1 < argc) targetsOut = argv[++i];
    else if (a == "--point" && i + 3 < argc) {
      point = stx::Vec3(std::stod(argv[i + 1]), std::stod(argv[i + 2]), std::stod(argv[i + 3]));
      havePoint = true;
      i += 3;
    } else return usage();
  }

  try {
    const auto lms = stx::loadLandmarks(argv[1]);
    const auto frame = stx::AcPcFrame::fromLandmarks(lms, origin);

    std::cout << std::fixed << std::setprecision(2) << "AC-PC length     " << frame.acPcLength()
              << " mm   (typical adult 23-28 mm)\n"
              << "MSP angle        " << frame.mspAngleDeg() << " deg from the AC-PC line\n\n"
              << "AC-PC axes: +x patient right, +y anterior, +z superior; origin "
              << (origin == stx::AcPcOrigin::MCP ? "mid-commissural point"
                  : origin == stx::AcPcOrigin::AC ? "AC" : "PC")
              << "\n\nLandmarks\n";
    for (const auto& lm : lms) printRow(lm.label, frame.fromLps(lm.lps), lm.lps);

    if (havePoint) {
      std::cout << "\nRequested point\n";
      printRow("point", point, frame.toLps(point));
    }

    // Classical targets are defined relative to MCP regardless of chosen origin.
    const stx::AcPcFrame mcp = stx::AcPcFrame::fromLandmarks(lms, stx::AcPcOrigin::MCP);
    std::cout << "\nClassical indirect targets (textbook starting points; refine on the MRI)\n";
    std::vector<stx::Landmark> out;
    for (const auto& t : stx::classicalTargets(mcp.acPcLength())) {
      const stx::Vec3 lps = mcp.toLps(t.acpc);
      printRow(t.name, frame.fromLps(lps), lps);
      out.push_back({t.name, lps});
    }
    if (!targetsOut.empty()) {
      stx::saveLandmarks(targetsOut, out);
      std::cout << "\nWrote " << targetsOut << '\n';
    }
    std::cout << "\nResearch/education only. Not for clinical targeting.\n";
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
