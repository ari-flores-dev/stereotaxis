#include "check.h"
#include "stx/core/AcPc.h"

using namespace stx;

int main() {
  // A head lying exactly straight in the scanner. In RAS: AC at (0, 2, 0),
  // PC at (0, -24, 0), MSP above. AC-PC length = 26 mm, MCP = (0, -11, 0).
  const Vec3 ac = rasToLps(Vec3(0, 2, 0)), pc = rasToLps(Vec3(0, -24, 0)),
             msp = rasToLps(Vec3(0, -10, 40));
  {
    AcPcFrame f(ac, pc, msp);
    CHECK_NEAR(f.acPcLength(), 26.0, 1e-12);
    CHECK_VEC_NEAR(f.fromLps(f.mcpLps()), Vec3::Zero(), 1e-12);
    CHECK_VEC_NEAR(f.fromLps(ac), Vec3(0, 13, 0), 1e-12);
    // Patient right 12 mm of MCP is +x in AC-PC space.
    CHECK_VEC_NEAR(f.fromLps(rasToLps(Vec3(12, -11, 0))), Vec3(12, 0, 0), 1e-12);
    CHECK_VEC_NEAR(f.fromLps(rasToLps(Vec3(0, -11, 5))), Vec3(0, 0, 5), 1e-12);
    CHECK_VEC_NEAR(f.toLps(f.fromLps(Vec3(3, 4, 5))), Vec3(3, 4, 5), 1e-12);
    CHECK_NEAR(f.lpsToAcPc().linear().determinant(), 1.0, 1e-12);  // a pure rotation (LPS->RAS is a 180 deg turn)
  }
  {
    // Origin choices.
    AcPcFrame fa(ac, pc, msp, AcPcOrigin::AC);
    CHECK_VEC_NEAR(fa.fromLps(ac), Vec3::Zero(), 1e-12);
    AcPcFrame fp(ac, pc, msp, AcPcOrigin::PC);
    CHECK_VEC_NEAR(fp.fromLps(ac), Vec3(0, 26, 0), 1e-12);
  }
  {
    // Tilted, rotated head: AC-PC coordinates of a target must not change
    // when the whole head (and its landmarks) is rigidly moved.
    Affine3 move = Affine3::Identity();
    move.linear() = (Eigen::AngleAxisd(0.3, Vec3::UnitX()) * Eigen::AngleAxisd(-0.2, Vec3::UnitZ()))
                        .toRotationMatrix();
    move.translation() = Vec3(5, -20, 33);
    const Vec3 target = rasToLps(Vec3(-12, -13, -4));
    AcPcFrame straight(ac, pc, msp);
    AcPcFrame moved(move * ac, move * pc, move * msp);
    CHECK_VEC_NEAR(moved.fromLps(move * target), straight.fromLps(target), 1e-9);
    CHECK_VEC_NEAR(straight.fromLps(target), Vec3(-12, -2, -4), 1e-12);
  }
  {
    // MSP need not be exactly perpendicular; only its in-plane part matters.
    AcPcFrame f(ac, pc, rasToLps(Vec3(0, 30, 25)));
    CHECK_VEC_NEAR(f.fromLps(rasToLps(Vec3(0, -11, 7))), Vec3(0, 0, 7), 1e-12);
  }
  // Errors that catch real mistakes.
  CHECK_THROWS(AcPcFrame(ac, ac + Vec3(0, 5, 0), msp));        // too short
  CHECK_THROWS(AcPcFrame(ac, pc, rasToLps(Vec3(0, 10, 0))));  // MSP on the AC-PC line
  {
    std::vector<Landmark> lms{{"ac", ac}, {"PC", pc}, {"Msp", msp}};
    CHECK_NEAR(AcPcFrame::fromLandmarks(lms).acPcLength(), 26.0, 1e-12);
    CHECK_THROWS(AcPcFrame::fromLandmarks({{"AC", ac}, {"PC", pc}}));
  }
  {
    const auto t = classicalTargets(26.0);
    CHECK(t.size() == 6);
    CHECK(t[0].name == "STN_R" && t[0].acpc.x() > 0);
    CHECK_NEAR(t[2].acpc.y(), -6.5, 1e-12);  // Vim: PC is at y=-13, +25% of 26 = -6.5
  }
  return check::finish();
}
