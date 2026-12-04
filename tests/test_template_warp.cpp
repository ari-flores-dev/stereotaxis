// Deformable registration on a synthetic "brain": the patient is the template
// pushed through a known affine plus a smooth bump-shaped deformation.
// The recovered warp must map template points to the right patient points,
// beat affine-only registration, and be invertible.

#include <cmath>
#include <filesystem>

#include "check.h"
#include "stx/registration/ImageRegistration.h"
#include "stx/registration/TemplateWarp.h"

using namespace stx;

namespace {

float phantom(const Vec3& p) {
  auto inside = [&](const Vec3& c, const Vec3& r) {
    return ((p - c).array() / r.array()).matrix().squaredNorm() <= 1.0;
  };
  float v = 0.0f;
  if (inside(Vec3(0, 0, 0), Vec3(34, 42, 34))) v = 60.0f;
  if (inside(Vec3(0, 0, 0), Vec3(30, 38, 30))) v = 100.0f;
  if (inside(Vec3(-12, 4, 2), Vec3(7, 14, 7))) v = 30.0f;   // "ventricle"
  if (inside(Vec3(12, 4, 2), Vec3(7, 14, 7))) v = 30.0f;
  if (inside(Vec3(-10, -12, -8), Vec3(5, 5, 4))) v = 160.0f;  // "nucleus"
  if (inside(Vec3(10, -12, -8), Vec3(5, 5, 4))) v = 160.0f;
  if (inside(Vec3(0, 22, 10), Vec3(4, 4, 4))) v = 200.0f;
  return v;
}

// Smooth local deformation: up to ~4 mm displacement near (8, -10, -6).
Vec3 bump(const Vec3& p) {
  const Vec3 c(8, -10, -6);
  const double w = std::exp(-(p - c).squaredNorm() / (2 * 12.0 * 12.0));
  return p + w * Vec3(3.0, 2.0, -1.5);
}

}  // namespace

int main() {
  Volume templ = Volume::create({44, 52, 44}, Vec3(2, 2, 2), Vec3(-43, -51, -43));
  for (long k = 0; k < 44; ++k)
    for (long j = 0; j < 52; ++j)
      for (long i = 0; i < 44; ++i) templ.at({i, j, k}) = phantom(templ.indexToLps(Vec3(i, j, k)));

  Affine3 a = Affine3::Identity();
  a.linear() = Eigen::AngleAxisd(0.08, Vec3::UnitZ()).toRotationMatrix() *
               Vec3(1.05, 0.97, 1.02).asDiagonal();
  a.translation() = Vec3(4, -3, 2);
  // Ground-truth template -> patient map.
  auto truth = [&](const Vec3& x) { return a * bump(x); };

  // Patient image: for each patient voxel y, value = template(truth^-1(y)).
  // Invert the bump numerically (fixed-point iteration; it is a small, smooth bump).
  Volume patient = Volume::create({46, 54, 46}, Vec3(2, 2, 2), Vec3(-45, -53, -45));
  const Affine3 ainv = a.inverse();
  for (long k = 0; k < 46; ++k)
    for (long j = 0; j < 54; ++j)
      for (long i = 0; i < 46; ++i) {
        const Vec3 z = ainv * patient.indexToLps(Vec3(i, j, k));
        Vec3 x = z;
        for (int it = 0; it < 30; ++it) x = z - (bump(x) - x);
        patient.at({i, j, k}) = phantom(x);
      }

  TemplateWarpOptions o;
  o.shrinkFactors = {2, 1};
  o.smoothingSigmasMm = {2.0, 0.0};
  o.iterations = {60, 40};
  o.correlationRadius = 2;
  o.updateFieldSigmaVox = 2.0;

  TemplateWarpOptions affineOnly = o;
  affineOnly.affineOnly = true;

  const TemplateWarp w = registerToTemplate(patient, templ, o);
  const TemplateWarp wa = registerToTemplate(patient, templ, affineOnly);

  // Errors near the deformation (where affine alone cannot fit).
  double errSyn = 0, errAff = 0, roundTrip = 0;
  int n = 0;
  for (double dx : {-4.0, 0.0, 4.0})
    for (double dy : {-4.0, 0.0, 4.0})
      for (double dz : {-4.0, 0.0, 4.0}) {
        const Vec3 p = Vec3(8, -10, -6) + Vec3(dx, dy, dz);
        errSyn += (w.toPatient(p) - truth(p)).norm();
        errAff += (wa.toPatient(p) - truth(p)).norm();
        roundTrip += (w.toTemplate(w.toPatient(p)) - p).norm();
        ++n;
      }
  errSyn /= n;
  errAff /= n;
  roundTrip /= n;
  std::cout << "mean error near bump: affine " << errAff << " mm, SyN " << errSyn
            << " mm; round trip " << roundTrip << " mm\n";
  CHECK(errSyn < errAff);
  CHECK(errSyn < 1.5);  // voxels are 2 mm
  CHECK(roundTrip < 0.5);

  // Save / load gives the same mapping.
  const auto dir = check::tmpDir() / "warp_rt";
  std::filesystem::remove_all(dir);
  w.save(dir);
  const TemplateWarp l = TemplateWarp::load(dir);
  CHECK_VEC_NEAR(l.toPatient(Vec3(3, -7, 1)), w.toPatient(Vec3(3, -7, 1)), 1e-4);
  CHECK_VEC_NEAR(l.toTemplate(Vec3(3, -7, 1)), w.toTemplate(Vec3(3, -7, 1)), 1e-4);

  // Label warping keeps labels integral.
  Volume labels = Volume::create({44, 52, 44}, Vec3(2, 2, 2), Vec3(-43, -51, -43));
  for (std::size_t i = 0; i < labels.voxelCount(); ++i)
    labels.data()[i] = templ.data()[i] >= 160.0f ? 4.0f : 0.0f;
  const Volume lp = w.labelsToPatient(labels, patient);
  bool integral = true, any = false;
  for (std::size_t i = 0; i < lp.voxelCount(); ++i) {
    const float v = lp.data()[i];
    integral = integral && (v == 0.0f || v == 4.0f);
    any = any || v == 4.0f;
  }
  CHECK(integral);
  CHECK(any);
  return check::finish();
}
