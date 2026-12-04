#pragma once
// Nonlinear (deformable) registration of a patient's T1 MRI to a template
// such as MNI152, so atlas structures defined on the template (STN, GPi, ...)
// can be carried onto the patient, and patient points into atlas space.
//
// Model: template point x -> patient point  y = A( x + u(x) )
//   A  affine (12 DOF) from registerImages()
//   u  smooth displacement field on the template grid from SyN (Avants et al.
//      2008), the diffeomorphic method used by ANTs. SyN also gives the inverse
//      field, so both directions are available without approximation.
//
// All points are LPS millimetres in their own space.

#include <filesystem>
#include <functional>
#include <string>
#include <vector>

#include <itkCompositeTransform.h>

#include "stx/core/Volume.h"

namespace stx {

struct TemplateWarpOptions {
  // Deformable stage. The finest level is 2x shrink by default: a 2 mm field
  // is plenty for deep nuclei and keeps the run to a few minutes on a laptop.
  std::vector<unsigned> shrinkFactors{8, 4, 2};
  std::vector<double> smoothingSigmasMm{4.0, 2.0, 1.0};
  std::vector<unsigned> iterations{100, 70, 40};
  double learningRate = 0.25;
  unsigned correlationRadius = 2;      // neighbourhood CC window (voxels)
  double updateFieldSigmaVox = 3.0;    // regularisation of each update
  double totalFieldSigmaVox = 0.0;
  bool affineOnly = false;             // skip SyN (fast, for debugging)
  std::function<void(const std::string&)> log;  // progress messages
};

class TemplateWarp {
 public:
  using CompositeT = itk::CompositeTransform<double, 3>;

  TemplateWarp() = default;
  TemplateWarp(CompositeT::Pointer templateToPatient, CompositeT::Pointer patientToTemplate)
      : t2p_(std::move(templateToPatient)), p2t_(std::move(patientToTemplate)) {}

  bool empty() const { return !t2p_; }
  Vec3 toPatient(const Vec3& templateLps) const;
  Vec3 toTemplate(const Vec3& patientLps) const;

  /// Resample a template-space label image onto `patientGrid` (nearest
  /// neighbour, so label values are never blended).
  Volume labelsToPatient(const Volume& labels, const Volume& patientGrid) const;
  /// Resample a template-space intensity image onto `patientGrid` (linear).
  Volume imageToPatient(const Volume& image, const Volume& patientGrid) const;
  /// Resample a patient image onto `templateGrid` (linear).
  Volume imageToTemplate(const Volume& image, const Volume& templateGrid) const;

  /// Save as affine.tfm + forward/inverse displacement fields (.nii.gz) in `dir`.
  void save(const std::filesystem::path& dir) const;
  static TemplateWarp load(const std::filesystem::path& dir);

  CompositeT::Pointer templateToPatient() const { return t2p_; }
  CompositeT::Pointer patientToTemplate() const { return p2t_; }

 private:
  CompositeT::Pointer t2p_, p2t_;
};

/// Affine + SyN registration of `patientT1` to `templateT1` (both T1-weighted).
TemplateWarp registerToTemplate(const Volume& patientT1, const Volume& templateT1,
                                const TemplateWarpOptions& opts = {});

}  // namespace stx
