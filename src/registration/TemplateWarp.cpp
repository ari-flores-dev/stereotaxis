#include "stx/registration/TemplateWarp.h"

#include <stdexcept>

#include <itkANTSNeighborhoodCorrelationImageToImageMetricv4.h>
#include <itkAffineTransform.h>
#include <itkDisplacementFieldTransform.h>
#include <itkDisplacementFieldTransformParametersAdaptor.h>
#include <itkImageFileReader.h>
#include <itkImageFileWriter.h>
#include <itkLinearInterpolateImageFunction.h>
#include <itkNearestNeighborInterpolateImageFunction.h>
#include <itkResampleImageFilter.h>
#include <itkShrinkImageFilter.h>
#include <itkSyNImageRegistrationMethod.h>

#include "stx/registration/ImageRegistration.h"

namespace stx {
namespace fs = std::filesystem;

namespace {

using FieldT = itk::Image<itk::Vector<double, 3>, 3>;
using DispT = itk::DisplacementFieldTransform<double, 3>;
using AffineT = itk::AffineTransform<double, 3>;
using CompositeT = TemplateWarp::CompositeT;

AffineT::Pointer toItk(const Affine3& a) {
  auto t = AffineT::New();
  AffineT::MatrixType m;
  AffineT::OutputVectorType off;
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) m[r][c] = a.linear()(r, c);
    off[r] = a.translation()[r];
  }
  t->SetMatrix(m);
  t->SetOffset(off);
  return t;
}

Vec3 apply(const CompositeT* t, const Vec3& p) {
  CompositeT::InputPointType in;
  for (int a = 0; a < 3; ++a) in[a] = p[a];
  const auto out = t->TransformPoint(in);
  return {out[0], out[1], out[2]};
}

FieldT::Pointer zeroField(const ImageType* like) {
  auto f = FieldT::New();
  f->CopyInformation(like);
  f->SetRegions(like->GetLargestPossibleRegion());
  f->Allocate();
  FieldT::PixelType zero;
  zero.Fill(0.0);
  f->FillBuffer(zero);
  return f;
}

// Assemble both directions from the affine (template->patient) and a
// displacement-field transform holding forward + inverse fields.
TemplateWarp assemble(const Affine3& t2pAffine, DispT::Pointer disp) {
  auto t2p = CompositeT::New();
  t2p->AddTransform(toItk(t2pAffine));  // applied second
  if (disp) t2p->AddTransform(disp);    // applied first: x -> x + u(x)

  auto p2t = CompositeT::New();
  if (disp) {
    auto inv = DispT::New();
    inv->SetDisplacementField(disp->GetInverseDisplacementField());
    inv->SetInverseDisplacementField(disp->GetDisplacementField());
    p2t->AddTransform(inv);  // applied second
  }
  p2t->AddTransform(toItk(t2pAffine.inverse()));  // applied first
  return TemplateWarp(t2p, p2t);
}

template <class InterpT>
Volume resampleThrough(const Volume& src, const Volume& grid, const CompositeT* gridToSrc,
                       float outside) {
  using ResampleT = itk::ResampleImageFilter<ImageType, ImageType, double>;
  auto f = ResampleT::New();
  f->SetInput(src.itk());
  f->SetTransform(gridToSrc);
  f->SetInterpolator(InterpT::New());
  f->SetUseReferenceImage(true);
  f->SetReferenceImage(grid.itk());
  f->SetDefaultPixelValue(outside);
  f->Update();
  ImageType::Pointer out = f->GetOutput();
  out->DisconnectPipeline();
  return Volume(out);
}

using NearestT = itk::NearestNeighborInterpolateImageFunction<ImageType, double>;
using LinearT = itk::LinearInterpolateImageFunction<ImageType, double>;

}  // namespace

Vec3 TemplateWarp::toPatient(const Vec3& p) const { return apply(t2p_, p); }
Vec3 TemplateWarp::toTemplate(const Vec3& p) const { return apply(p2t_, p); }

Volume TemplateWarp::labelsToPatient(const Volume& labels, const Volume& patientGrid) const {
  // Pull-back: for each patient voxel, look up the label at its template point.
  return resampleThrough<NearestT>(labels, patientGrid, p2t_, 0.0f);
}

Volume TemplateWarp::imageToPatient(const Volume& image, const Volume& patientGrid) const {
  return resampleThrough<LinearT>(image, patientGrid, p2t_, 0.0f);
}

Volume TemplateWarp::imageToTemplate(const Volume& image, const Volume& templateGrid) const {
  return resampleThrough<LinearT>(image, templateGrid, t2p_, 0.0f);
}

TemplateWarp registerToTemplate(const Volume& patientT1, const Volume& templateT1,
                                const TemplateWarpOptions& opts) {
  auto log = [&](const std::string& s) {
    if (opts.log) opts.log(s);
  };

  // --- 1. Affine (rigid first). Two MRIs: centre-of-mass init is safe here.
  RegistrationOptions ro;
  ro.model = TransformModel::Affine;
  ro.initializeByMoments = true;
  log("affine: rigid + affine registration (Mattes MI)");
  const auto aff = registerImages(templateT1, patientT1, ro);
  log("affine: -MI " + std::to_string(aff.initialMetric) + " -> " + std::to_string(aff.finalMetric));
  if (opts.affineOnly) return assemble(aff.fixedToMoving, nullptr);

  // --- 2. SyN on the template grid, with the affine as the moving initial transform.
  const auto levels = static_cast<unsigned>(opts.shrinkFactors.size());
  if (levels == 0 || opts.smoothingSigmasMm.size() != levels || opts.iterations.size() != levels)
    throw std::invalid_argument("registerToTemplate: per-level option sizes must match");

  using SyNT = itk::SyNImageRegistrationMethod<ImageType, ImageType, DispT>;
  using MetricT = itk::ANTSNeighborhoodCorrelationImageToImageMetricv4<ImageType, ImageType>;

  auto metric = MetricT::New();
  MetricT::RadiusType radius;
  radius.Fill(opts.correlationRadius);
  metric->SetRadius(radius);
  metric->SetUseMovingImageGradientFilter(false);
  metric->SetUseFixedImageGradientFilter(false);

  auto disp = DispT::New();
  disp->SetDisplacementField(zeroField(templateT1.itk()));

  auto syn = SyNT::New();
  syn->SetFixedImage(templateT1.itk());
  syn->SetMovingImage(patientT1.itk());
  syn->SetMovingInitialTransform(toItk(aff.fixedToMoving));
  syn->SetInitialTransform(disp);
  syn->InPlaceOn();
  syn->SetMetric(metric);
  syn->SetLearningRate(opts.learningRate);
  syn->SetConvergenceThreshold(1e-6);
  syn->SetConvergenceWindowSize(10);
  syn->SetGaussianSmoothingVarianceForTheUpdateField(opts.updateFieldSigmaVox);
  syn->SetGaussianSmoothingVarianceForTheTotalField(opts.totalFieldSigmaVox);

  typename SyNT::ShrinkFactorsArrayType shrink(levels);
  typename SyNT::SmoothingSigmasArrayType sigmas(levels);
  typename SyNT::NumberOfIterationsArrayType iters(levels);
  typename SyNT::TransformParametersAdaptorsContainerType adaptors;
  for (unsigned l = 0; l < levels; ++l) {
    shrink[l] = opts.shrinkFactors[l];
    sigmas[l] = opts.smoothingSigmasMm[l];
    iters[l] = opts.iterations[l];

    // The displacement field lives at each level's (shrunken) resolution.
    using ShrinkT = itk::ShrinkImageFilter<ImageType, ImageType>;
    auto sh = ShrinkT::New();
    sh->SetShrinkFactors(opts.shrinkFactors[l]);
    sh->SetInput(templateT1.itk());
    sh->UpdateOutputInformation();
    const auto* g = sh->GetOutput();
    using AdaptorT = itk::DisplacementFieldTransformParametersAdaptor<DispT>;
    auto ad = AdaptorT::New();
    ad->SetRequiredSpacing(g->GetSpacing());
    ad->SetRequiredSize(g->GetLargestPossibleRegion().GetSize());
    ad->SetRequiredDirection(g->GetDirection());
    ad->SetRequiredOrigin(g->GetOrigin());
    adaptors.push_back(ad.GetPointer());
  }
  syn->SetNumberOfLevels(levels);
  syn->SetShrinkFactorsPerLevel(shrink);
  syn->SetSmoothingSigmasPerLevel(sigmas);
  syn->SetSmoothingSigmasAreSpecifiedInPhysicalUnits(true);
  syn->SetNumberOfIterationsPerLevel(iters);
  syn->SetTransformParametersAdaptorsPerLevel(adaptors);

  log("deformable: SyN with neighbourhood cross-correlation (this takes a few minutes)");
  try {
    syn->Update();
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error(std::string("SyN registration failed: ") + e.GetDescription());
  }
  log("deformable: done");
  // With InPlaceOn the output transform is `disp`, now holding both fields.
  return assemble(aff.fixedToMoving, disp);
}

// ---------------------------------------------------------------------------
// Persistence: dir/affine.tfm (template -> patient), dir/field.nii.gz and
// dir/field_inverse.nii.gz (template-grid displacements, LPS mm).
// ---------------------------------------------------------------------------
void TemplateWarp::save(const fs::path& dir) const {
  if (empty()) throw std::logic_error("TemplateWarp::save: empty warp");
  fs::create_directories(dir);
  // t2p_ = [affine, displacement] in addition order.
  const auto* a = dynamic_cast<const AffineT*>(t2p_->GetNthTransformConstPointer(0));
  if (!a) throw std::logic_error("TemplateWarp::save: unexpected transform layout");
  Affine3 m = Affine3::Identity();
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) m.linear()(r, c) = a->GetMatrix()[r][c];
    m.translation()[r] = a->GetOffset()[r];
  }
  saveTransform(m, (dir / "affine.tfm").string());
  if (t2p_->GetNumberOfTransforms() > 1) {
    const auto* d = dynamic_cast<const DispT*>(t2p_->GetNthTransformConstPointer(1));
    using W = itk::ImageFileWriter<FieldT>;
    auto w = W::New();
    w->SetUseCompression(true);
    w->SetInput(d->GetDisplacementField());
    w->SetFileName((dir / "field.nii.gz").string());
    w->Update();
    auto wi = W::New();
    wi->SetUseCompression(true);
    wi->SetInput(d->GetInverseDisplacementField());
    wi->SetFileName((dir / "field_inverse.nii.gz").string());
    wi->Update();
  }
}

TemplateWarp TemplateWarp::load(const fs::path& dir) {
  const Affine3 a = loadTransform((dir / "affine.tfm").string());
  if (!fs::exists(dir / "field.nii.gz")) return assemble(a, nullptr);
  auto read = [](const fs::path& p) {
    auto r = itk::ImageFileReader<FieldT>::New();
    r->SetFileName(p.string());
    r->Update();
    FieldT::Pointer f = r->GetOutput();
    f->DisconnectPipeline();
    return f;
  };
  auto disp = DispT::New();
  disp->SetDisplacementField(read(dir / "field.nii.gz"));
  disp->SetInverseDisplacementField(read(dir / "field_inverse.nii.gz"));
  return assemble(a, disp);
}

}  // namespace stx
