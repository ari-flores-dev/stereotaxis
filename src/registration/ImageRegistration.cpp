#include "stx/registration/ImageRegistration.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <itkAffineTransform.h>
#include <itkCenteredTransformInitializer.h>
#include <itkCommand.h>
#include <itkImageRegistrationMethodv4.h>
#include <itkLinearInterpolateImageFunction.h>
#include <itkNearestNeighborInterpolateImageFunction.h>
#include <itkMattesMutualInformationImageToImageMetricv4.h>
#include <itkRegistrationParameterScalesFromPhysicalShift.h>
#include <itkRegularStepGradientDescentOptimizerv4.h>
#include <itkResampleImageFilter.h>
#include <itkTransformFactory.h>
#include <itkTransformFileReader.h>
#include <itkTransformFileWriter.h>
#include <itkVersorRigid3DTransform.h>

namespace stx {
namespace {

using RigidT = itk::VersorRigid3DTransform<double>;
using AffineT = itk::AffineTransform<double, 3>;
using MetricT = itk::MattesMutualInformationImageToImageMetricv4<ImageType, ImageType>;
using OptimizerT = itk::RegularStepGradientDescentOptimizerv4<double>;

template <class T>
Affine3 toEigen(const T* t) {
  Affine3 a = Affine3::Identity();
  const auto m = t->GetMatrix();
  const auto o = t->GetOffset();
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) a.linear()(r, c) = m[r][c];
    a.translation()[r] = o[r];
  }
  return a;
}

AffineT::Pointer toItkAffine(const Affine3& a) {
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

// Forwards optimizer iterations to the user's callback.
class IterationObserver : public itk::Command {
 public:
  using Self = IterationObserver;
  using Pointer = itk::SmartPointer<Self>;
  itkNewMacro(Self)
  std::function<void(int, int, double)> callback;
  int level = 0;
  void Execute(itk::Object* caller, const itk::EventObject& e) override {
    Execute(static_cast<const itk::Object*>(caller), e);
  }
  void Execute(const itk::Object* caller, const itk::EventObject& e) override {
    if (!itk::IterationEvent().CheckEvent(&e) || !callback) return;
    const auto* opt = dynamic_cast<const OptimizerT*>(caller);
    if (opt) callback(level, static_cast<int>(opt->GetCurrentIteration()), opt->GetValue());
  }
};

// Bumps the level counter for the progress callback.
template <class RegT>
class LevelObserver : public itk::Command {
 public:
  using Self = LevelObserver;
  using Pointer = itk::SmartPointer<Self>;
  itkNewMacro(Self)
  IterationObserver* iter = nullptr;
  void Execute(itk::Object* caller, const itk::EventObject& e) override {
    Execute(static_cast<const itk::Object*>(caller), e);
  }
  void Execute(const itk::Object* caller, const itk::EventObject&) override {
    const auto* reg = dynamic_cast<const RegT*>(caller);
    if (reg && iter) iter->level = static_cast<int>(reg->GetCurrentLevel());
  }
};

template <class TransformT>
RegistrationResult runStage(const Volume& fixed, const Volume& moving,
                            typename TransformT::Pointer initial, const RegistrationOptions& opts,
                            double learningRate, double minStep) {
  // With physical-shift scales, the optimizer's step length is measured in
  // (roughly) mm of voxel displacement.
  using RegT = itk::ImageRegistrationMethodv4<ImageType, ImageType, TransformT>;

  auto metric = MetricT::New();
  metric->SetNumberOfHistogramBins(static_cast<unsigned>(opts.histogramBins));
  metric->SetUseMovingImageGradientFilter(false);
  metric->SetUseFixedImageGradientFilter(false);

  // Scales make "1 unit" of each parameter move voxels by a similar physical
  // distance, so rotations (radians) and translations (mm) are comparable.
  auto scales = itk::RegistrationParameterScalesFromPhysicalShift<MetricT>::New();
  scales->SetMetric(metric);

  auto optimizer = OptimizerT::New();
  optimizer->SetLearningRate(learningRate);
  optimizer->SetMinimumStepLength(minStep);
  optimizer->SetRelaxationFactor(0.5);
  optimizer->SetNumberOfIterations(static_cast<unsigned>(opts.iterations));
  optimizer->SetGradientMagnitudeTolerance(1e-6);
  optimizer->SetScalesEstimator(scales);
  optimizer->SetDoEstimateLearningRateOnce(false);
  optimizer->SetReturnBestParametersAndValue(true);

  auto reg = RegT::New();
  reg->SetFixedImage(fixed.itk());
  reg->SetMovingImage(moving.itk());
  reg->SetMetric(metric);
  reg->SetOptimizer(optimizer);
  reg->SetInitialTransform(initial);
  reg->InPlaceOn();

  const auto levels = static_cast<unsigned>(opts.shrinkFactors.size());
  if (levels == 0 || opts.smoothingSigmasMm.size() != levels)
    throw std::invalid_argument("registerImages: shrinkFactors and smoothingSigmasMm must match");
  typename RegT::ShrinkFactorsArrayType shrink(levels);
  typename RegT::SmoothingSigmasArrayType sigmas(levels);
  for (unsigned l = 0; l < levels; ++l) {
    shrink[l] = opts.shrinkFactors[l];
    sigmas[l] = opts.smoothingSigmasMm[l];
  }
  reg->SetNumberOfLevels(levels);
  reg->SetShrinkFactorsPerLevel(shrink);
  reg->SetSmoothingSigmasPerLevel(sigmas);
  reg->SetSmoothingSigmasAreSpecifiedInPhysicalUnits(true);

  reg->SetMetricSamplingStrategy(RegT::MetricSamplingStrategyEnum::RANDOM);
  reg->SetMetricSamplingPercentage(opts.samplingFraction);
  reg->MetricSamplingReinitializeSeed(static_cast<int>(opts.randomSeed));

  auto iterObs = IterationObserver::New();
  iterObs->callback = opts.onIteration;
  optimizer->AddObserver(itk::IterationEvent(), iterObs);
  auto levelObs = LevelObserver<RegT>::New();
  levelObs->iter = iterObs;
  reg->AddObserver(itk::MultiResolutionIterationEvent(), levelObs);

  RegistrationResult res;
  res.initialMetric = mutualInformation(fixed, moving, toEigen(initial.GetPointer()), opts.histogramBins);
  try {
    reg->Update();
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error(std::string("Registration failed: ") + e.GetDescription());
  }
  const auto* out = reg->GetModifiableTransform();
  res.fixedToMoving = toEigen(out);
  res.iterationsUsed = static_cast<int>(optimizer->GetCurrentIteration());
  res.stopReason = optimizer->GetStopConditionDescription();
  res.finalMetric = mutualInformation(fixed, moving, res.fixedToMoving, opts.histogramBins);
  return res;
}

}  // namespace

RegistrationResult registerImages(const Volume& fixed, const Volume& moving,
                                  const RegistrationOptions& opts) {
  if (fixed.empty() || moving.empty()) throw std::invalid_argument("registerImages: empty volume");

  // Stage 0: put the moving image's centre (of mass) on the fixed image's.
  auto rigid = RigidT::New();
  auto init = itk::CenteredTransformInitializer<RigidT, ImageType, ImageType>::New();
  init->SetTransform(rigid);
  init->SetFixedImage(fixed.itk());
  init->SetMovingImage(moving.itk());
  if (opts.initializeByMoments) init->MomentsOn();
  else init->GeometryOn();
  init->InitializeTransform();

  // Stage 1: rigid.
  RegistrationResult res = runStage<RigidT>(fixed, moving, rigid, opts, opts.maxStepMm, opts.minStepMm);
  if (opts.model == TransformModel::Rigid) return res;

  // Stage 2: affine, starting from the rigid answer.
  auto affine = AffineT::New();
  affine->SetCenter(rigid->GetCenter());
  affine->SetMatrix(rigid->GetMatrix());
  affine->SetTranslation(rigid->GetTranslation());
  RegistrationResult aff = runStage<AffineT>(fixed, moving, affine, opts, opts.maxStepMm / 2, opts.minStepMm);
  aff.initialMetric = res.initialMetric;
  return aff;
}

Volume resampleInto(const Volume& moving, const Volume& reference, const Affine3& fixedToMoving,
                    float outside, bool nearestNeighbour) {
  using ResampleT = itk::ResampleImageFilter<ImageType, ImageType, double>;
  auto f = ResampleT::New();
  f->SetInput(moving.itk());
  f->SetTransform(toItkAffine(fixedToMoving));
  if (nearestNeighbour)
    f->SetInterpolator(itk::NearestNeighborInterpolateImageFunction<ImageType, double>::New());
  else
    f->SetInterpolator(itk::LinearInterpolateImageFunction<ImageType, double>::New());
  f->SetUseReferenceImage(true);
  f->SetReferenceImage(reference.itk());
  f->SetDefaultPixelValue(outside);
  f->Update();
  ImageType::Pointer out = f->GetOutput();
  out->DisconnectPipeline();
  return Volume(out);
}

double mutualInformation(const Volume& fixed, const Volume& moving, const Affine3& fixedToMoving,
                         int bins) {
  auto metric = MetricT::New();
  metric->SetNumberOfHistogramBins(static_cast<unsigned>(bins));
  metric->SetFixedImage(fixed.itk());
  metric->SetMovingImage(moving.itk());
  metric->SetMovingTransform(toItkAffine(fixedToMoving));
  metric->SetUseMovingImageGradientFilter(false);
  metric->SetUseFixedImageGradientFilter(false);
  metric->Initialize();
  return metric->GetValue();
}

void saveTransform(const Affine3& fixedToMoving, const std::string& path) {
  auto w = itk::TransformFileWriterTemplate<double>::New();
  w->SetFileName(path);
  w->SetInput(toItkAffine(fixedToMoving));
  try {
    w->Update();
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error("Failed to write transform " + path + ": " + e.GetDescription());
  }
}

Affine3 loadTransform(const std::string& path) {
  itk::TransformFactoryBase::RegisterDefaultTransforms();
  auto r = itk::TransformFileReaderTemplate<double>::New();
  r->SetFileName(path);
  try {
    r->Update();
  } catch (const itk::ExceptionObject& e) {
    throw std::runtime_error("Failed to read transform " + path + ": " + e.GetDescription());
  }
  const auto* list = r->GetTransformList();
  if (list->size() != 1) throw std::runtime_error(path + ": expected exactly one transform");
  using MO = itk::MatrixOffsetTransformBase<double, 3, 3>;
  const auto* t = dynamic_cast<const MO*>(list->front().GetPointer());
  if (!t) throw std::runtime_error(path + ": only linear (matrix + offset) transforms are supported");
  return toEigen(t);
}

RigidParams decompose(const Affine3& rigid) {
  // R = Rz(c) * Ry(b) * Rx(a)
  const Mat3 r = rigid.linear();
  const double b = std::asin(std::clamp(-r(2, 0), -1.0, 1.0));
  const double a = std::atan2(r(2, 1), r(2, 2));
  const double c = std::atan2(r(1, 0), r(0, 0));
  constexpr double deg = 180.0 / 3.14159265358979323846;
  return {Vec3(a, b, c) * deg, rigid.translation()};
}

}  // namespace stx
