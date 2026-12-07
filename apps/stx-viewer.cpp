// stx-viewer: axial / coronal / sagittal slices plus a 3D view, with a
// crosshair you can click to place and landmarks you can save.
//
//   stx-viewer <image | DICOM dir> [--iso VALUE] [--landmarks out.csv]
//                                  [--screenshot out.png] [--size WxH]
//                                  [--overlay CT.nrrd [--transform ct2mr.tfm]]
//                                  [--overlay-range LO HI] [--zoom F]
//                                  [--labels atlas_in_patient.nii.gz [--label-table T.tsv]]
//                                  [--trajectory plan_out/trajectory.csv]
//
// --overlay fuses a second image on top (e.g. a CT registered with
// stx-register): it is resampled onto the first image's grid through
// --transform (fixed -> moving, as stx-register writes it).
// --labels shows a label image (e.g. from stx-atlas) in distinct colours and,
// with --label-table, names the structure under the crosshair.
//
// Controls (mouse over a slice view):
//   left click / drag   move the crosshair to that point (all views follow)
//   wheel, Up/Down      previous / next slice
//   right drag          zoom          middle drag   pan
// Controls (mouse over the 3D view): standard trackball rotate / zoom / pan.
// Keys anywhere:
//   1 / 2 / 3 / 0       window preset: brain / bone / soft tissue / auto
//   i                   toggle the 3D isosurface (skin or bone)
//   o                   toggle the fusion overlay (with --overlay)
//   [ / ]               overlay less / more opaque
//   p                   save the crosshair as a landmark (asks for a label in the terminal)
//   r                   reset all cameras
//   h                   print this help
//
// Display conventions: slice views are radiological (patient's left on screen
// right). Everything is drawn in LPS millimetres, the same space ITK uses.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>

#include <vtkActor.h>
#include <vtkCallbackCommand.h>
#include <vtkCamera.h>
#include <vtkCellArray.h>
#include <vtkCellPicker.h>
#include <vtkFlyingEdges3D.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkImageProperty.h>
#include <vtkImageSlice.h>
#include <vtkImageSliceMapper.h>
#include <vtkImageStack.h>
#include <vtkLookupTable.h>
#include <vtkMath.h>
#include <vtkInteractorStyleTrackballCamera.h>
#include <vtkMatrix4x4.h>
#include <vtkNew.h>
#include <vtkObjectFactory.h>
#include <vtkPNGWriter.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkPolyDataNormals.h>
#include <vtkProperty.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkSmartPointer.h>
#include <vtkTextActor.h>
#include <vtkTextProperty.h>
#include <vtkWindowToImageFilter.h>

#include "stx/atlas/Atlas.h"
#include "stx/core/Landmarks.h"
#include "stx/core/Stats.h"
#include "stx/io/ImageIO.h"
#include "stx/registration/ImageRegistration.h"

namespace {

using stx::Vec3;

// ---------------------------------------------------------------------------
// ITK/Eigen volume -> VTK
//
// The vtkImageData is kept in "scaled index" space (origin 0, identity
// direction, real spacing). Each actor then carries a UserMatrix holding the
// direction cosines and origin, so the rendered scene is in true LPS mm even
// for oblique scans. This works with every VTK 9 mapper, unlike
// vtkImageData::SetDirectionMatrix which not all filters honour.
// ---------------------------------------------------------------------------
vtkSmartPointer<vtkImageData> toVtk(const stx::Volume& v) {
  auto img = vtkSmartPointer<vtkImageData>::New();
  const auto sz = v.size();
  const Vec3 sp = v.spacing();
  img->SetDimensions(static_cast<int>(sz[0]), static_cast<int>(sz[1]), static_cast<int>(sz[2]));
  img->SetSpacing(sp[0], sp[1], sp[2]);
  img->SetOrigin(0, 0, 0);
  vtkNew<vtkFloatArray> scalars;
  scalars->SetName("intensity");
  // Shares the ITK buffer (save=1: VTK will not free it). The Volume outlives the viewer.
  scalars->SetArray(const_cast<float*>(v.data()), static_cast<vtkIdType>(v.voxelCount()), 1);
  img->GetPointData()->SetScalars(scalars);
  return img;
}

vtkSmartPointer<vtkMatrix4x4> scaledIndexToLps(const stx::Volume& v) {
  auto m = vtkSmartPointer<vtkMatrix4x4>::New();
  const stx::Mat3 d = v.direction();
  const Vec3 o = v.origin();
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) m->SetElement(r, c, d(r, c));
    m->SetElement(r, 3, o[r]);
  }
  return m;
}

// ---------------------------------------------------------------------------
// The viewer
// ---------------------------------------------------------------------------
enum View { Axial = 0, Coronal = 1, Sagittal = 2, ThreeD = 3 };
const char* kViewNames[3] = {"Axial", "Coronal", "Sagittal"};
// World axis (LPS) that is the normal of each slice view: z, y, x.
const int kViewWorldNormal[3] = {2, 1, 0};

struct WindowLevel {
  double window, level;
};

class Viewer {
 public:
  Viewer(const stx::Volume& vol, std::string landmarksPath, double isoValue,
         const stx::Volume* overlay = nullptr, bool overlayIsLabels = false,
         const stx::Atlas* atlas = nullptr,
         std::optional<std::pair<double, double>> overlayRange = std::nullopt)
      : vol_(vol),
        landmarksPath_(std::move(landmarksPath)),
        overlay_(overlay),
        overlayIsLabels_(overlayIsLabels),
        atlas_(atlas) {
    overlayRange_ = overlayRange;
    stats_ = stx::computeStats(vol_);
    modality_ = stx::guessModality(stats_);
    image_ = toVtk(vol_);
    toLps_ = scaledIndexToLps(vol_);
    isoValue_ = std::isnan(isoValue) ? defaultIso() : isoValue;

    for (int v = 0; v < 3; ++v) voxelAxis_[v] = vol_.voxelAxisForWorldAxis(kViewWorldNormal[v]);
    // Start in the middle of the volume.
    const auto sz = vol_.size();
    cursorIdx_ = Vec3((sz[0] - 1) / 2.0, (sz[1] - 1) / 2.0, (sz[2] - 1) / 2.0).array().round();

    imageProperty_->SetInterpolationTypeToLinear();
    if (overlay_) setupOverlay();
    applyPreset(0);
    build();
  }

  vtkRenderWindow* window() { return window_; }
  vtkRenderWindowInteractor* interactor() { return interactor_; }

  // --- queries used by the interaction style ---------------------------------
  int viewOf(vtkRenderer* r) const {
    for (int v = 0; v < 4; ++v)
      if (renderers_[v] == r) return v;
    return -1;
  }

  // Pick the slice under a display position in a 2D view; returns false on miss.
  bool pick(int view, int x, int y, Vec3& lps) {
    picker_->InitializePickList();
    picker_->AddPickList(pickProps_[view]);
    picker_->PickFromListOn();
    if (!picker_->Pick(x, y, 0, renderers_[view])) return false;
    const double* p = picker_->GetPickPosition();
    lps = Vec3(p[0], p[1], p[2]);
    return true;
  }

  void setCursorLps(const Vec3& lps) {
    Vec3 idx = vol_.lpsToIndex(lps);
    const auto sz = vol_.size();
    for (int a = 0; a < 3; ++a) idx[a] = std::clamp(idx[a], 0.0, sz[a] - 1.0);
    cursorIdx_ = idx;
    update();
  }

  void stepSlice(int view, int delta) {
    const int a = voxelAxis_[view];
    const double n = static_cast<double>(vol_.size()[a]);
    cursorIdx_[a] = std::clamp(std::round(cursorIdx_[a]) + delta, 0.0, n - 1.0);
    update();
  }

  void applyPreset(int preset) {
    WindowLevel wl{};
    if (modality_ == stx::Modality::CT && preset == 1) wl = {80, 40};          // brain
    else if (modality_ == stx::Modality::CT && preset == 2) wl = {2000, 500};  // bone
    else if (modality_ == stx::Modality::CT && preset == 3) wl = {400, 40};    // soft tissue
    else if (modality_ == stx::Modality::CT && preset == 0) wl = {80, 40};
    else {
      // MR has no absolute scale: use robust percentiles.
      const double lo = stats_.p01, hi = stats_.p99;
      const double span = std::max(hi - lo, 1e-6);
      if (preset == 2) wl = {span * 0.5, hi - span * 0.25};      // bright structures
      else if (preset == 3) wl = {span * 1.5, (lo + hi) / 2.0};  // wide
      else wl = {span, (lo + hi) / 2.0};
    }
    imageProperty_->SetColorWindow(wl.window);
    imageProperty_->SetColorLevel(wl.level);
    if (labels_[ThreeD]) update();  // refresh the W/L readout (and render)
  }

  void toggleOverlay() {
    if (!overlay_) return;
    for (int v = 0; v < 3; ++v)
      for (int copy = 0; copy < 2; ++copy)
        overlaySlices_[v][copy]->SetVisibility(!overlaySlices_[v][copy]->GetVisibility());
    render();
  }

  void changeOverlayOpacity(double delta) {
    if (!overlay_) return;
    overlayProperty_->SetOpacity(std::clamp(overlayProperty_->GetOpacity() + delta, 0.0, 1.0));
    render();
  }

  void toggleIso() {
    if (!isoActor_) buildIsosurface();
    isoActor_->SetVisibility(!isoActor_->GetVisibility());
    render();
  }

  /// Centre the slice views on the crosshair and magnify them by `factor`.
  void zoom2D(double factor) {
    const Vec3 cur = vol_.indexToLps(cursorIdx_);
    for (int v = 0; v < 3; ++v) {
      vtkCamera* cam = renderers_[v]->GetActiveCamera();
      double fp[3], pos[3];
      cam->GetFocalPoint(fp);
      cam->GetPosition(pos);
      for (int a = 0; a < 3; ++a) {
        const double d = cur[a] - fp[a];
        fp[a] += d;
        pos[a] += d;
      }
      cam->SetFocalPoint(fp);
      cam->SetPosition(pos);
      cam->SetParallelScale(cam->GetParallelScale() / factor);
      renderers_[v]->ResetCameraClippingRange();
    }
    render();
  }

  void resetCameras() {
    for (int v = 0; v < 3; ++v) setup2DCamera(v);
    // 3D: look from front-left-above (LPS: -y is anterior, +x left, +z superior).
    vtkCamera* cam3d = renderers_[ThreeD]->GetActiveCamera();
    const Vec3 c = vol_.centerLps();
    const Vec3 eye = c + 500.0 * Vec3(0.55, -0.75, 0.35).normalized();
    cam3d->SetFocalPoint(c.data());
    cam3d->SetPosition(eye.data());
    cam3d->SetViewUp(0, 0, 1);
    renderers_[ThreeD]->ResetCamera();
    cam3d->Zoom(1.3);
    render();
  }

  void saveLandmark() {
    const Vec3 lps = vol_.indexToLps(cursorIdx_);
    std::cout << "Label for landmark at LPS (" << lps.transpose() << "): " << std::flush;
    std::string label;
    if (!std::getline(std::cin, label) || label.empty()) label = "point";
    try {
      stx::appendLandmark(landmarksPath_, {label, lps});
      std::cout << "Saved '" << label << "' to " << landmarksPath_ << '\n';
    } catch (const std::exception& e) {
      std::cerr << "error: " << e.what() << '\n';
    }
  }

  bool saveScreenshot(const std::string& path) {
    window_->Render();
    vtkNew<vtkWindowToImageFilter> grab;
    grab->SetInput(window_);
    grab->ReadFrontBufferOff();
    grab->Update();
    vtkNew<vtkPNGWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputConnection(grab->GetOutputPort());
    writer->Write();
    return writer->GetErrorCode() == 0;
  }

 private:
  void setupOverlay() {
    overlayImage_ = toVtk(*overlay_);
    if (overlayIsLabels_) {
      setupLabelOverlay();
      return;
    }
    const auto st = stx::computeStats(*overlay_);
    const bool ct = stx::guessModality(st) == stx::Modality::CT;
    // CT: show bone (and contrast/electrodes) in warm colours over the MRI.
    // MR: show the upper half of the intensity range.
    double lo = ct ? 150.0 : stx::otsuThreshold(*overlay_);
    double hi = ct ? 1500.0 : st.p99;
    if (overlayRange_) {  // --overlay-range, e.g. an E-field in V/mm
      lo = overlayRange_->first;
      hi = overlayRange_->second;
    }
    vtkNew<vtkLookupTable> lut;
    lut->SetTableRange(lo, std::max(hi, lo + 1.0));
    lut->SetHueRange(0.0, 0.15);  // red -> yellow
    lut->SetSaturationRange(1.0, 0.6);
    lut->SetValueRange(0.8, 1.0);
    // Transparent at the low end; with an explicit range everything above LO
    // is shown (e.g. the whole E-field above the activation threshold).
    lut->SetAlphaRange(overlayRange_ ? 0.55 : 0.0, 1.0);
    lut->SetBelowRangeColor(0, 0, 0, 0);
    lut->UseBelowRangeColorOn();
    lut->Build();
    overlayProperty_->SetLookupTable(lut);
    overlayProperty_->UseLookupTableScalarRangeOn();
    overlayProperty_->SetOpacity(0.6);
    overlayProperty_->SetInterpolationTypeToLinear();
    std::cout << "Overlay: " << (overlayRange_ ? "range" : ct ? "CT" : "MR") << ", coloured from "
              << lo << " to " << hi << '\n';
  }

  // Distinct colours per label (golden-ratio hue walk), background transparent.
  void setupLabelOverlay() {
    const auto st = stx::computeStats(*overlay_);
    const int maxLabel = std::max(1, static_cast<int>(std::lround(st.max)));
    vtkNew<vtkLookupTable> lut;
    lut->SetNumberOfTableValues(maxLabel + 1);
    lut->SetTableRange(0, maxLabel);
    lut->SetTableValue(0, 0, 0, 0, 0);
    for (int l = 1; l <= maxLabel; ++l) {
      const double h = std::fmod(0.13 + l * 0.618033988749895, 1.0);
      double rgb[3];
      vtkMath::HSVToRGB(h, 0.75, 1.0, rgb, rgb + 1, rgb + 2);
      lut->SetTableValue(l, rgb[0], rgb[1], rgb[2], 1.0);
    }
    overlayProperty_->SetLookupTable(lut);
    overlayProperty_->UseLookupTableScalarRangeOn();
    overlayProperty_->SetOpacity(0.55);
    overlayProperty_->SetInterpolationTypeToNearest();
    std::cout << "Labels: " << maxLabel << " label values\n";
  }

  double defaultIso() const {
    // CT: bone surface. MR: Otsu separates head from background (skin surface).
    return modality_ == stx::Modality::CT ? 300.0 : stx::otsuThreshold(vol_);
  }

  void build() {
    window_->SetNumberOfLayers(2);
    window_->SetWindowName("stereotaxis viewer");
    // Layout: [Axial | Coronal] over [Sagittal | 3D].
    const double vp[4][4] = {{0, 0.5, 0.5, 1}, {0.5, 0.5, 1, 1}, {0, 0, 0.5, 0.5}, {0.5, 0, 1, 0.5}};
    for (int v = 0; v < 4; ++v) {
      renderers_[v] = vtkSmartPointer<vtkRenderer>::New();
      renderers_[v]->SetViewport(vp[v]);
      renderers_[v]->SetBackground(v == ThreeD ? 0.10 : 0.0, v == ThreeD ? 0.11 : 0.0,
                                   v == ThreeD ? 0.14 : 0.0);
      window_->AddRenderer(renderers_[v]);
      // Overlay layer for crosshairs, sharing the camera so they never hide behind the slice.
      overlays_[v] = vtkSmartPointer<vtkRenderer>::New();
      overlays_[v]->SetViewport(vp[v]);
      overlays_[v]->SetLayer(1);
      overlays_[v]->InteractiveOff();
      overlays_[v]->SetActiveCamera(renderers_[v]->GetActiveCamera());
      window_->AddRenderer(overlays_[v]);
    }

    // Three slice actors per view: 2D views show their own slice, the 3D view all three.
    for (int v = 0; v < 3; ++v) {
      for (int copy = 0; copy < 2; ++copy) {
        auto mapper = vtkSmartPointer<vtkImageSliceMapper>::New();
        mapper->SetInputData(image_);
        mapper->SetOrientation(voxelAxis_[v]);
        mapper->BorderOn();
        auto slice = vtkSmartPointer<vtkImageSlice>::New();
        slice->SetMapper(mapper);
        slice->SetProperty(imageProperty_);
        slice->SetUserMatrix(toLps_);
        slice->PickableOn();
        slices_[v][copy] = slice;
        sliceMappers_[v][copy] = mapper;
        vtkSmartPointer<vtkProp3D> prop = slice;
        if (overlay_) {
          // A stack draws its layers in order without depth-fighting.
          auto stack = vtkSmartPointer<vtkImageStack>::New();
          stack->AddImage(slice);
          auto omapper = vtkSmartPointer<vtkImageSliceMapper>::New();
          omapper->SetInputData(overlayImage_);
          omapper->SetOrientation(voxelAxis_[v]);
          auto oslice = vtkSmartPointer<vtkImageSlice>::New();
          oslice->SetMapper(omapper);
          oslice->SetProperty(overlayProperty_);
          oslice->SetUserMatrix(toLps_);
          stack->AddImage(oslice);
          stack->SetActiveLayer(0);
          overlaySlices_[v][copy] = oslice;
          overlayMappers_[v][copy] = omapper;
          prop = stack;
        }
        if (copy == 0) pickProps_[v] = prop;
        renderers_[copy == 0 ? v : ThreeD]->AddViewProp(prop);
      }
    }

    // Crosshair lines (one polydata reused by all overlay renderers).
    crossPoints_->SetNumberOfPoints(6);
    vtkNew<vtkCellArray> lines;
    for (vtkIdType i = 0; i < 3; ++i) {
      const vtkIdType ids[2] = {2 * i, 2 * i + 1};
      lines->InsertNextCell(2, ids);
    }
    crossPoly_->SetPoints(crossPoints_);
    crossPoly_->SetLines(lines);
    for (int v = 0; v < 4; ++v) {
      vtkNew<vtkPolyDataMapper> m;
      m->SetInputData(crossPoly_);
      vtkNew<vtkActor> a;
      a->SetMapper(m);
      a->GetProperty()->SetColor(1.0, 0.85, 0.1);
      a->GetProperty()->SetLineWidth(1.5);
      a->GetProperty()->SetOpacity(0.8);
      a->PickableOff();
      overlays_[v]->AddActor(a);
    }

    // Trajectory line (filled in by setTrajectory).
    {
      vtkNew<vtkCellArray> l;
      const vtkIdType ids[2] = {0, 1};
      l->InsertNextCell(2, ids);
      trajPoints_->SetNumberOfPoints(2);
      trajPoints_->SetPoint(0, 0, 0, 0);
      trajPoints_->SetPoint(1, 0, 0, 0);
      trajPoly_->SetPoints(trajPoints_);
      trajPoly_->SetLines(l);
      for (int v = 0; v < 4; ++v) {
        vtkNew<vtkPolyDataMapper> m;
        m->SetInputData(trajPoly_);
        auto a = vtkSmartPointer<vtkActor>::New();
        a->SetMapper(m);
        a->GetProperty()->SetColor(0.2, 0.9, 1.0);
        a->GetProperty()->SetLineWidth(3.0);
        a->PickableOff();
        a->VisibilityOff();
        overlays_[v]->AddActor(a);
        trajActors_[v] = a;
      }
    }

    // Labels.
    for (int v = 0; v < 4; ++v) {
      labels_[v] = vtkSmartPointer<vtkTextActor>::New();
      labels_[v]->GetTextProperty()->SetFontSize(14);
      labels_[v]->GetTextProperty()->SetColor(0.9, 0.9, 0.9);
      labels_[v]->GetPositionCoordinate()->SetCoordinateSystemToNormalizedViewport();
      labels_[v]->GetPositionCoordinate()->SetValue(0.015, 0.015);
      renderers_[v]->AddActor2D(labels_[v]);
    }
    for (int v = 0; v < 3; ++v) addOrientationMarkers(v);

    picker_->SetTolerance(0.0005);

    interactor_->SetRenderWindow(window_);
    resetCameras();
    update();
  }

  // Anatomical letters at the edges of each 2D view.
  void addOrientationMarkers(int v) {
    // {left, right, top, bottom} letters for radiological display.
    static const char* marks[3][4] = {{"R", "L", "A", "P"},   // axial, viewed from feet
                                      {"R", "L", "S", "I"},   // coronal, viewed from front
                                      {"A", "P", "S", "I"}};  // sagittal, viewed from left
    const double pos[4][2] = {{0.02, 0.5}, {0.96, 0.5}, {0.5, 0.95}, {0.5, 0.06}};
    for (int k = 0; k < 4; ++k) {
      vtkNew<vtkTextActor> t;
      t->SetInput(marks[v][k]);
      t->GetTextProperty()->SetFontSize(16);
      t->GetTextProperty()->SetColor(1.0, 0.55, 0.2);
      t->GetTextProperty()->BoldOn();
      t->GetPositionCoordinate()->SetCoordinateSystemToNormalizedViewport();
      t->GetPositionCoordinate()->SetValue(pos[k][0], pos[k][1]);
      renderers_[v]->AddActor2D(t);
    }
  }

  void setup2DCamera(int v) {
    // Camera positions (LPS) for radiological views. With view-up u and
    // direction-of-projection d, screen-right = d x u, which is +x (patient
    // Left) for axial and coronal, so the patient's left is on screen right.
    static const double dop[3][3] = {{0, 0, 1}, {0, 1, 0}, {-1, 0, 0}};
    static const double up[3][3] = {{0, -1, 0}, {0, 0, 1}, {0, 0, 1}};
    vtkCamera* cam = renderers_[v]->GetActiveCamera();
    const Vec3 c = vol_.centerLps();
    cam->ParallelProjectionOn();
    cam->SetFocalPoint(c.data());
    cam->SetPosition(c[0] - 500 * dop[v][0], c[1] - 500 * dop[v][1], c[2] - 500 * dop[v][2]);
    cam->SetViewUp(up[v]);
    renderers_[v]->ResetCamera();
    // Fit the largest in-plane extent.
    const auto corners = vol_.cornersLps();
    Vec3 lo = corners[0], hi = corners[0];
    for (const auto& p : corners) {
      lo = lo.cwiseMin(p);
      hi = hi.cwiseMax(p);
    }
    const Vec3 ext = hi - lo;
    const int n = kViewWorldNormal[v];
    const int upAxis = v == Axial ? 1 : 2;
    const int rightAxis = 3 - n - upAxis;
    cam->SetParallelScale(0.55 * std::max(ext[upAxis], ext[rightAxis]));
  }

  void buildIsosurface() {
    vtkNew<vtkFlyingEdges3D> iso;
    iso->SetInputData(image_);
    iso->SetValue(0, isoValue_);
    iso->ComputeNormalsOff();
    vtkNew<vtkPolyDataNormals> normals;
    normals->SetInputConnection(iso->GetOutputPort());
    normals->SetFeatureAngle(60.0);
    // Direction matrices with det < 0 mirror the mesh; flip normals back outward.
    normals->SetFlipNormals(vol_.direction().determinant() < 0);
    vtkNew<vtkPolyDataMapper> mapper;
    mapper->SetInputConnection(normals->GetOutputPort());
    mapper->ScalarVisibilityOff();
    isoActor_ = vtkSmartPointer<vtkActor>::New();
    isoActor_->SetMapper(mapper);
    isoActor_->SetUserMatrix(toLps_);
    isoActor_->GetProperty()->SetColor(modality_ == stx::Modality::CT ? 0.95 : 0.9,
                                       modality_ == stx::Modality::CT ? 0.92 : 0.72,
                                       modality_ == stx::Modality::CT ? 0.84 : 0.62);
    isoActor_->GetProperty()->SetOpacity(0.35);
    isoActor_->PickableOff();
    isoActor_->VisibilityOff();
    renderers_[ThreeD]->AddActor(isoActor_);
    std::cout << "Isosurface at " << isoValue_ << " ("
              << (modality_ == stx::Modality::CT ? "HU, bone" : "Otsu, skin") << ")\n";
  }

  void update() {
    // Slices.
    for (int v = 0; v < 3; ++v) {
      const int a = voxelAxis_[v];
      const int s = static_cast<int>(std::lround(cursorIdx_[a]));
      for (int copy = 0; copy < 2; ++copy) {
        sliceMappers_[v][copy]->SetSliceNumber(s);
        if (overlay_) overlayMappers_[v][copy]->SetSliceNumber(s);
      }
    }

    // Crosshair: three segments through the cursor along the voxel axes,
    // spanning the volume. Lifted toward each 2D camera by the overlay layer.
    const Vec3 cur = vol_.indexToLps(cursorIdx_);
    const auto sz = vol_.size();
    for (int a = 0; a < 3; ++a) {
      Vec3 i0 = cursorIdx_, i1 = cursorIdx_;
      i0[a] = 0;
      i1[a] = sz[a] - 1.0;
      const Vec3 p0 = vol_.indexToLps(i0), p1 = vol_.indexToLps(i1);
      crossPoints_->SetPoint(2 * a, p0.data());
      crossPoints_->SetPoint(2 * a + 1, p1.data());
    }
    crossPoints_->Modified();

    // Move each 2D camera so its slice is in front of it (keeps clipping sane).
    for (int v = 0; v < 3; ++v) {
      vtkCamera* cam = renderers_[v]->GetActiveCamera();
      double fp[3], pos[3];
      cam->GetFocalPoint(fp);
      cam->GetPosition(pos);
      const int n = kViewWorldNormal[v];
      const double shift = cur[n] - fp[n];
      fp[n] += shift;
      pos[n] += shift;
      cam->SetFocalPoint(fp);
      cam->SetPosition(pos);
      renderers_[v]->ResetCameraClippingRange();
    }

    // Text.
    const Vec3 ras = stx::lpsToRas(cur);
    const double value = vol_.sampleIndex(cursorIdx_);
    for (int v = 0; v < 3; ++v) {
      const int a = voxelAxis_[v];
      std::ostringstream os;
      os << kViewNames[v] << "  slice " << std::lround(cursorIdx_[a]) + 1 << "/" << sz[a];
      labels_[v]->SetInput(os.str().c_str());
    }
    std::ostringstream os;
    os << std::fixed << std::setprecision(1) << "voxel (" << cursorIdx_[0] << ", "
       << cursorIdx_[1] << ", " << cursorIdx_[2] << ")\n"
       << "LPS   (" << cur[0] << ", " << cur[1] << ", " << cur[2] << ") mm\n"
       << "RAS   (" << ras[0] << ", " << ras[1] << ", " << ras[2] << ") mm\n"
       << "value " << std::setprecision(2) << value
       << (modality_ == stx::Modality::CT ? " HU" : "") << "\n"
       << "W/L   " << std::setprecision(0) << imageProperty_->GetColorWindow() << " / "
       << imageProperty_->GetColorLevel();
    if (atlas_) {
      const std::string name = atlas_->nameAt(cur);
      os << "\natlas " << (name.empty() ? "-" : name);
    }
    labels_[ThreeD]->SetInput(os.str().c_str());

    render();
  }

  // Render only once the window is live (avoids opening a window during setup
  // or before off-screen mode is chosen for screenshots).
  void render() {
    if (interactor_->GetInitialized()) window_->Render();
  }

  const stx::Volume& vol_;
  const stx::Volume* overlay_ = nullptr;  // already on vol_'s grid
  bool overlayIsLabels_ = false;
  std::optional<std::pair<double, double>> overlayRange_;  // --overlay-range
  const stx::Atlas* atlas_ = nullptr;     // labels + names, for the readout
  vtkSmartPointer<vtkImageData> overlayImage_;
  vtkNew<vtkImageProperty> overlayProperty_;
  vtkSmartPointer<vtkImageSlice> overlaySlices_[3][2];
  vtkSmartPointer<vtkImageSliceMapper> overlayMappers_[3][2];
  vtkProp3D* pickProps_[3] = {nullptr, nullptr, nullptr};
  std::string landmarksPath_;
  stx::IntensityStats stats_;
  stx::Modality modality_ = stx::Modality::Unknown;
  double isoValue_ = 0;

  vtkSmartPointer<vtkImageData> image_;
  vtkSmartPointer<vtkMatrix4x4> toLps_;
  int voxelAxis_[3] = {2, 1, 0};
  Vec3 cursorIdx_ = Vec3::Zero();

  vtkNew<vtkRenderWindow> window_;
  vtkNew<vtkRenderWindowInteractor> interactor_;
  vtkSmartPointer<vtkRenderer> renderers_[4];
  vtkSmartPointer<vtkRenderer> overlays_[4];
  vtkSmartPointer<vtkImageSlice> slices_[3][2];
  vtkSmartPointer<vtkImageSliceMapper> sliceMappers_[3][2];
  vtkNew<vtkImageProperty> imageProperty_;
  vtkNew<vtkPoints> crossPoints_;
  vtkNew<vtkPolyData> crossPoly_;
  vtkNew<vtkPoints> trajPoints_;
  vtkNew<vtkPolyData> trajPoly_;
  vtkSmartPointer<vtkActor> trajActors_[4];

 public:
  /// Show a target -> entry line in every view (projected onto 2D slices).
  void setTrajectory(const Vec3& target, const Vec3& entry) {
    trajPoints_->SetPoint(0, target.data());
    trajPoints_->SetPoint(1, entry.data());
    trajPoints_->Modified();
    for (auto& a : trajActors_) a->VisibilityOn();
    render();
  }

 private:
  vtkSmartPointer<vtkTextActor> labels_[4];
  vtkSmartPointer<vtkActor> isoActor_;
  vtkNew<vtkCellPicker> picker_;
};

// ---------------------------------------------------------------------------
// Interaction: 2D views pick / scroll, 3D view behaves like a trackball.
// ---------------------------------------------------------------------------
class ViewerStyle : public vtkInteractorStyleTrackballCamera {
 public:
  static ViewerStyle* New();
  vtkTypeMacro(ViewerStyle, vtkInteractorStyleTrackballCamera);

  Viewer* viewer = nullptr;

  void OnLeftButtonDown() override {
    const int v = pokedView();
    if (v >= 0 && v < ThreeD) {
      picking_ = v;
      pickAtEvent();
      return;
    }
    vtkInteractorStyleTrackballCamera::OnLeftButtonDown();
  }
  void OnLeftButtonUp() override {
    if (picking_ >= 0) {
      picking_ = -1;
      return;
    }
    vtkInteractorStyleTrackballCamera::OnLeftButtonUp();
  }
  void OnMouseMove() override {
    if (picking_ >= 0) {
      pickAtEvent();
      return;
    }
    vtkInteractorStyleTrackballCamera::OnMouseMove();
  }
  void OnMouseWheelForward() override { wheel(+1); }
  void OnMouseWheelBackward() override { wheel(-1); }

  // Right drag in a 2D view should zoom, never rotate; trackball right = dolly already.
  void OnChar() override {}  // disable VTK's default single-key actions (e.g. 'w' wireframe)
  void OnKeyPress() override {
    const std::string key = GetInteractor()->GetKeySym() ? GetInteractor()->GetKeySym() : "";
    const int v = pokedView();
    if (key == "Up" && v >= 0 && v < ThreeD) viewer->stepSlice(v, +1);
    else if (key == "Down" && v >= 0 && v < ThreeD) viewer->stepSlice(v, -1);
    else if (key == "0" || key == "1" || key == "2" || key == "3") viewer->applyPreset(key[0] - '0');
    else if (key == "i") viewer->toggleIso();
    else if (key == "o") viewer->toggleOverlay();
    else if (key == "bracketleft") viewer->changeOverlayOpacity(-0.1);
    else if (key == "bracketright") viewer->changeOverlayOpacity(+0.1);
    else if (key == "p") viewer->saveLandmark();
    else if (key == "r") viewer->resetCameras();
    else if (key == "h") printHelp();
    else if (key == "q" || key == "Escape") GetInteractor()->TerminateApp();
  }

  static void printHelp() {
    std::cout << "Slice views: left click/drag = crosshair, wheel or Up/Down = slice,\n"
                 "             right drag = zoom, middle drag = pan\n"
                 "3D view:     left = rotate, right = zoom, middle = pan\n"
                 "Keys:        1 brain  2 bone  3 soft tissue  0 auto window\n"
                 "             i isosurface  p save landmark  r reset  q quit\n"
                 "             o overlay on/off  [ ] overlay opacity\n";
  }

 private:
  int pokedView() {
    const int* pos = GetInteractor()->GetEventPosition();
    FindPokedRenderer(pos[0], pos[1]);
    return viewer->viewOf(GetCurrentRenderer());
  }

  void pickAtEvent() {
    const int* pos = GetInteractor()->GetEventPosition();
    Vec3 lps;
    if (viewer->pick(picking_, pos[0], pos[1], lps)) viewer->setCursorLps(lps);
  }

  void wheel(int dir) {
    const int v = pokedView();
    if (v >= 0 && v < ThreeD) viewer->stepSlice(v, dir);
    else if (dir > 0) vtkInteractorStyleTrackballCamera::OnMouseWheelForward();
    else vtkInteractorStyleTrackballCamera::OnMouseWheelBackward();
  }

  int picking_ = -1;
};
vtkStandardNewMacro(ViewerStyle);

int usage() {
  std::cerr << "usage: stx-viewer <image | DICOM dir> [--iso VALUE] [--landmarks FILE]\n"
               "                  [--screenshot FILE.png] [--size WxH] [--preset 0-3]\n"
               "                  [--show-iso] [--overlay FILE [--transform T.tfm]] [--overlay-range LO HI]\n"
               "                  [--zoom F]\n"
               "                  [--labels FILE [--label-table TSV]] [--cursor X Y Z (LPS mm)]\n"
               "                  [--trajectory trajectory.csv]\n";
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return usage();
  std::string input = argv[1], screenshot, landmarks = "landmarks.csv", overlayPath, transformPath,
              labelsPath, labelTablePath;
  std::optional<stx::Vec3> cursor;
  std::optional<std::pair<double, double>> overlayRange;
  std::string trajectoryPath;
  double iso = std::nan("");
  int width = 1280, height = 1000, preset = 0;
  double zoom = 1.0;
  bool showIso = false;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    try {
      if (a == "--iso") iso = std::stod(next());
      else if (a == "--landmarks") landmarks = next();
      else if (a == "--screenshot") screenshot = next();
      else if (a == "--preset") preset = std::stoi(next());
      else if (a == "--show-iso") showIso = true;
      else if (a == "--overlay") overlayPath = next();
      else if (a == "--transform") transformPath = next();
      else if (a == "--zoom") zoom = std::stod(next());  // slice views, centred on the cursor
      else if (a == "--overlay-range") {  // colour the overlay from LO (transparent) to HI
        const double lo = std::stod(next()), hi = std::stod(next());
        overlayRange = std::make_pair(lo, hi);
      }
      else if (a == "--labels") labelsPath = next();
      else if (a == "--trajectory") trajectoryPath = next();
      else if (a == "--cursor") {  // LPS mm
        const double x = std::stod(next()), y = std::stod(next()), z = std::stod(next());
        cursor = stx::Vec3(x, y, z);
      }
      else if (a == "--label-table") labelTablePath = next();
      else if (a == "--size") {
        const std::string s = next();
        if (std::sscanf(s.c_str(), "%dx%d", &width, &height) != 2) return usage();
      } else return usage();
    } catch (const std::exception& e) {
      std::cerr << "error: " << e.what() << '\n';
      return usage();
    }
  }

  try {
    const stx::Volume vol = stx::loadVolume(input);
    stx::Volume overlay;
    if (!overlayPath.empty()) {
      const stx::Volume raw = stx::loadVolume(overlayPath);
      const stx::Affine3 t =
          transformPath.empty() ? stx::Affine3::Identity() : stx::loadTransform(transformPath);
      const float outside = std::min(0.0f, *std::min_element(raw.data(), raw.data() + raw.voxelCount()));
      overlay = stx::resampleInto(raw, vol, t, outside);
    } else if (!transformPath.empty()) {
      throw std::invalid_argument("--transform needs --overlay");
    }
    std::optional<stx::Atlas> atlas;
    if (!labelsPath.empty()) {
      if (!overlay.empty()) throw std::invalid_argument("use either --overlay or --labels, not both");
      const stx::Volume raw = stx::loadVolume(labelsPath);
      overlay = stx::resampleInto(raw, vol, stx::Affine3::Identity(), 0.0f, /*nearest=*/true);
      if (!labelTablePath.empty()) atlas.emplace(overlay, stx::Atlas::readLabelTable(labelTablePath));
    }
    Viewer viewer(vol, landmarks, iso, overlay.empty() ? nullptr : &overlay, !labelsPath.empty(),
                  atlas ? &*atlas : nullptr, overlayRange);
    viewer.window()->SetSize(width, height);
    viewer.applyPreset(preset);
    if (!trajectoryPath.empty()) {
      std::optional<Vec3> tgt, ent;
      for (const auto& lm : stx::loadLandmarks(trajectoryPath)) {
        if (lm.label == "target") tgt = lm.lps;
        if (lm.label == "entry") ent = lm.lps;
      }
      if (!tgt || !ent) throw std::invalid_argument(trajectoryPath + ": needs 'target' and 'entry' rows");
      viewer.setTrajectory(*tgt, *ent);
      if (!cursor) cursor = *tgt;  // start at the target
    }
    if (cursor) viewer.setCursorLps(*cursor);
    if (showIso) viewer.toggleIso();

    if (!screenshot.empty()) {
      viewer.window()->OffScreenRenderingOn();
      viewer.resetCameras();
      if (zoom > 1) viewer.zoom2D(zoom);
      if (!viewer.saveScreenshot(screenshot)) {
        std::cerr << "error: could not write " << screenshot << '\n';
        return 1;
      }
      std::cout << "Wrote " << screenshot << '\n';
      return 0;
    }

    vtkNew<ViewerStyle> style;
    style->viewer = &viewer;
    viewer.interactor()->SetInteractorStyle(style);
    viewer.interactor()->Initialize();
    ViewerStyle::printHelp();
    if (zoom > 1) viewer.zoom2D(zoom);
    viewer.window()->Render();
    viewer.interactor()->Start();
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
