# Coordinate systems

Getting coordinates wrong is the classic way to put an electrode in the wrong
hemisphere, so this page pins down exactly what every number in stereotaxis
means.

## 1. Voxel index space (i, j, k)

The position of a voxel in the 3D array. `i` is the fastest-changing index in
memory. Indices are *continuous*: (10.5, 3, 7) is halfway between two voxel
centres. Voxel centres are at whole numbers, and the grid covers
[-0.5, n-0.5] along each axis.

## 2. Patient space: LPS millimetres (what we store)

stereotaxis uses the same convention as DICOM and ITK:

| axis | positive direction |
|---|---|
| x | patient **L**eft |
| y | patient **P**osterior |
| z | patient **S**uperior |

The scanner defines the origin; it is *not* anatomically meaningful (it is
not AC, not the centre of the head). A voxel index maps to LPS by

```
p_LPS = origin + D · diag(spacing) · [i, j, k]ᵀ
```

`D` is a 3x3 **direction matrix**: column *c* is the unit vector, in LPS, that
voxel axis *c* points along. For a perfectly axial scan stored "LPS", D = I.
For the sample CT, D is *not* diagonal because the CT gantry was tilted, and
the viewer shows that as tilted crosshairs in the sagittal view.

In code: `Volume::indexToLps()` returns this as a 4x4 affine (an
`Eigen::Affine3d`), and `Volume::lpsToIndex()` is its inverse.

## 3. RAS millimetres (what most neuroscience papers use)

NIfTI files, FSL, FreeSurfer, MNI coordinates, and most DBS papers use **RAS**:
+x Right, +y Anterior, +z Superior. It is LPS with x and y negated:

```
p_RAS = diag(-1, -1, 1) · p_LPS
```

So an MNI coordinate of the left STN, roughly (-12, -13, -7) RAS, is
(12, 13, -7) in LPS. `stx::lpsToRas()` and `stx::rasToLps()` do this. ITK
converts NIfTI's RAS header to LPS on load, so a `Volume` is always LPS
inside.

## 4. Orientation codes

`stx-info` prints a code such as `RAS` or `LPS`: one letter per voxel axis,
naming the direction that index *increases toward*. `RAS` means i increases
toward the patient's right, j toward anterior and k toward superior. This
matches nibabel's `aff2axcodes`. (ITK's own `RAI`-style codes use the
opposite "comes from" convention. We avoid that one because it confuses
everyone.)

## 5. Display conventions (viewer)

Slice views are **radiological**: you look at the patient from the feet
(axial) or from the front (coronal), so the patient's left is on the
screen's right. The orange letters on each view's edges show this. Sagittal
views are seen from the patient's left, so anterior is on the screen's left.

The viewer slices along the voxel axes, not along true anatomical planes.
For oblique acquisitions, the "axial" view is the voxel plane closest to
axial. Reslicing along arbitrary planes (needed for AC-PC aligned views and
probe's-eye views) comes in steps 2 and 3.

## 6. Coming in step 2

* **AC-PC space**: origin at the anterior commissure (or mid-commissural
  point), y along AC→PC, z up through the interhemispheric plane. This is
  where classical stereotactic targets are given, e.g. STN ≈ 12 mm lateral,
  2 mm posterior, 4 mm inferior to the mid-commissural point.
* **Frame space**: Leksell or CRW coordinates relative to a stereotactic frame.
* **MNI space**: atlas coordinates reached via a nonlinear warp.
