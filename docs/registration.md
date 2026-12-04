# Registration and AC-PC coordinates

Step 2 answers one question: **where is this point in that other image, or
in that atlas?** Every later step (targeting, trajectory, stimulation)
depends on it.

## 1. Point-based registration (`stx/registration/PointRegistration.h`)

Given the same N ≥ 3 landmarks located in two spaces (frame fiducials in CT
and in frame coordinates, or skull markers in two scans), find the rotation R
and translation t that best map one onto the other:

```
minimise  Σ |R p_i + t − q_i|²
```

The closed-form solution (Arun, Horn, Umeyama):

1. Subtract the centroids p̄ and q̄.
2. Build the 3×3 cross-covariance H = Σ (p_i − p̄)(q_i − q̄)ᵀ.
3. Take the SVD, H = U S Vᵀ. Then R = V · diag(1, 1, det(VUᵀ)) · Uᵀ. The
   det term stops the answer from being a mirror image.
4. t = q̄ − R p̄.

`registerPoints()` implements exactly this, and the tests check it against
Eigen's own `umeyama()`.

### FRE is not TRE

After fitting, the residual at the fiducials (**FRE**) is easy to report but
says little about accuracy at the **target**. Fitzpatrick showed that the
expected target error is

```
TRE²(r) ≈ FLE²/N · (1 + ⅓ Σₖ dₖ²/fₖ²)
```

where FLE is the error in picking each fiducial, dₖ is the target's distance
from the k-th principal axis of the fiducial cloud, and fₖ is the RMS
distance of the fiducials from that axis. The practical lessons are:

* Use more fiducials (N), spread widely (large fₖ).
* Put the target near the fiducials' centroid (small dₖ). This is one reason
  frames surround the head.
* A small FRE does *not* prove a small TRE.

`predictedTre()` computes the formula. `test_point_registration` confirms it
with a 4,000-trial Monte Carlo simulation, and the two agree within 0.03 mm.

## 2. Image registration: CT onto MRI (`stx-register`)

CT shows bone and metal (frame rods, electrodes). MRI shows soft tissue (the
STN, GPi and thalamus). Fusing them combines both. They share no intensity
scale: bone is bright on CT but dark on T1. So we maximise **mutual
information** (MI), which measures how well one image's intensity predicts the
other's, whatever the mapping between them.

The pipeline in `registerImages()`:

1. **Initialise**: overlap the two volumes' geometric centres.
2. **Rigid** (6 DOF, a `VersorRigid3DTransform`): regular-step gradient
   descent on Mattes MI, sampling 10% of voxels at random with a fixed seed.
   Results repeat to within a few hundredths of a degree. They aren't exact
   because multithreading changes the order of the sums. It runs coarse to fine (shrink 4→2→1, smoothing
   2→1→0 mm) so it doesn't get trapped by small details early.
3. **Affine** (optional, `--affine`): adds scale and shear, starting from the
   rigid result.

Parameter scales are estimated from physical shift, so one unit of rotation
and one unit of translation move voxels by similar distances.

**Transform direction.** As in ITK and Slicer, the result maps *fixed-space
points to moving-space points* (the direction needed for resampling). To
carry a point picked on the CT (moving) into MRI (fixed) space, use the
inverse.

### Lesson learned: don't initialise CT by centre of mass

ITK examples often initialise by "moments" (centre of mass). CT intensities
are mostly negative: air is −1000 HU, the area outside the scan circle is
padded with −3024, and the scanner table adds mass. A CT's intensity-weighted
"centre of mass" is therefore meaningless. On the sample data it trapped the
optimizer at a solution about 6° wrong. Geometric-centre initialisation (now
the default) converges correctly. `--init-moments` is still available for
MRI-to-MRI registration with very different fields of view.

### Accuracy on real data

The Slicer CT and T1 (same person) are already almost aligned. To get a
known ground truth, `scripts/misalign_nrrd.py` rotates the CT by
(8°, −5°, 12°) and shifts it by (10, −15, 7) mm by editing only its header.
`stx-register` then recovers the transform:

| | Rotation (deg) | Mean / max error over a 120 mm cube | Time |
|---|---|---|---|
| Truth | 8.00, −5.00, 12.00 | | |
| Recovered (rigid) | 7.88, −5.15, 11.68 | 0.33 / 0.57 mm | ~10 s |

That is sub-voxel accuracy, given that the CT slices are 2.5 mm apart and
the T1 slices are 7 mm apart.

| Before registration | After registration |
|---|---|
| ![](images/fusion-unregistered.png) | ![](images/fusion-registered.png) |

*The CT's bone (yellow, ≥150 HU) over the T1 MRI. Before: the skull floats
through the brain. After: it sits on the MRI's skull.*

To reproduce:

```bash
python3 scripts/misalign_nrrd.py data/slicer/CT-brain.nrrd /tmp/CT-moved.nrrd
build/stx-register data/slicer/MR-brain-T1.nrrd /tmp/CT-moved.nrrd --out ct2mr.tfm
build/stx-viewer data/slicer/MR-brain-T1.nrrd --overlay /tmp/CT-moved.nrrd --transform ct2mr.tfm
```

In the viewer, `o` toggles the overlay and `[` / `]` change its opacity.

**Checking a registration yourself.** Pick the same anatomical points on both
images (for example the tips of the petrous bones, the dorsum sellae and the
inion) with `p` in the viewer. Save them to two CSV files with matching
labels, then run `stx-register ... --check-landmarks mr.csv ct.csv`. It
prints the error at each point after registration.

## 3. AC-PC coordinates (`stx-acpc`)

Classical stereotaxy describes targets relative to the **anterior and
posterior commissures**. These are two small white-matter bundles that are
easy to see on a midline sagittal MRI.

* Pick **AC**, **PC**, and a third point **MSP** high in the midline
  (interhemispheric fissure) with the viewer's `p` key.
* `stx-acpc landmarks.csv` builds the frame and prints positions in it:
  * y axis along PC→AC (anterior)
  * z axis in the midsagittal plane, perpendicular to y (superior), found by
    Gram-Schmidt from AC→MSP
  * x = y × z (patient right)
  * origin at the mid-commissural point (`--origin ac|pc` to change it)
* It also lists the textbook *indirect* targets and their patient
  coordinates: STN ≈ (±12, −2, −4), GPi ≈ (±20, +2, −4), and Vim ≈ (±14,
  PC + 25% of the AC-PC length, 0) mm. With `--targets-out t.csv` you can
  load them back into the viewer to see where they land on this patient's
  anatomy.

The code refuses AC-PC lengths outside 15–40 mm (adults are typically
23–28 mm). That catches swapped or mislabelled points. It also refuses an MSP
too close to the AC-PC line, because that leaves the midsagittal plane
undefined.

> Indirect targets are only a starting point. Real anatomy varies by several
> millimetres, which is why surgeons refine targets directly on the MRI and
> confirm them with microelectrode recording and test stimulation. Research and
> education only.

## 4. MNI space and the DBS atlas (`stx-atlas`)

Instead of textbook numbers, we can bring a **3D atlas of the actual
nuclei** onto the patient. The atlas is MASSP (Bazin et al. 2020), with 63
structures in MNI152 2009c space, including the STN, GPi, GPe, red nucleus,
substantia nigra, and even the AC and PC. Brains differ in shape, so this
needs a *nonlinear* registration.

```
template point x  ->  patient point  y = A( x + u(x) )
```

1. **Affine** A: rigid then affine with mutual information. Both images are
   MRI, so centre-of-mass initialisation is safe here.
2. **Deformable** u: **SyN** (symmetric normalisation, Avants et al. 2008),
   the method behind ANTs. It finds a smooth, invertible
   (*diffeomorphic*) displacement field by maximising local
   cross-correlation in 5×5×5 windows. It optimises from both ends toward the
   middle, so we get the exact inverse field too. Points move both ways with
   no approximation.
3. **Labels to patient**: for every patient voxel, find its template point
   (patient→template map) and read the atlas label there, using
   nearest-neighbour lookup so labels are never blended.
4. **Points**: structure centroids are mapped point-wise (template→patient),
   which is more precise than recomputing them from the warped label image.

Resolution trade-off: the field is solved at 8, 4, then 2 mm. A 2 mm field is
plenty for nuclei a few mm across and keeps the run to about 3 minutes. Change
`TemplateWarpOptions` for a 1 mm final level if you want it, at about 4× the
time.

### Results on the sample MRHead

```
right-subthalamic-nuclei  MNI RAS (10.7, -12.1, -8.2)  patient RAS (10.5, 3.6, -0.0)  220 mm3
...
Atlas-derived AC-PC: length 28.5 mm
Atlas structures in AC-PC coordinates (x right, y anterior, z up; MCP origin):
  right-subthalamic-nuclei      (  11.6   -0.5   -3.2)
  left-subthalamic-nuclei       ( -10.0   -1.5   -2.7)
  classical STN (+-12, -2, -4)
```

* The atlas STN lands within about 2 mm of the classical indirect target,
  which is a good agreement check between two independent methods.
* STN volume is about 200 mm³, in line with published estimates of roughly
  150–240 mm³.
* **Automatic AC-PC:** the atlas's AC and PC labels, carried onto the
  patient, give AC-PC coordinates with no manual picking. These are label
  centroids, not the classical bundle edges, which is why the length (28.5 mm)
  is a bit longer than the usual 23–28 mm. Pick AC/PC by hand and pass
  `--acpc` to compare.

![Atlas structures on the patient](images/atlas-mrhead.png)

*MASSP structures warped onto the MRHead sample. The crosshair sits at the
right STN's centroid, and the readout names the structure under it.*

### Validation

`test_template_warp` builds a synthetic brain and deforms it with a known
affine plus a smooth 4 mm local bump. It then checks:

| | Mean error near the bump |
|---|---|
| Affine only | 3.4 mm |
| Affine + SyN | 0.5 mm (2 mm voxels) |
| Round trip template→patient→template | 0.02 mm |

### Try it

```bash
build/stx-atlas data/slicer/MR-head.nrrd --out-dir atlas_out
build/stx-viewer data/slicer/MR-head.nrrd \
    --labels atlas_out/atlas_in_patient.nii.gz \
    --label-table data/atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv
```

`atlas_out/targets.csv` lists the structure centroids plus the atlas AC, PC
and MSP, so `stx-acpc atlas_out/targets.csv` works on it directly.

`--reuse-warp` skips the 3-minute registration on later runs. Also check
`template_in_patient.nii.gz` (the MNI brain warped onto the patient) as an
overlay: if its ventricles and sulci line up with the patient's, the warp is
good.

> Atlas-based targeting typically has 1–3 mm errors, which is comparable to
> the size of the STN itself. Surgeons use it as one input alongside direct
> visualisation on high-field MRI and intra-operative physiology.
