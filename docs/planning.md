# Trajectory planning

Step 3 answers the question: **how do we get a straight electrode from the
skull to the target without hitting anything that matters?**

```bash
build/stx-atlas data/slicer/MR-head.nrrd --out-dir atlas_out          # step 2 (once)
build/stx-plan  data/slicer/MR-head.nrrd --atlas-dir atlas_out --out-dir plan_out
build/stx-viewer data/slicer/MR-head.nrrd --trajectory plan_out/trajectory.csv \
                 --overlay plan_out/risk_mask.nii.gz
build/stx-viewer plan_out/probe_eye.nii.gz --cursor 0 0 0             # probe's-eye
```

`--target` picks any structure in `atlas_out/targets.csv` (the default is
`right-subthalamic-nuclei`). `--target-lps X Y Z` takes a point you picked
yourself. `--entry-lps X Y Z` scores a single path you choose instead of
searching.

## 1. What to avoid

A DBS lead is 1.27 mm wide. The main risk is **bleeding**, and the vessels
that bleed run in the **sulci** (the grooves of the cortex) and along the
**ventricle walls**. Our stand-in for "where the vessels are" is CSF, which
fills both:

* **Patient CSF**: inside the brain mask (the template mask warped onto the
  patient), T1 intensities are split into three groups by **k-means**. The
  darkest group is CSF and the other two are grey and white matter.
  `kMeansIntensities()` is Lloyd's algorithm on 1D intensities.
* **Atlas ventricles**: MASSP's lateral, third and fourth ventricle labels
  from step 2.

Real planning adds contrast-enhanced T1 or angiography to see the vessels
themselves. CSF is a teaching proxy.

## 2. Distance maps

For every voxel we precompute the distance in mm to the nearest risk voxel,
using the exact Euclidean distance transform (Maurer, Qi & Raghavan 2003).
It runs in linear time and handles anisotropic voxels. Scoring a path then
costs one lookup per sample instead of a search:

```
d(p) = min over risk voxels r of |p − r|
```

`scorePath()` samples d every 0.5 mm from the target to the entry. It only
counts points inside the brain, because CSF between brain and skull is
unavoidable and holds no vessels the lead can avoid. It reports the
**closest approach** and its depth. **Clearance** = closest approach − lead
radius (0.65 mm). Negative clearance means the lead itself would touch CSF.

## 3. Describing a trajectory: AC-PC angles

Directions are given in the AC-PC frame from step 2, as in DBS papers:

* **Sagittal angle**: angle from the AC-PC line (anterior) in the sagittal
  plane. 90° is straight up. Typical STN paths are around 55–75°.
* **Coronal angle**: tilt from vertical in the coronal plane, positive when
  the entry is further from the midline than the target. Typically 10–25°.

`anglesInAcPc()` and `directionFromAngles()` convert both ways, and the
tests check that the round trip is exact.

## 4. The search

`planTrajectories()` tries every (sagittal, coronal) pair on a grid (default
35–80° × −5–35°, every 2.5°, so 323 paths). For each one it:

1. marches out from the target until it leaves the (warped template) head
   mask, which gives the entry point on the scalp
2. scores the path against the distance map

It ranks paths by closest approach, and treats differences under 0.25 mm as
ties, which go to the shorter path. The run takes about 7 s, mostly for the
distance map.

### Result on the sample MRHead (right STN)

```
  1  sag  77.5  cor  22.5  len  86.5  min dist   4.0 mm at depth  67.5  clearance   3.4
  2  sag  60.0  cor  27.5  len  85.5  min dist   3.6 mm at depth  64.0  clearance   3.0
```

The best path passes lateral to the lateral ventricle and enters on a gyral
crown between two sulci. The closest approach is near the cortex (depth 67
of 86 mm), which is typical: the sulci are the hard part.

| Plan (cyan) over the CSF risk mask (yellow) | Probe's-eye resample |
|---|---|
| ![](images/plan-mrhead.png) | ![](images/probe-eye-mrhead.png) |

## 5. Probe's-eye view

`trajectoryAlignedVolume()` resamples the patient's image on a grid that
follows the path. Its z axis runs along the trajectory, and x and y span
±30 mm across it. In **trajectory coordinates** the target is at (0, 0, 0)
and z is the depth toward the entry. In the viewer:

* the **axial** view looks straight down the path, which is what the
  surgeon sees through the guide tube as the lead advances (scroll to move
  along)
* the **coronal** and **sagittal** views show the whole path as a vertical
  line, so you can see at a glance whether it brushes a sulcus or ventricle

Ignore the L/R/A/P letters for this volume, because it is not in patient
orientation.

## 6. Topology checks (`stx/core/Topology.h`)

A safety check is only as good as the masks it uses. `stx-plan` checks each
ventricle mask's **topology**:

* **b0**: connected pieces
* **b1**: tunnels or handles
* **b2**: enclosed cavities

They come from counting the vertices, edges, faces and cubes of the voxel
complex (Euler characteristic χ = V − E + F − C), flood-filling the
foreground (26-connected) and background (6-connected), and using
χ = b0 − b1 + b2. A ventricle should be (1, 0, 0).

**What it found:** the MASSP ventricle labels are not topologically clean.
They are clean enough for an atlas, but not as a safety barrier.

| | Native atlas (MNI) | Warped to MRHead |
|---|---|---|
| left lateral ventricle | 2 pieces | 2 pieces, 5 tunnels |
| right lateral ventricle | 4 tunnels | 5 tunnels |
| third ventricle | 1 tunnel | 1 tunnel |

A tunnel through a ventricle mask is a "hole in the wall". A trajectory
could pass through it and be scored as safe. Here the patient's own CSF
segmentation also covers the ventricles, which hides the problem. That's
why the risk mask is the *union* of both, and why the check is printed on
every run.

Topology-preserving fixes, such as morphological closing until (1, 0, 0) or
topology-aware segmentation, are a good next exercise.

## Limits (read before trusting any number)

* CSF stands in for vessels. Real vessels need contrast imaging.
* The 2 mm atlas warp and 3-class k-means are approximate. Partial-volume
  voxels at sulcal edges fall either way.
* There are no constraints yet on entry location (for example avoiding the
  motor cortex or staying in front of the coronal suture), lead bending, or
  brain shift after the dura is opened.
* Research and education only.
