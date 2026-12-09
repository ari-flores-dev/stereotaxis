# stereotaxis

A free, open-source C++ engine for learning and researching **stereotactic and
functional neurosurgery**: loading patient scans, fusing CT and MRI, mapping
them to brain atlases, planning electrode trajectories, and modelling deep
brain stimulation (DBS). It uses linear algebra, differential equations and
computational geometry.

> **Research and education only.** stereotaxis is not a medical device. It has
> not been validated for, and must never be used for, diagnosis, treatment or
> surgical planning on real patients.

![Viewer showing an MRI head scan](docs/images/viewer-mr-head.png)

## Status and roadmap

| Step | What | Status |
|---|---|---|
| 1. Foundation | Load NIfTI/NRRD/DICOM, exact voxel↔patient geometry, tri-planar + 3D viewer, landmarks, open datasets | done |
| 2. Coordinates and registration | CT↔MR fusion, fiducial registration + TRE, AC-PC space, nonlinear MNI warp + subcortical atlas (STN, GPi, ...) | done |
| 3. Trajectory planning | AC-PC trajectory angles, CSF/ventricle risk maps, exact distance fields, safest-path search, probe's-eye view, topology checks | done |
| 4. Stimulation modelling | Finite-volume solution of the electric potential around a DBS lead, impedance, volume of tissue activated, myelinated axon cable model | done |
| PET | Load DICOM or 3D/4D NIfTI + BIDS PET, decay correction, SUV, dynamic frame averaging, PET→MRI fusion | done |

## Build

Needs a C++17 compiler, CMake ≥ 3.20, **Eigen 3**, **ITK 5** and (for the viewer) **VTK 9**.

**Ubuntu 24.04 / Debian 13**

```bash
sudo apt install build-essential cmake ninja-build \
     libeigen3-dev libinsighttoolkit5-dev libfftw3-dev libvtk9-dev
```

**macOS (Homebrew)**

```bash
brew install cmake ninja eigen itk vtk
```

**Windows**: use [vcpkg](https://vcpkg.io): `vcpkg install eigen3 itk vtk`, then
pass `-DCMAKE_TOOLCHAIN_FILE=<vcpkg>/scripts/buildsystems/vcpkg.cmake` to CMake.

Then:

```bash
cmake -S . -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

Use `-DSTX_BUILD_VIEWER=OFF` to build without VTK (core library, `stx-info`, tests).

## Get data

```bash
scripts/fetch_data.sh        # ~70 MB of open CT/MRI/template/atlas data into ./data
```

Sources and licences are in [data/README.md](data/README.md), which also lists
where to find more MRI, CT and PET data (including a dynamic PET + T1 pair).

## Try it

```bash
# Everything about a scan's geometry and intensities
build/stx-info data/slicer/CT-brain.nrrd

# Interactive viewer
build/stx-viewer data/slicer/MR-head.nrrd
build/stx-viewer data/slicer/CT-brain.nrrd --show-iso    # bone surface in 3D
build/stx-viewer path/to/dicom_folder

# Fuse CT onto MRI (mutual information), then view the fusion
build/stx-register data/slicer/MR-brain-T1.nrrd data/slicer/CT-brain.nrrd --out ct2mr.tfm
build/stx-viewer data/slicer/MR-brain-T1.nrrd --overlay data/slicer/CT-brain.nrrd --transform ct2mr.tfm

# AC-PC coordinates and textbook targets from landmarks picked with `p`
build/stx-acpc landmarks.csv --targets-out targets.csv

# Warp to MNI and bring the STN, GPi, etc. onto the patient (~3 min)
build/stx-atlas data/slicer/MR-head.nrrd --out-dir atlas_out
build/stx-viewer data/slicer/MR-head.nrrd --labels atlas_out/atlas_in_patient.nii.gz \
    --label-table data/atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv

# Plan the safest straight path to the right STN, then view it
build/stx-plan data/slicer/MR-head.nrrd --atlas-dir atlas_out --out-dir plan_out
build/stx-viewer data/slicer/MR-head.nrrd --trajectory plan_out/trajectory.csv \
    --overlay plan_out/risk_mask.nii.gz
build/stx-viewer plan_out/probe_eye.nii.gz --cursor 0 0 0     # probe's-eye view

# Put a Medtronic 3389 lead on that path and stimulate contact 1 at -3 V, 60 us
build/stx-stim data/slicer/MR-head.nrrd --atlas-dir atlas_out \
    --trajectory plan_out/trajectory.csv --out-dir stim_out
build/stx-viewer data/slicer/MR-head.nrrd --overlay stim_out/efield.nii.gz \
    --overlay-range 0.2 1.5 --trajectory stim_out/lead_trajectory.csv --zoom 5

# PET: average a dynamic scan from frame 12 on, convert to SUV, fuse onto the T1
# (see docs/pet.md for the open dataset this example uses)
build/stx-pet sub-01_pet.nii.gz --frames 12: --suv --weight-kg 60 \
    --register-to sub-01_T1w.nii.gz --resampled pet_in_t1.nii.gz
build/stx-viewer sub-01_T1w.nii.gz --overlay pet_in_t1.nii.gz

# Headless screenshot (handy for debugging and for CI)
build/stx-viewer data/mni/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz --screenshot mni.png
```

**Viewer controls**

| | |
|---|---|
| Left click / drag in a slice view | move the crosshair (all views follow) |
| Mouse wheel, ↑/↓ | change slice |
| Right drag / middle drag | zoom / pan |
| 3D view | left = rotate, right = zoom, middle = pan |
| `1` `2` `3` `0` | window presets: brain, bone, soft tissue, auto |
| `i` | toggle 3D isosurface (bone for CT, skin for MR) |
| `o`, `[` `]` | toggle fusion overlay, change its opacity |
| `p` | save crosshair as a named landmark to `landmarks.csv` (LPS mm) |
| `r` / `h` / `q` | reset cameras / help / quit |

## Layout

```
include/stx/core   Volume (geometry + sampling), Stats, Landmarks, AC-PC, Topology
include/stx/io     Image loading/saving (NIfTI, NRRD, MetaImage, DICOM), PET (SUV, dynamic frames)
include/stx/registration  Point (fiducial), image (mutual information) and template (SyN) registration
include/stx/atlas  Label atlases: structures, centroids, lookup
include/stx/planning  Tissue segmentation, distance maps, trajectories, path search
include/stx/stimulation  Lead models, volume-conductor (finite-volume) solver, axon cable model
src/               Implementations
apps/              stx-info, stx-viewer, stx-register, stx-acpc, stx-atlas, stx-plan, stx-stim, stx-pet
tests/             Unit tests (run with ctest)
docs/              Background notes: coordinates.md, registration.md, planning.md, stimulation.md, pet.md
scripts/           fetch_data.sh, misalign_nrrd.py
```

Start with [docs/coordinates.md](docs/coordinates.md). Every later step
depends on getting LPS, RAS and voxel indices right.

## Licence

[Apache 2.0](LICENSE). Free to use, modify and redistribute, including
commercially. Dependencies (Eigen: MPL-2.0, ITK: Apache-2.0, VTK: BSD-3) are
all free and open source too.
