# PET images

> Research and education only. Nothing here has been validated against a
> vendor workstation; do not use the numbers for diagnosis.

Positron emission tomography (PET) images where a radioactive tracer went.
For functional neurosurgery the classic uses are FDG (glucose metabolism,
e.g. finding a hypometabolic epileptic focus) and dopamine tracers such as
F-DOPA or DaT ligands (nigrostriatal function in Parkinson's disease). PET
voxels are big (2 to 4 mm) and blurry, so PET is always read on top of an MRI.

## What a PET voxel means

A reconstructed PET voxel holds an **activity concentration**, usually in
Bq/mL. Two corrections turn that into something comparable between scans.

**Decay.** The tracer decays while the scanner runs (F-18 halves every
109.8 min, C-11 every 20.3 min). Scanners almost always correct each frame
back to one reference time, the scan start in DICOM (`DecayCorrection =
START`). If a frame from `s` to `s + d` seconds after injection was *not*
corrected, its mean activity is

    A_mean = A_0 · e^(−λs) · (1 − e^(−λd)) / (λd),   λ = ln 2 / T½

so `stx::decayCorrectionToInjection` multiplies by the inverse of that factor.
All frames are then referenced to the injection time.

**Dose and body size.** The body-weight standardised uptake value is

    SUVbw = C [Bq/mL] · weight [g] / (dose [Bq] · 2^(−t_ref / T½))

where `t_ref` is the time between injection and the decay-correction
reference. An SUV of 1 means "tracer spread evenly through the body" (taking
tissue density as 1 g/mL). Grey matter in a normal FDG scan is typically 5 to 10.

## Where the numbers come from

| Quantity | DICOM tag | BIDS `_pet.json` |
|---|---|---|
| Pixel units | Units (0054,1001): `BQML`, `GML` (already SUV), `CNTS` | `Units` (e.g. `Bq/mL`) |
| Injected dose | RadionuclideTotalDose (0018,1074) in Bq | `InjectedRadioactivity` + `InjectedRadioactivityUnits` |
| Injection time | RadiopharmaceuticalStartDateTime (0018,1078), or StartTime (0018,1072) | `InjectionStart`, seconds relative to `TimeZero` |
| Half-life | RadionuclideHalfLife (0018,1075) | `RadionuclideHalfLife` if dcm2niix wrote it, else looked up from `TracerRadionuclide` |
| Decay correction | DecayCorrection (0054,1102): `START`, `ADMIN`, `NONE`; reference = series time | `ImageDecayCorrected`, `ImageDecayCorrectionTime` |
| Body weight | PatientWeight (0010,1030) in kg | not in the sidecar (BIDS puts it in `participants.tsv`); pass `--weight-kg` |
| Frames | ImageIndex (0054,1330) / NumberOfSlices (0054,0081), AcquisitionTime, ActualFrameDuration | 4th NIfTI dimension, `FrameTimesStart`, `FrameDuration` |

Pixel values in DICOM are integers times a rescale slope that differs from
slice to slice; ITK applies each slice's own slope. Philips `CNTS` images
carry a private SUV factor (7053,1000), which is used when present.

## Dynamic scans

A dynamic scan is a 4D series of frames: short ones right after the injection,
longer ones later. `loadPet` returns one 3D volume: a single frame
(`--frame N`) or the duration-weighted mean of a range (`--frames A:B`, end
optional). For tracer uptake and for registration, average the late frames:
the early ones show the blood pool and are noisy.

## Using it

```bash
# Info, frame table and SUV of a dynamic OpenNeuro scan, averaged from 15 min on
build/stx-pet sub-PS11_ses-baseline_pet.nii.gz --frames 12: --suv --weight-kg 60 \
    --out pet_suv.nii.gz

# Same, and fuse it onto the subject's T1 (rigid mutual information, ~20 s)
build/stx-pet sub-PS11_ses-baseline_pet.nii.gz --frames 12: \
    --register-to sub-PS11_ses-baseline_T1w.nii.gz \
    --transform pet_to_mri.tfm --resampled pet_in_t1.nii.gz

# View it on the MRI
build/stx-viewer sub-PS11_ses-baseline_T1w.nii.gz --overlay pet_in_t1.nii.gz

# A DICOM directory works the same way (pick a series with --series UID;
# `stx-info --list-series DIR` lists them)
build/stx-pet path/to/pet_dicom --suv
```

PET scanners store images in scanner coordinates, often 20 cm or more away
from where the MRI puts the head. Registration starts by lining up the image
centres, so that offset is not a problem: on the OpenNeuro example above the
result has a translation of about 330 mm and the brain outlines and
ventricles line up:

![[11C]PS13 PET (frames from 15 min on) fused onto the same person's T1 MRI](images/pet-on-t1.png)

*OpenNeuro ds004230, sub-PS11 (CC0). PET in SUV with an assumed 60 kg weight,
shown from 0.3 to 2.*

In C++:

```cpp
#include "stx/io/PetIO.h"

stx::PetLoadOptions o;
o.firstFrame = 12;       // to the last frame
o.suv = true;
o.weightKg = 60;         // overrides the file
stx::PetImage pet = stx::loadPet("sub-01_pet.nii.gz", o);
// pet.volume is a stx::Volume like any other: register, resample, sample.
```

## Limits

- Enhanced multi-frame PET DICOM (one file holding every slice) is not read;
  classic one-slice-per-file series are.
- Lean-body-mass and body-surface-area SUV are not computed, only body weight.
- For DICOM with `DecayCorrection = START`, the scan start is the series time,
  or the earliest acquisition time if the series time is later (a sign of
  re-reconstruction). GE's private pre-processing time tag is not read.
- A dynamic NIfTI is read whole into memory as float (a 200×200×111×33 scan
  takes about 600 MB).
- Only rigid PET-to-MRI registration. That is right for the same person's head.
