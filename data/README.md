# Data

Run `scripts/fetch_data.sh` to download everything here (about 70 MB). The
image files are git-ignored; only this README is committed.

All of it is public, de-identified, and free to use. None of it is ours, so
please keep the attributions below if you publish anything made with it.

| File | What it is | Why we use it | Source and licence |
|---|---|---|---|
| `slicer/CT-brain.nrrd` | Head CT, 512x507x76, 0.43x0.43x2.5 mm, gantry-tilted | CT side of CT/MR fusion (step 2); tests oblique geometry | 3D Slicer sample data "CT-MR Brain". Donated by the person imaged "to be used without any restrictions". |
| `slicer/MR-brain-T1.nrrd` | T1 MRI of the **same person** as the CT | MR side of CT/MR fusion | Same as above |
| `slicer/MR-brain-T2.nrrd` | T2 MRI, same person | Multi-contrast registration | Same as above |
| `slicer/MR-head.nrrd` | T1 MRI of a whole head, 256x256x130 | Quick viewer test; AC/PC picking practice | 3D Slicer sample data "MRHead", same terms |
| `mni/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz` | ICBM 2009c nonlinear asymmetric MNI template, 1 mm | Standard space; DBS atlases (e.g. DISTAL) are defined here | McConnell Brain Imaging Centre via [TemplateFlow](https://www.templateflow.org). Free for any use with attribution (Fonov et al. 2011, NeuroImage 54:313; Fonov et al. 2009, NeuroImage 47:S102). |
| `mni/..._desc-brain_mask.nii.gz` | Brain mask for the template | Skull stripping, registration masks | Same as above |
| `mni/..._desc-head_mask.nii.gz` | Head (scalp) mask for the template | Finding where a trajectory enters the head (`stx-plan`) | Same as above |
| `atlas/..._atlas-MASSP20_dseg.nii.gz` + `.tsv` | MASSP subcortical atlas: 63 labelled structures including STN, GPi, GPe, red nucleus, substantia nigra, thalamus, and the anterior and posterior commissures | Brings DBS targets onto the patient via the MNI warp (`stx-atlas`) | Bazin et al. 2020, *eLife* 9:e59430 ("Multi-contrast anatomical subcortical structures parcellation"), via [TemplateFlow](https://www.templateflow.org). Openly published, but **check the original licence before redistributing derived files** (we only download it, we never commit it). Cite the paper if you publish. |
| `openneuro/ds000001_sub-01_T1w.nii.gz` | Research T1 MRI (NIfTI, RAS storage) | A "real-world" NIfTI with different orientation | [OpenNeuro ds000001](https://openneuro.org/datasets/ds000001), CC0 |

## PET example (optional, ~175 MB, not fetched by the script)

A dynamic PET scan and a T1 MRI of the same person, used to develop `stx-pet`
(see [docs/pet.md](../docs/pet.md)). OpenNeuro
[ds004230](https://openneuro.org/datasets/ds004230), "First-in-human
evaluation of [11C]PS13", CC0. 33 frames over 2 hours, BIDS 4D NIfTI with a
`_pet.json` sidecar (no body weight, so pass `--weight-kg` for SUV).

```bash
B=https://s3.amazonaws.com/openneuro.org/ds004230/sub-PS11/ses-baseline
mkdir -p data/pet && cd data/pet
curl -fLO $B/pet/sub-PS11_ses-baseline_pet.nii.gz   # sha256 bbdc15f0...0790764
curl -fLO $B/pet/sub-PS11_ses-baseline_pet.json
curl -fLO $B/anat/sub-PS11_ses-baseline_T1w.nii.gz  # sha256 90971b44...082d
```

## Where to find more MRI, CT and PET data

Always read each dataset's own licence and data use terms before you
download, and again before you share anything derived from it.

| Source | What | Format | Access |
|---|---|---|---|
| [OpenNeuro](https://openneuro.org) | Thousands of MRI datasets; [PET datasets](https://openneuro.org/search/modality/pet) such as ds004230 ([11C]PS13), ds002898 (Monash rsPET-MR, FDG with simultaneous MRI), ds001705 (NRM2018 PET grand challenge) | BIDS NIfTI (PET as 4D + `_pet.json`) | Open, CC0. Files are also on S3 at `s3.amazonaws.com/openneuro.org/<dataset>/...` |
| [3D Slicer sample data](https://github.com/Slicer/SlicerTestingData) | The CT + MR set this repo uses | NRRD | Open |
| [IXI](https://brain-development.org/ixi-dataset/) | ~600 healthy adults: T1, T2, PD, MR angiography, DTI | NIfTI | Open, CC BY-SA 3.0 |
| [The Cancer Imaging Archive (TCIA)](https://www.cancerimagingarchive.net) | Head CT, MRI and PET as clinical DICOM, mostly from cancer studies (e.g. ACRIN-FMISO-Brain has brain PET + MRI) | DICOM, with all the vendor tags `stx-pet` reads | Free download with the NBIA Data Retriever; the licence differs per collection (many CC BY, some restricted) |
| [CQ500](https://www.v7labs.com/open-datasets/cq500) | 491 head CTs with radiologist reads (bleeds, fractures) | DICOM | Free, non-commercial licence |
| [OASIS-3](https://sites.wustl.edu/oasisbrains/) | Over 1,000 people, MRI plus amyloid PET (PIB, AV45) and FDG | NIfTI/BIDS | Free after a data use agreement |
| [ADNI](https://adni.loni.usc.edu) | Alzheimer's cohort: MRI, FDG, amyloid and tau PET | DICOM and NIfTI | Free after an application; no redistribution |
| [Public-nEUro](https://public-neuro.github.io) | European PET (and MRI) in BIDS | BIDS | Data use agreement (GDPR) |

For learning, OpenNeuro is the easiest: no sign-up, BIDS sidecars with
everything `stx-pet` needs except body weight. For realistic DICOM headers
(the format a hospital scanner produces), use TCIA.

## Data we plan to add later

- **DISTAL** (Ewert et al. 2018, distributed with Lead-DBS) has finer STN
  subdivisions (motor, associative, limbic). It's worth adding as an option
  once its licence terms are checked.
- **Vessel imaging** (step 3): an open MR angiography set such as the IXI
  dataset's MRA scans (CC BY-SA 3.0).

## Not for clinical use

These images are for research and learning. Nothing produced by stereotaxis
from them (or from any other data) is fit for diagnosis or surgical planning.
