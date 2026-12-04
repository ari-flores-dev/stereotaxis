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

## Data we plan to add later

- **DISTAL** (Ewert et al. 2018, distributed with Lead-DBS) has finer STN
  subdivisions (motor, associative, limbic). It's worth adding as an option
  once its licence terms are checked.
- **Vessel imaging** (step 3): an open MR angiography set such as the IXI
  dataset's MRA scans (CC BY-SA 3.0).

## Not for clinical use

These images are for research and learning. Nothing produced by stereotaxis
from them (or from any other data) is fit for diagnosis or surgical planning.
