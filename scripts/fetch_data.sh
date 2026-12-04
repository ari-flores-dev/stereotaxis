#!/usr/bin/env bash
# Download the open datasets stereotaxis is developed against.
# Every file is checked against a SHA-256 so you know you have the exact data
# the code and docs were tested with. Re-running skips files already present.
#
#   scripts/fetch_data.sh            # into ./data
#   scripts/fetch_data.sh /some/dir  # elsewhere
#
# Licences and sources are listed in data/README.md. ~70 MB total.
set -euo pipefail

DEST="${1:-$(cd "$(dirname "$0")/.." && pwd)/data}"
SLICER="https://github.com/Slicer/SlicerTestingData/releases/download/SHA256"
TFLOW="https://templateflow.s3.amazonaws.com/tpl-MNI152NLin2009cAsym"
OPENNEURO="https://s3.amazonaws.com/openneuro.org"

# relative path | sha256 | url
FILES=(
  "slicer/CT-brain.nrrd|6a5b6caccb76576a863beb095e3bfb910c50ca78f4c9bf043aa42f976cfa53d1|$SLICER/6a5b6caccb76576a863beb095e3bfb910c50ca78f4c9bf043aa42f976cfa53d1"
  "slicer/MR-brain-T1.nrrd|2da3f655ed20356ee8cdf32aa0f8f9420385de4b6e407d28e67f9974d7ce1593|$SLICER/2da3f655ed20356ee8cdf32aa0f8f9420385de4b6e407d28e67f9974d7ce1593"
  "slicer/MR-brain-T2.nrrd|fa1fe5910a69182f2b03c0150d8151ac6c75df986449fb5a6c5ae67141e0f5e7|$SLICER/fa1fe5910a69182f2b03c0150d8151ac6c75df986449fb5a6c5ae67141e0f5e7"
  "slicer/MR-head.nrrd|cc211f0dfd9a05ca3841ce1141b292898b2dd2d3f08286affadf823a7e58df93|$SLICER/cc211f0dfd9a05ca3841ce1141b292898b2dd2d3f08286affadf823a7e58df93"
  "mni/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz|1f27aabea9f7183dc0c69dafa71e1787b921ca778d655d9c1bf302b273d5627a|$TFLOW/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz"
  "mni/tpl-MNI152NLin2009cAsym_res-01_desc-brain_mask.nii.gz|e40bb1816736504d4c25abc243c1c8503df1d308f64c048318aa4b829e09a7ae|$TFLOW/tpl-MNI152NLin2009cAsym_res-01_desc-brain_mask.nii.gz"
  "mni/tpl-MNI152NLin2009cAsym_res-01_desc-head_mask.nii.gz|6cb777105a509891f5878fbaa0512d8a948eecbece375c08414fec966cffdaa2|$TFLOW/tpl-MNI152NLin2009cAsym_res-01_desc-head_mask.nii.gz"
  "atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.nii.gz|7f03825c16ce488900c4af3287daf59a448474e56742191d74036a96be97c112|$TFLOW/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.nii.gz"
  "atlas/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv|bedfe29cd1afd171aeffa9c87e8c87f5fbae51fa67f180018cb5baa319c7930c|$TFLOW/tpl-MNI152NLin2009cAsym_res-01_atlas-MASSP20_dseg.tsv"
  "openneuro/ds000001_sub-01_T1w.nii.gz|bdb7022ae229c5b8edd16425928c9243c562f84082b9b8e6f97cdba8b9354a98|$OPENNEURO/ds000001/sub-01/anat/sub-01_T1w.nii.gz"
)

if command -v sha256sum >/dev/null; then SHA="sha256sum"; else SHA="shasum -a 256"; fi

fail=0
for entry in "${FILES[@]}"; do
  IFS='|' read -r rel sum url <<<"$entry"
  out="$DEST/$rel"
  mkdir -p "$(dirname "$out")"
  if [[ -f "$out" ]] && [[ "$($SHA "$out" | cut -d' ' -f1)" == "$sum" ]]; then
    echo "ok        $rel"
    continue
  fi
  echo "download  $rel"
  if ! curl -fL --retry 3 --progress-bar -o "$out.part" "$url"; then
    echo "FAILED    $rel  ($url)" >&2
    rm -f "$out.part"; fail=1; continue
  fi
  got="$($SHA "$out.part" | cut -d' ' -f1)"
  if [[ "$got" != "$sum" ]]; then
    echo "CHECKSUM  $rel  expected $sum, got $got" >&2
    rm -f "$out.part"; fail=1; continue
  fi
  mv "$out.part" "$out"
done

if [[ $fail -ne 0 ]]; then
  echo "Some downloads failed; re-run to retry." >&2
  exit 1
fi
echo "All data in $DEST"
