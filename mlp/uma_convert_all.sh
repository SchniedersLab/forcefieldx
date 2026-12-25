#!/usr/bin/env bash
# Export both UMA checkpoints in both precision profiles (mixed, f64): 2 models x 2 = 4 artifacts.
# The FFX interface is float64 for both profiles; "mixed" runs the network in float32. Each export
# fixes one UMA task (omc for uma-s-1p2p1, omol for uma-s-1p2p1-ft-d4rev) and a neutral system.
#
# Every combination is attempted even if an earlier one fails; a summary is printed and the exit
# status is nonzero if any combination failed. Existing artifacts are skipped unless OVERWRITE=1.
# Outputs go to OUTDIR (default: this directory). Run in the uma-djl environment.
set -uo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
outdir="${OUTDIR:-$PWD}"

# model:task:output-base (must match default_output_path in uma_convert.py)
models=(
  "uma-s-1p2p1:omc:UMA-S-OMC-1p2p1"
  "uma-s-1p2p1-ft-d4rev:omol:UMA-S-OMOL-1p2p1-ft-d4rev"
)
suffix_for() {
  case "$1" in
    mixed) echo "mixed" ;;
    f64) echo "f64" ;;
  esac
}

force=()
if [[ "${OVERWRITE:-0}" == "1" ]]; then
  force=(--force)
fi

summary=()
failures=0
for precision in mixed f64; do
  for entry in "${models[@]}"; do
    IFS=: read -r model task base <<< "$entry"
    output="$outdir/${base}_$(suffix_for "$precision").pt"
    label="$model/$task/$precision -> $output"
    if [[ -e "$output" && "${OVERWRITE:-0}" != "1" ]]; then
      summary+=("SKIPPED (exists; OVERWRITE=1 to replace)  $label")
      continue
    fi
    echo "=== Exporting $label"
    if python uma_convert.py "$model" "$output" --task "$task" --precision "$precision" ${force[@]+"${force[@]}"}; then
      summary+=("OK       $label")
    else
      summary+=("FAILED   $label")
      failures=$((failures + 1))
    fi
  done
done

echo
echo "=== Summary"
printf '%s\n' "${summary[@]}"
exit $((failures > 0))
