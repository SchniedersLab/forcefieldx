#!/usr/bin/env bash
# Export every pinned MACE checkpoint in both precision profiles (mixed, f64): 4 models x 2 = 8 artifacts.
# The FFX interface is float64 for both profiles; "mixed" runs the network in float32.
#
# Every combination is attempted even if an earlier one fails; a summary is printed and the exit
# status is nonzero if any combination failed. Existing artifacts are skipped unless OVERWRITE=1.
# Checkpoints (.model) are read from CHECKPOINT_DIR and outputs go to OUTDIR (both default to this
# directory). Run in the mace-djl environment.
set -uo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
outdir="${OUTDIR:-$PWD}"
checkpoint_dir="${CHECKPOINT_DIR:-$PWD}"

# checkpoint:output-base (must match default_output_path in mace_convert.py)
models=(
  "MACE-OFF23_medium.model:MACE-OFF23_medium"
  "MACE-OFF23_large.model:MACE-OFF23_large"
  "MACE-OFF24_medium.model:MACE-OFF24_medium"
  "mace_agnesi_medium.model:MACE-MP_medium"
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
    checkpoint="${entry%%:*}"
    base="${entry##*:}"
    output="$outdir/${base}_$(suffix_for "$precision").pt"
    label="$checkpoint/$precision -> $output"
    if [[ -e "$output" && "${OVERWRITE:-0}" != "1" ]]; then
      summary+=("SKIPPED (exists; OVERWRITE=1 to replace)  $label")
      continue
    fi
    echo "=== Exporting $label"
    if python mace_convert.py "$checkpoint_dir/$checkpoint" "$output" --precision "$precision" ${force[@]+"${force[@]}"}; then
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
