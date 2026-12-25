#!/usr/bin/env bash
# Export every AIMNet2 model in every precision profile:
#   aimnet2 / aimnet2-2025  x  mixed / f64   ->  4 TorchScript artifacts.
#
# Every combination is attempted even if an earlier one fails (the previous version aborted on the
# first error, which silently dropped the remaining profiles). A summary is printed and the exit
# status is nonzero if any combination failed.
#
# Existing artifacts are skipped unless OVERWRITE=1. Outputs go to OUTDIR (default: this directory).
set -uo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
outdir="${OUTDIR:-$PWD}"

# Must match PRECISION_SUFFIXES / DEFAULT_OUTPUT_NAMES in aimnet2_convert.py.
output_name() {
  local model="$1" precision="$2" base suffix
  case "$model" in
    aimnet2) base="AIMNet2" ;;
    aimnet2-2025) base="AIMNet2-2025" ;;
  esac
  case "$precision" in
    mixed) suffix="mixed" ;;
    f64) suffix="f64" ;;
  esac
  echo "${base}_${suffix}.pt"
}

force=()
if [[ "${OVERWRITE:-0}" == "1" ]]; then
  force=(--force)
fi

summary=()
failures=0
for precision in mixed f64; do
  for model in aimnet2 aimnet2-2025; do
    output="$outdir/$(output_name "$model" "$precision")"
    label="$model/$precision -> $output"
    if [[ -e "$output" && "${OVERWRITE:-0}" != "1" ]]; then
      summary+=("SKIPPED (exists; OVERWRITE=1 to replace)  $label")
      continue
    fi
    echo "=== Exporting $label"
    if python aimnet2_convert.py --model "$model" --precision "$precision" \
        --output "$output" ${force[@]+"${force[@]}"}; then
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
