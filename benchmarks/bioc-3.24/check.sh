#!/usr/bin/env bash
# Compare Saturna with the output of run.sh; see README.md. Needs the formula and plot extras.
# Usage: bash benchmarks/bioc-3.24/check.sh <folder of run.sh> <gse172421> <gtex-sequence>
set -euo pipefail
work=$(realpath "$1"); gse=$(realpath "$2"); gtex=$(realpath "$3")
cd "$work/tree"
# A failed comparison must not stop the others.
export PYTHONPATH=$PWD/src
out=$work/reports
mkdir -p "$out"
check() { name=$1; shift; if "$@" > "$out/$name.log" 2>&1; then echo 0; else echo $?; fi > "$out/$name.exit"; }
check tests python -m pytest -q tests/test_reference.py tests/test_status_reference.py \
    tests/test_design_reference.py tests/test_filter.py
check parity python scripts/parity_report.py --output "$out"
check pasilla-filtered python benchmarks/pasilla/compare.py --output "$out/pasilla-filtered"
check pasilla python benchmarks/unfiltered/compare.py pasilla --output "$out"
check gse172421 python benchmarks/unfiltered/compare.py gse172421 --input "$gse" --output "$out"
check vignette python benchmarks/vignette/compare.py "$work/vignette" --output "$out/vignette.json"
check filter python benchmarks/filter/compare.py "$work/filter" \
    "$gse" "$gtex/heart" "$gtex/esophagus" "$gtex/muscle-heart" --output "$out/filter.json"
check heart env PYTHONPATH="$PWD:$PWD/src" python benchmarks/gtex-sequence/compare_sequence.py \
    --input "$gtex" --candidate heart --output "$out/heart"
tail -n 1 "$out"/*.exit
