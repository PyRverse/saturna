#!/usr/bin/env bash
# Repeat the R references with Bioconductor 3.24 in a copy of the repository; see README.md.
# Usage: bash benchmarks/bioc-3.24/run.sh <new folder> <gse172421> <gtex-sequence> <tx2gene.csv>
set -euo pipefail
work=$(realpath -m "$1"); gse=$(realpath "$2"); gtex=$(realpath "$3"); tx2gene=$(realpath "$4")
mkdir -p "$work"
git archive --prefix=tree/ HEAD | tar -x -C "$work"
cache=benchmarks/pasilla/.cache
python benchmarks/pasilla/prepare.py  # downloads the pasilla counts if needed
mkdir -p "$work/tree/$cache"
cp "$cache/counts.txt" "$cache/metadata.txt" "$work/tree/$cache/"
cd "$work/tree"
grep -rlE '"(1\.20\.0|3\.68\.4|4\.10\.7)"' reference benchmarks tests --include=*.R --include=*.py |
    xargs sed -i -e 's/"1\.20\.0"/"1.22.0"/' -e 's/"3\.68\.4"/"4.0.1"/' -e 's/"4\.10\.7"/"5.0.1"/'
export LC_ALL=C
python reference/generate.py
for part in status design filter; do
    Rscript --vanilla "reference/$part/generate.R"
    python "reference/$part/manifest.py"
done
python benchmarks/pasilla/reference.py
rm benchmarks/gse172421/reference/results.csv.gz
Rscript --vanilla benchmarks/gse172421/satuRn.R "$gse" benchmarks/gse172421/reference
Rscript --vanilla benchmarks/gtex-sequence/satuRn.R "$gtex" heart benchmarks/gtex-sequence/archive/heart
gzip -nf benchmarks/gtex-sequence/archive/heart/results.csv
Rscript --vanilla benchmarks/vignette/reference.R "$tx2gene" "$work/vignette"
Rscript --vanilla benchmarks/filter/filter.R "$work/filter" \
    "$gse" "$gtex/heart" "$gtex/esophagus" "$gtex/muscle-heart"

# Saturna against the new output. A failed comparison must not stop the others.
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
