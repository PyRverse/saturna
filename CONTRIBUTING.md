# Contributing

Install with `python -m pip install -e ".[dev]"`, then run pytest, Ruff, the
parity report, the real-data benchmark (`benchmarks/pasilla/compare.py`), the
example and a build. Keep archived real-data reports unchanged. When a numerical
or gate change alters the real-data report, add a new dated report under
reports/validated/ and update docs/realdata.md in the same change. Changes to numerical behavior need a
meaningful regression case and an explicit support/provenance update. Preserve
input order and reject unsupported statistical settings; do not silently fall
back to another method. Review fixture changes against the R generator.

Keep runtime Python code independent of R. New upstream adaptations must retain
source revisions and compatible licenses. In particular, do not translate
locfdr's GPL-2-only routines into this GPL-3.0-or-later distribution.

## Check installed distributions

From a clean Git checkout with development dependencies installed, run
`python -m build` and then `bash scripts/check_distributions.sh`. Use an empty
`dist/` for the build and a temporary directory outside the repository.
The check compares the source archive with the Git file list, so stage any
new intended source files first. Review that list for private inputs before
building. The wheel should contain only package files, metadata and notices.

The script installs each archive into a separate temporary environment and
checks the bulk example against the committed R results. CI records the
installed version, import location and comparison count in the job log.
To repeat the minimum dependency check on Python 3.11, run
`bash scripts/check_distributions.sh numpy==1.26.0 scipy==1.12.0 pandas==2.1.0`.
