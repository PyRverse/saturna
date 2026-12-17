"""Regenerate the genuine satuRn reference for GSE172421 and its manifest.

The input directory must hold counts.RDS, targets.txt and chm13.gff3 as
described in README.md. This script runs, in order and with Rscript --vanilla:
check.R (the merged protocol checker, which writes counts.csv and design.csv),
excluded.R and satuRn.R. It then writes reference/ and manifest.json. The
downloaded and derived inputs stay outside the checkout; only their SHA-256
digests are recorded.
"""

import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RAW = {  # Frozen in check.R; verified there before any data are read.
    "counts.RDS": "2f853dde6d80c34f158a84e4cb51089e026c868c6bb3db0ad0dc9db084be68d1",
    "targets.txt": "fc55eaecf51b503a7533ead2d0ed4fabfeba08bdf4b1a77955472bc7fb258915",
    "chm13.gff3": "208916f524867f125d5372d57481dc0845f0a74fce9c1f39a0a5f8ea02732d98",
}
DERIVED = ("counts.csv", "design.csv")
COMMITTED = ["check.R", "excluded.R", "satuRn.R", "reference.py",
             "posthoc-genes.txt", "reference/results.csv.gz", "reference/excluded.csv",
             "reference/runtime.json", "reference/posthoc.csv.gz", "reference/posthoc.json",
             "reference/rscript.log"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_gzip(source: Path, target: Path) -> None:
    """Compress without a file name or timestamp so reruns give identical bytes."""
    with source.open("rb") as raw, target.open("wb") as handle:
        with gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0,
                           compresslevel=9) as compressed:
            shutil.copyfileobj(raw, compressed)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="directory with the three downloaded inputs")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--r-library", action="append", default=[])
    args = parser.parse_args()
    data = args.input.resolve()
    for name, digest in RAW.items():
        if sha256(data / name) != digest:
            raise RuntimeError(f"Invalid SHA-256 for {name}")
    env = os.environ.copy()
    if args.r_library:
        env["R_LIBS"] = os.pathsep.join(args.r_library)
    env["LC_ALL"] = "C"
    log = []
    with tempfile.TemporaryDirectory() as scratch:
        scratch = Path(scratch)
        steps = [
            ["benchmarks/gse172421/check.R", str(data)],
            ["benchmarks/gse172421/excluded.R", str(data), str(scratch / "excluded.csv")],
            ["benchmarks/gse172421/satuRn.R", str(data), str(scratch)],
            # Post hoc sensitivity after Saturna rejected two genes; not the protocol run.
            ["benchmarks/gse172421/satuRn.R", str(data), str(scratch), "posthoc",
             str(HERE / "posthoc-genes.txt")],
        ]
        for step in steps:
            run = subprocess.run([args.rscript, "--vanilla", *step], cwd=ROOT, env=env,
                                 check=True, capture_output=True, text=True)
            text = (run.stdout + run.stderr).replace(str(data), "<input>")
            text = text.replace(str(scratch), "<output>")
            text = "\n".join(line.rstrip() for line in text.splitlines()) + "\n"
            shown = " ".join([Path(step[0]).name, *step[3:4]])
            log.append(f"$ Rscript --vanilla {shown}\n{text}")
        out = HERE / "reference"
        out.mkdir(exist_ok=True)
        digests = {}
        for name in ("results", "posthoc"):
            write_gzip(scratch / f"{name}.csv", out / f"{name}.csv.gz")
            digests[f"reference/{name}.csv"] = sha256(scratch / f"{name}.csv")
        for name in ("excluded.csv", "runtime.json", "posthoc.json"):
            (out / name).write_bytes((scratch / name).read_bytes().replace(b"\r\n", b"\n"))
    (HERE / "reference/rscript.log").write_text("\n".join(log), encoding="utf-8", newline="\n")
    runtime = json.loads((HERE / "reference/runtime.json").read_text())
    protocol = subprocess.run(
        ["git", "log", "-1", "--format=%H", "--", "benchmarks/gse172421/check.R"],
        cwd=ROOT, check=True, capture_output=True, text=True).stdout.strip()
    manifest = {
        "schema_version": 1,
        "generator": "Actual Rscript execution of check.R, excluded.R and satuRn.R",
        "protocol": {"files": ["benchmarks/gse172421/README.md",
                               "benchmarks/gse172421/check.R"],
                     "last_commit_of_check_R": protocol},
        "data_origin": "GSE172421 Salmon counts from ChenLaboratory/DTE_DTU_workflow "
                       "e7dab35 and CHM13 draft v2.0 annotation; see README.md",
        "runtime": {"R": runtime["R"], "packages": runtime["packages"]},
        "recipe": [
            "python benchmarks/gse172421/reference.py <input dir> --rscript Rscript",
            "python benchmarks/gse172421/compare.py --input <input dir> "
            "--output reports/latest/gse172421",
        ],
        "external_sha256": {**RAW, **{name: sha256(data / name) for name in DERIVED}},
        "uncompressed_sha256": digests,
        "sha256": {name: sha256(HERE / name) for name in COMMITTED},
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n",
                                        encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
