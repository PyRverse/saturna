"""Record SHA-256 hashes of the scripts, inputs and R outputs in this folder."""

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    paths = [*HERE.glob("*.R"), *HERE.glob("make_inputs.py"),
             *HERE.glob("inputs/*"), *HERE.glob("outputs/*")]
    runtime = json.loads((HERE / "outputs/runtime.json").read_text())
    manifest = {
        "generator": "Actual Rscript execution of reference/filter/generate.R",
        "data_origin": "Synthetic counts from make_inputs.py; benchmarks/pasilla/inputs",
        "runtime": {key: runtime[key] for key in ("R", "packages")},
        "sha256": {path.relative_to(HERE).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                   for path in sorted(paths)},
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                        encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
