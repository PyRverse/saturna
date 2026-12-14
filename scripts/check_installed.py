"""Run the bulk example in an isolated interpreter outside the checkout."""

import json
import sysconfig
import tomllib
from importlib.metadata import version
from pathlib import Path

import pandas as pd
from numpy.testing import assert_allclose

import saturna

root = Path(__file__).resolve().parents[1]
module = Path(saturna.__file__).resolve()
site = Path(sysconfig.get_path("purelib")).resolve()
if (
    Path.cwd().is_relative_to(root)
    or module.is_relative_to(root)
    or not module.is_relative_to(site)
):
    raise RuntimeError(f"Expected an external install, loaded {module}")
expected = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
if not saturna.__version__ == version("saturna") == expected:
    raise RuntimeError("Package and distribution versions must match pyproject.toml")

data = root / "datasets/empirical"
counts = pd.read_csv(data / "counts.csv", index_col="transcript_id")
genes = counts.pop("gene_id")
design = pd.read_csv(data / "design.csv", index_col="sample_id")
result = saturna.test_dtu(saturna.fit_dtu(counts, genes, design), [0, 1])
reference = json.loads((root / "reference/outputs/empirical.json").read_text())
if list(result.index) != reference["transcript_ids"]:
    raise ValueError("Unexpected transcript order")
assert_allclose(result.pvalue, reference["result"]["pval"], rtol=2e-8, atol=2e-10)
assert_allclose(result.empirical_fdr, reference["result"]["empirical_FDR"], rtol=3e-6, atol=3e-8)
print(f"Saturna {expected} at {module} passed {len(result)} transcript comparisons")
