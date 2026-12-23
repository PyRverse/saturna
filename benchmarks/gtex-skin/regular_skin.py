"""Apply the frozen GTEx skin stop rule and archive the full regular family."""

import argparse
import hashlib
import json
import platform
import runpy
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

import saturna
from saturna import test_dtu

HERE = Path(__file__).resolve().parent
screen = runpy.run_path(str(HERE.parent / "gtex-v8/screen.py"))["screen"]


def fit_dtu(*inputs):
    """Stop at the first failing model, as 0.1.0rc2 did when this protocol was fixed."""
    return saturna.fit_dtu(*inputs, on_failure="raise")


def read_inputs(work):
    expected = json.loads((HERE / "hashes.json").read_text())
    for filename in ("counts.csv", "design.csv", "excluded.csv"):
        if hashlib.sha256((work / filename).read_bytes()).hexdigest() != expected[filename]:
            raise ValueError(f"Unexpected input: {filename}")
    counts = pd.read_csv(work / "counts.csv", index_col=0, dtype=str)
    genes = counts.pop("gene_id")
    counts = counts.astype(float)
    digest = hashlib.sha256(counts.to_numpy(dtype="<f8").tobytes()).hexdigest()
    if digest != expected["binary64"]:
        raise ValueError("Count values differ from the R input check")
    design = pd.read_csv(work / "design.csv", index_col=0).astype(float)
    return counts, genes, design


def check_regular(result, fitted, counts, genes):
    regular = result.drop(columns=["empirical_pvalue", "empirical_fdr", "status"],
                          errors="ignore")
    regular["coef_intercept"] = fitted.coefficients[:, 0]
    regular["coef_lower_leg"] = fitted.coefficients[:, 1]
    regular["dispersion"] = fitted.dispersion
    regular["residual_df"] = fitted.residual_df
    regular["variance_posterior"] = fitted.variance_posterior
    if not regular.index.equals(counts.index) or not regular.gene_id.equals(genes):
        raise ValueError("Different or reordered transcript or gene IDs")
    bad = (
        ~np.isfinite(regular.drop(columns="gene_id").to_numpy()).all(axis=1)
        | (np.abs(fitted.coefficients) > 30).any(axis=1)
        | (fitted.dispersion > 1e6)
    )
    report = screen(regular.pvalue.to_numpy(), regular.statistic.to_numpy())
    report["flagged"] = regular.index[bad].tolist()
    report["passed"] = report["passed"] and not bool(bad.any())
    report["regular_calls"] = int((regular.fdr < 0.05).sum())
    return regular, report


def run(work, out):
    counts, genes, design = read_inputs(work)
    out.mkdir(parents=True, exist_ok=True)
    report = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        pandas=pd.__version__,
        transcripts=len(counts),
        genes=genes.nunique(),
        passed=False,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            fitted = fit_dtu(counts, genes, design)
            result = test_dtu(fitted, [0, 1], empirical=False)
            regular, summary = check_regular(result, fitted, counts, genes)
        except ValueError as exc:
            diagnose = runpy.run_path(str(HERE.parent / "gse172421/compare.py"))["rejected_models"]
            report.update(error=str(exc), rejected=diagnose(counts, genes, design))
        else:
            report.update(summary)
            path = out / "regular.csv"
            regular.to_csv(path, float_format="%.17g")
            report["regular_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    report["warnings"] = [str(w.message) for w in caught]
    (out / "screen.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(run(args.input, args.output))
