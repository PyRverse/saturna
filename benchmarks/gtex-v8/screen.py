"""Apply the frozen regular-only GTEx screen before either empirical fit."""

import hashlib
import json
import platform
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm

import saturna
from saturna import test_dtu


def fit_dtu(*inputs):
    """Stop at the first failing model, as 0.1.0rc2 did when this protocol was fixed."""
    return saturna.fit_dtu(*inputs, on_failure="raise")


def inputs(work):
    for name, digest in (
        ("counts.csv", "84257317ae2752ba75a112fc909fbf989f5617b8878430dfd7c0db7de336ee2c"),
        ("design.csv", "fe7a3a82581ff81a30571017f1ab0d8dea3781d1e53f7b635de6ff33b3a2bc87"),
    ):
        if hashlib.sha256((work / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected input: {name}")
    counts = pd.read_csv(work / "counts.csv", index_col=0, dtype=str)
    genes = counts.pop("gene_id")
    counts = counts.astype(float)
    digest = hashlib.sha256(counts.to_numpy(dtype="<f8").tobytes()).hexdigest()
    if digest != "5721079f213edc132ed30296640b79e8a5b17fc2b57102db6ccb53939e6fe61f":
        raise ValueError("Counts differ from the verified R doubles")
    design = pd.read_csv(work / "design.csv", index_col=0).astype(float)
    return counts, genes, design


def screen(p, t):
    z = np.sign(t) * norm.ppf(p / 2)
    central = z[np.isfinite(z) & (np.abs(z) < 10)]
    scale = (
        float(np.diff(np.quantile(central, [0.25, 0.75]))[0] / (2 * norm.ppf(0.75)))
        if central.size
        else None
    )
    return {
        "central": int(central.size),
        "scale": scale,
        "passed": bool(central.size >= 500 and 0 < scale < 1.3),
    }


def main(work, out):
    out.mkdir(parents=True, exist_ok=True)
    counts, genes, design = inputs(work)
    summary = dict(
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
            regular = test_dtu(fitted, [0, 1], empirical=False)
        except ValueError as exc:
            from benchmarks.gse172421.compare import rejected_models

            summary.update(error=str(exc), rejected=rejected_models(counts, genes, design))
        else:
            regular = regular.drop(columns=["empirical_pvalue", "empirical_fdr", "status"])
            regular["intercept"] = fitted.coefficients[:, 0]
            regular["dispersion"] = fitted.dispersion
            values = regular.drop(columns="gene_id").to_numpy()
            bad = (
                ~np.isfinite(values).all(axis=1)
                | (np.abs(fitted.coefficients) > 30).any(axis=1)
                | (fitted.dispersion > 1e6)
            )
            summary.update(screen(regular.pvalue.to_numpy(), regular.statistic.to_numpy()))
            summary["flagged"] = regular.index[bad].tolist()
            summary["passed"] &= bool(
                not bad.any()
                and regular.index.equals(counts.index)
                and regular.gene_id.equals(genes)
            )
            path = out / "regular.csv"
            regular.to_csv(path, float_format="%.17g")
            summary["regular_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    summary["warnings"] = [str(w.message) for w in caught]
    (out / "screen.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    return 0 if summary["passed"] else 1


if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
