"""Compare Saturna with the committed satuRn reference on GSE172421.

Criteria, tolerances and the empirical coverage rule are those frozen in
README.md before either tool was fitted. There is no regression gate and no
replacement criterion: the exit status is 0 only if every protocol criterion
passes. Empirical coverage is reported separately and does not change the
exit status. The counts are not committed; pass the directory written by
check.R with --input. Its counts.csv and design.csv must match manifest.json.

If Saturna rejects any transcript model, the protocol comparison fails and
the failing models are listed. A separate post hoc sensitivity comparison,
chosen after that failure, removes the genes in posthoc-genes.txt from both
tools and applies the same tolerances. It never changes the exit status.
"""

import argparse
import gzip
import hashlib
import io
import json
import platform
import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import false_discovery_control

import saturna
from saturna import test_dtu
from saturna._empirical import EmpiricalNull, empirical_pvalues
from saturna._glm import ModelFitError

HERE = Path(__file__).resolve().parent
# The scalar fit of 0.1.0rc2, used to list every model that release rejects.
fit_quasibinomial = runpy.run_path(
    str(HERE.parents[1] / "tests/scalar_glm.py"))["fit_quasibinomial"]
REGULAR_TOLERANCE = {"rtol": 2e-8, "atol": 2e-10}
EMPIRICAL_TOLERANCE = {"rtol": 3e-6, "atol": 3e-8}
NULL_PARAMETER_TOLERANCE = 1e-5
BH_CONSISTENCY = 1e-12
FDR_THRESHOLD = 0.05
COVERAGE_BELOW = (0.045, 0.05)  # half-open: [0.045, 0.05)
COVERAGE_ABOVE = (0.05, 0.055)  # closed: [0.05, 0.055]
CONTRAST = [0, 1]
QUANTITIES = {  # Saturna column: (satuRn column, tolerance)
    "coef_intercept": ("coef_intercept", REGULAR_TOLERANCE),
    "coef_HCC827": ("coef_HCC827", REGULAR_TOLERANCE),
    "dispersion": ("dispersion", REGULAR_TOLERANCE),
    "residual_df": ("residual_df", REGULAR_TOLERANCE),
    "variance_posterior": ("variance_posterior", REGULAR_TOLERANCE),
    "estimate": ("estimates", REGULAR_TOLERANCE),
    "standard_error": ("se", REGULAR_TOLERANCE),
    "df": ("df", REGULAR_TOLERANCE),
    "statistic": ("t", REGULAR_TOLERANCE),
    "pvalue": ("pval", REGULAR_TOLERANCE),
    "fdr": ("regular_FDR", REGULAR_TOLERANCE),
    "empirical_pvalue": ("empirical_pval", EMPIRICAL_TOLERANCE),
    "empirical_fdr": ("empirical_FDR", EMPIRICAL_TOLERANCE),
}
FAMILIES = {"regular": ("fdr", "regular_FDR"), "empirical": ("empirical_fdr", "empirical_FDR")}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifest(input_dir: Path | None = None) -> tuple[dict, str]:
    path = HERE / "manifest.json"
    manifest = json.loads(path.read_text())
    for name, digest in manifest["sha256"].items():
        if sha256(HERE / name) != digest:
            raise RuntimeError(f"Benchmark provenance mismatch: {name}")
    for name in ("results", "posthoc"):
        if sha256_text(load_reference_text(name)) != manifest["uncompressed_sha256"][
                f"reference/{name}.csv"]:
            raise RuntimeError(f"Benchmark provenance mismatch: reference/{name}.csv")
    if input_dir is not None:
        for name in ("counts.csv", "design.csv"):
            if sha256(input_dir / name) != manifest["external_sha256"][name]:
                raise RuntimeError(f"Input does not match the manifest: {name}")
    return manifest, sha256(path)


def sha256_text(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_reference_text(name: str = "results") -> bytes:
    with gzip.open(HERE / f"reference/{name}.csv.gz", "rb") as handle:
        return handle.read()


def load_reference(name: str = "results") -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(load_reference_text(name)), index_col="transcript_id",
                       na_values=["NA"], keep_default_na=False)


def posthoc_genes() -> list[str]:
    return (HERE / "posthoc-genes.txt").read_text().split()


def load_inputs(input_dir: Path):
    counts = pd.read_csv(input_dir / "counts.csv", index_col="transcript_id")
    genes = counts.pop("gene_id")
    design = pd.read_csv(input_dir / "design.csv", index_col="sample_id").astype(float)
    return counts, genes, design


def fit_dtu(*inputs):
    """Stop at the first failing model, as 0.1.0rc2 did when this protocol was fixed."""
    return saturna.fit_dtu(*inputs, on_failure="raise")


def run_saturna(counts, genes, design) -> pd.DataFrame:
    fitted = fit_dtu(counts, genes, design)
    result = test_dtu(fitted, CONTRAST, empirical=True)
    for j, name in enumerate(fitted.coefficient_names):
        result[f"coef_{name}"] = fitted.coefficients[:, j]
    result["dispersion"] = fitted.dispersion
    result["residual_df"] = fitted.residual_df
    result["variance_posterior"] = fitted.variance_posterior
    result.attrs["moderation_prior"] = {"df": float(fitted.moderation.prior_df),
                                        "variance": float(fitted.moderation.prior_variance)}
    result.attrs["iterations"] = {"max": int(fitted.iterations.max()),
                                  "median": float(np.median(fitted.iterations))}
    return result


def rejected_models(counts, genes, design) -> list[dict]:
    """List every transcript whose model Saturna rejects (diagnostic only).

    Mirrors fit_dtu's per-gene sample filter and per-transcript fit so that
    all failures are found, not only the first one fit_dtu raises.
    """
    values, matrix = counts.to_numpy(float), design.to_numpy(float)
    failures = []
    for gene, rows in genes.groupby(genes, sort=False).indices.items():
        totals = values[rows].sum(axis=0)
        keep = totals > 0
        for row in rows:
            try:
                model = fit_quasibinomial(values[row, keep] + 1,
                                          totals[keep] - values[row, keep] + 1, matrix[keep])
                error = "zero dispersion" if model.dispersion <= 1e-12 else None
            except ModelFitError as caught:
                error = str(caught)
            if error:
                failures.append({"transcript_id": str(counts.index[row]),
                                 "gene_id": str(gene), "error": error})
    return failures


def _close(actual, expected, tolerance) -> np.ndarray:
    return np.isclose(actual, expected, equal_nan=False, **tolerance)


def quantity_metrics(ids, actual, expected, tolerance) -> dict:
    close = _close(actual, expected, tolerance)
    difference = np.abs(actual - expected)
    nonzero = expected != 0
    allowed = tolerance["atol"] + tolerance["rtol"] * np.abs(expected)
    return {
        "elements": int(expected.size), **tolerance, "passed": bool(close.all()),
        "outside_tolerance": int((~close).sum()),
        "max_absolute_error": float(np.nanmax(difference)),
        "max_relative_error": float(np.nanmax(difference[nonzero] / np.abs(expected[nonzero])))
        if nonzero.any() else None,
        "max_error_to_allowed": float(np.nanmax(difference / allowed)),
        "outside_ids": [str(x) for x in ids[~close]],
    }


def decisions(ids, ours, theirs, threshold=FDR_THRESHOLD) -> dict:
    a, b = ours < threshold, theirs < threshold
    return {"saturna": int(a.sum()), "satuRn": int(b.sum()), "both": int((a & b).sum()),
            "saturna_only": [str(x) for x in ids[a & ~b]],
            "satuRn_only": [str(x) for x in ids[~a & b]],
            "identical": bool((a == b).all())}


def nearest(ids, values, threshold=FDR_THRESHOLD, k=3) -> dict:
    """The k adjusted values closest to the threshold on each side, with IDs."""
    def pick(idx, distance):
        chosen = idx[np.argsort(distance[idx], kind="stable")][:k]
        return [{"id": str(ids[i]), "value": float(values[i]),
                 "distance": float(distance[i])} for i in chosen]

    distance = np.abs(values - threshold)
    return {"rejected": pick(np.flatnonzero(values < threshold), distance),
            "not_rejected": pick(np.flatnonzero(values >= threshold), distance)}


def coverage(ids, r_empirical_fdr) -> dict:
    v = r_empirical_fdr
    lower = (v >= COVERAGE_BELOW[0]) & (v < COVERAGE_BELOW[1])
    upper = (v >= COVERAGE_ABOVE[0]) & (v <= COVERAGE_ABOVE[1])
    return {
        "in_[0.045,0.05)": int(lower.sum()), "in_[0.05,0.055]": int(upper.sum()),
        "ids_[0.045,0.05)": [str(x) for x in ids[lower]],
        "ids_[0.05,0.055]": [str(x) for x in ids[upper]],
        "closest_below_0.05": float(FDR_THRESHOLD - v[v < FDR_THRESHOLD].max())
        if (v < FDR_THRESHOLD).any() else None,
        "closest_at_or_above_0.05": float(v[v >= FDR_THRESHOLD].min() - FDR_THRESHOLD)
        if (v >= FDR_THRESHOLD).any() else None,
        "informative": bool(lower.any() and upper.any()),
    }


def evaluate(result: pd.DataFrame, reference: pd.DataFrame, r_runtime: dict,
             *, coefficient="coef_HCC827") -> dict:
    """Apply the frozen protocol criteria to aligned Saturna and satuRn outputs."""
    ids = reference.index.to_numpy()
    same_order = list(result.index) == list(reference.index)
    genes_match = same_order and bool((result["gene_id"].to_numpy()
                                       == reference["gene_id"].to_numpy()).all())
    if not same_order:  # nothing else can be compared row by row
        return {"criteria": {"Identical ordered transcript and gene IDs": False},
                "passed": False}
    quantities_spec = QUANTITIES.copy()
    if coefficient != "coef_HCC827":
        del quantities_spec["coef_HCC827"]
        quantities_spec[coefficient] = (coefficient, REGULAR_TOLERANCE)
    r_columns = [c for c, _ in quantities_spec.values()]
    r_finite = bool(np.isfinite(reference[r_columns].to_numpy(float)).all())
    py_finite = bool(np.isfinite(result[list(quantities_spec)].to_numpy(float)).all())
    quantities = {name: quantity_metrics(ids, result[name].to_numpy(float),
                                         reference[column].to_numpy(float), tolerance)
                  for name, (column, tolerance) in quantities_spec.items()}
    prior_py = result.attrs["moderation_prior"]
    prior = {key: {"saturna": prior_py[key], "satuRn": r_runtime[f"prior_{key}"],
                   "passed": bool(_close(prior_py[key], r_runtime[f"prior_{key}"],
                                         REGULAR_TOLERANCE))}
             for key in ("df", "variance")}
    py_null, r_null = result.attrs["empirical_null"], r_runtime["empirical_null"]
    null = {key: {"saturna": py_null[key], "satuRn": r_null[key],
                  "absolute_difference": abs(py_null[key] - r_null[key])}
            for key in ("location", "scale")}
    null["observations"] = {"saturna": py_null["observations"],
                            "satuRn": r_null["observations"]}
    calls = {kind: decisions(ids, result[ours].to_numpy(float),
                             reference[theirs].to_numpy(float))
             for kind, (ours, theirs) in FAMILIES.items()}
    margins = {kind: {"saturna": nearest(ids, result[ours].to_numpy(float)),
                      "satuRn": nearest(ids, reference[theirs].to_numpy(float))}
               for kind, (ours, theirs) in FAMILIES.items()}

    def bh_consistent(frame, p, q):
        p, q = frame[p].to_numpy(float), frame[q].to_numpy(float)
        return bool(np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all() and np.allclose(
            q, false_discovery_control(p, method="bh"), rtol=BH_CONSISTENCY, atol=0))

    criteria = {
        "Identical ordered transcript and gene IDs": genes_match,
        "Finite fits and no dropped tests": r_finite and py_finite
        and bool((reference["model_type"] == "glm").all()),
    }
    for name, metrics in quantities.items():
        criteria[f"{name} within tolerance"] = metrics["passed"]
    criteria["Prior df and variance within tolerance"] = all(v["passed"] for v in prior.values())
    criteria["Null location and scale differ by less than 1e-5"] = all(
        null[key]["absolute_difference"] < NULL_PARAMETER_TOLERANCE
        for key in ("location", "scale"))
    criteria["BH over all retained transcripts in both tools and families"] = all(
        bh_consistent(frame, p, q) for frame, cols in (
            (result, (("pvalue", "fdr"), ("empirical_pvalue", "empirical_fdr"))),
            (reference, (("pval", "regular_FDR"), ("empirical_pval", "empirical_FDR"))))
        for p, q in cols)
    for kind in FAMILIES:
        criteria[f"Identical {kind} rejection sets at BH < 0.05"] = calls[kind]["identical"]
    replay = empirical_pvalues(reference["pval"], reference["t"],
                               EmpiricalNull(r_null["location"], r_null["scale"], 0))
    diagnostics = {  # Explain any empirical difference; not a criterion.
        "saturna_formula_with_satuRn_null_max_abs_error": float(
            np.max(np.abs(replay - reference["empirical_pval"].to_numpy(float)))),
    }
    return {"passed": all(criteria.values()), "criteria": criteria,
            "quantities": quantities, "prior": prior, "empirical_null": null,
            "calls": calls, "nearest_fdr_to_0.05": margins,
            "coverage": coverage(ids, reference["empirical_FDR"].to_numpy(float)),
            "diagnostics": diagnostics}


def disagreements(report: dict, result: pd.DataFrame, reference: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, (column, tolerance) in QUANTITIES.items():
        for tx in report["quantities"][name]["outside_ids"]:
            ours, theirs = float(result.at[tx, name]), float(reference.at[tx, column])
            rows.append({"transcript_id": tx, "quantity": name, "saturna": ours,
                         "satuRn": theirs, "absolute_error": abs(ours - theirs),
                         "allowed": tolerance["atol"] + tolerance["rtol"] * abs(theirs)})
    for kind, table in report["calls"].items():
        for side in ("saturna_only", "satuRn_only"):
            for tx in table[side]:
                rows.append({"transcript_id": tx, "quantity": f"{kind} decision ({side})",
                             "saturna": float(result.at[tx, FAMILIES[kind][0]]),
                             "satuRn": float(reference.at[tx, FAMILIES[kind][1]]),
                             "absolute_error": np.nan, "allowed": np.nan})
    return pd.DataFrame(rows, columns=["transcript_id", "quantity", "saturna", "satuRn",
                                       "absolute_error", "allowed"])


def _agreement_lines(e: dict) -> list[str]:
    failed = [name for name, ok in e["criteria"].items() if not ok]
    lines = [f"Criteria: **{'PASS' if e['passed'] else 'FAIL'}**"
             + (f" ({len(failed)} of {len(e['criteria'])} failed)" if failed
                else f" ({len(e['criteria'])} of {len(e['criteria'])})"), ""]
    lines += [f"- {name}: {'yes' if ok else 'NO'}" for name, ok in e["criteria"].items()]
    lines += ["", "| Quantity | Pass | Outside | Max abs. error | Max rel. error | "
              "Max error / allowed | rtol | atol |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for name, m in e["quantities"].items():
        relative = m["max_relative_error"]
        relative_text = "n/a" if relative is None else f"{relative:.3g}"
        lines.append(f"| {name} | {m['passed']} | {m['outside_tolerance']} | "
                     f"{m['max_absolute_error']:.3g} | {relative_text} | "
                     f"{m['max_error_to_allowed']:.3g} | {m['rtol']:.0e} | {m['atol']:.0e} |")
    lines += ["", "| Quantity | Saturna | satuRn | Absolute difference |",
              "| --- | ---: | ---: | ---: |"]
    for key, v in e["prior"].items():
        lines.append(f"| prior {key} | {v['saturna']:.12g} | {v['satuRn']:.12g} | "
                     f"{abs(v['saturna'] - v['satuRn']):.3g} |")
    for key in ("location", "scale"):
        v = e["empirical_null"][key]
        lines.append(f"| null {key} | {v['saturna']:.12g} | {v['satuRn']:.12g} | "
                     f"{v['absolute_difference']:.3g} |")
    obs = e["empirical_null"]["observations"]
    replay = e["diagnostics"]["saturna_formula_with_satuRn_null_max_abs_error"]
    lines += [f"| null observations | {obs['saturna']} | {obs['satuRn']} | |", "",
              "Diagnostic, not a criterion: Saturna's empirical-p formula with satuRn's "
              f"fitted null reproduces satuRn's empirical p-values within {replay:.3g} "
              "absolute.", "",
              "| Decisions at BH < 0.05 | Saturna | satuRn | Both | Saturna only | satuRn only |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for kind, c in e["calls"].items():
        lines.append(f"| {kind} | {c['saturna']} | {c['satuRn']} | {c['both']} | "
                     f"{len(c['saturna_only'])} | {len(c['satuRn_only'])} |")
    lines += ["", "| Family | Tool | Side of 0.05 | Transcript | Adjusted value | Distance |",
              "| --- | --- | --- | --- | ---: | ---: |"]
    for kind, tools in e["nearest_fdr_to_0.05"].items():
        for tool, sides in tools.items():
            for side, items in sides.items():
                for item in items:
                    lines.append(f"| {kind} | {tool} | {side} | {item['id']} | "
                                 f"{item['value']:.10g} | {item['distance']:.3g} |")
    return lines + [""]


def _coverage_lines(cov: dict) -> list[str]:
    return [f"- [0.045, 0.05): {cov['in_[0.045,0.05)']} "
            f"({', '.join(cov['ids_[0.045,0.05)']) or 'none'})",
            f"- [0.05, 0.055]: {cov['in_[0.05,0.055]']} "
            f"({', '.join(cov['ids_[0.05,0.055]']) or 'none'})",
            f"- Smallest distance below 0.05: {cov['closest_below_0.05']}; at or above: "
            f"{cov['closest_at_or_above_0.05']}", ""]


def write_markdown(report: dict, path: Path) -> None:
    protocol, posthoc = report["protocol"], report["posthoc"]
    runtime = report["reference_runtime"]
    cov = protocol["coverage"]
    lines = [
        "# Saturna real-data benchmark: GSE172421 H1975 versus HCC827", "",
        f"Protocol criteria: **{'PASS' if report['passed'] else 'FAIL'}**", "",
        f"Empirical coverage: **{'informative' if cov['informative'] else 'UNINFORMATIVE'}** "
        f"({cov['in_[0.045,0.05)']} R empirical BH values in [0.045, 0.05), "
        f"{cov['in_[0.05,0.055]']} in [0.05, 0.055]).", "",
        f"Reference: R {runtime['R']} / satuRn {runtime['packages']['satuRn']} / limma "
        f"{runtime['packages']['limma']} / locfdr {runtime['packages']['locfdr']}. "
        f"{protocol['transcripts']} transcripts in {protocol['genes']} genes, six cultures, "
        "design `~ 0 + intercept + HCC827`, contrast (0, 1).", "",
        "## Protocol comparison", ""]
    if protocol["saturna_error"]:
        lines += [f"Saturna rejected the input: `{protocol['saturna_error']}`. "
                  "No Saturna statistics exist for comparison, so the criterion "
                  "\"Finite fits and no dropped tests\" fails and the protocol fails.", "",
                  "| Transcript | Gene | Saturna error | satuRn HCC827 coefficient | "
                  "satuRn dispersion | satuRn p | satuRn regular BH |",
                  "| --- | --- | --- | ---: | ---: | ---: | ---: |"]
        for item in protocol["rejected_models"]:
            lines.append(f"| {item['transcript_id']} | {item['gene_id']} | {item['error']} | "
                         f"{item['satuRn_coef_HCC827']:.6g} | {item['satuRn_dispersion']:.6g} | "
                         f"{item['satuRn_pval']:.6g} | {item['satuRn_regular_FDR']:.6g} |")
        lines += [""]
    else:
        lines += _agreement_lines(protocol["evaluation"])
    lines += ["satuRn decisions at BH < 0.05: "
              f"{protocol['satuRn_calls']['regular']} regular, "
              f"{protocol['satuRn_calls']['empirical']} empirical.", "",
              "## Empirical coverage (R empirical BH, protocol analysis)", ""]
    lines += _coverage_lines(cov)
    lines += ["## Post hoc sensitivity (not a gate)", "",
              f"Chosen after the protocol run. Genes removed from both tools: "
              f"{', '.join(posthoc['excluded_genes'])}. Both tools were refitted on "
              f"{posthoc['transcripts']} transcripts in {posthoc['genes']} genes with the "
              "same tolerances. This does not replace any protocol criterion.", ""]
    lines += _agreement_lines(posthoc["evaluation"])
    lines += ["Post hoc empirical coverage:", ""] + _coverage_lines(
        posthoc["evaluation"]["coverage"])
    lines += ["Every transcript outside a tolerance or with a different decision is listed "
              "by ID in the JSON report (outside_ids, saturna_only, satuRn_only) and with "
              "values in disagreements-posthoc.csv.", ""]
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def _decision_counts(reference: pd.DataFrame) -> dict:
    return {kind: int((reference[theirs] < FDR_THRESHOLD).sum())
            for kind, (_, theirs) in FAMILIES.items()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True,
                        help="directory with counts.csv and design.csv from check.R")
    parser.add_argument("--output", type=Path, default=Path("reports/latest/gse172421"))
    args = parser.parse_args()
    manifest, manifest_hash = verify_manifest(args.input)
    runtime = json.loads((HERE / "reference/runtime.json").read_text())
    reference = load_reference()
    counts, genes, design = load_inputs(args.input)
    args.output.mkdir(parents=True, exist_ok=True)
    columns = ["gene_id", "estimate", "standard_error", "df", "statistic", "pvalue", "fdr",
               "empirical_pvalue", "empirical_fdr"]
    ids = reference.index.to_numpy()
    protocol = {
        "transcripts": int(reference.shape[0]), "genes": int(reference["gene_id"].nunique()),
        "reference_warnings": {"fit": runtime["fit_warnings"], "test": runtime["test_warnings"]},
        "satuRn_calls": _decision_counts(reference),
        "satuRn_nearest_fdr_to_0.05": {
            kind: nearest(ids, reference[theirs].to_numpy(float))
            for kind, (_, theirs) in FAMILIES.items()},
        "coverage": coverage(ids, reference["empirical_FDR"].to_numpy(float)),
        "saturna_error": None, "rejected_models": [], "evaluation": None,
    }
    try:
        result = run_saturna(counts, genes, design)
    except ModelFitError as error:
        protocol["saturna_error"] = str(error)
        for item in rejected_models(counts, genes, design):
            row = reference.loc[item["transcript_id"]]
            item.update({f"satuRn_{key}": float(row[key]) for key in
                         ("coef_HCC827", "dispersion", "pval", "regular_FDR")})
            protocol["rejected_models"].append(item)
        passed = False
    else:
        evaluation = evaluate(result, reference, runtime)
        protocol["evaluation"] = evaluation
        passed = evaluation["passed"]
        disagreements(evaluation, result, reference).to_csv(
            args.output / "disagreements.csv", index=False, lineterminator="\n",
            float_format="%.17g")
        result[columns].to_csv(args.output / "saturna.csv", lineterminator="\n",
                               float_format="%.17g")
    excluded = posthoc_genes()
    keep = ~genes.isin(excluded)
    post_reference = load_reference("posthoc")
    post_runtime = json.loads((HERE / "reference/posthoc.json").read_text())
    if post_runtime["excluded_genes"] != excluded:
        raise RuntimeError("Post hoc reference used a different gene exclusion list")
    post_result = run_saturna(counts[keep], genes[keep], design)
    post_evaluation = evaluate(post_result, post_reference, post_runtime)
    disagreements(post_evaluation, post_result, post_reference).to_csv(
        args.output / "disagreements-posthoc.csv", index=False, lineterminator="\n",
        float_format="%.17g")
    post_result[columns].to_csv(args.output / "saturna-posthoc.csv", lineterminator="\n",
                                float_format="%.17g")
    report = {
        "schema_version": 1, "passed": passed,
        "manifest_sha256": manifest_hash, "reference_runtime": manifest["runtime"],
        "python_runtime": {"python": platform.python_version(), "saturna": saturna.__version__,
                           "numpy": np.__version__, "scipy": scipy.__version__,
                           "pandas": pd.__version__},
        "protocol": protocol,
        "posthoc": {"label": "post hoc sensitivity, chosen after the protocol run; not a gate",
                    "excluded_genes": excluded,
                    "transcripts": int(post_reference.shape[0]),
                    "genes": int(post_reference["gene_id"].nunique()),
                    "saturna_iterations": post_result.attrs["iterations"],
                    "reference_warnings": {"fit": post_runtime["fit_warnings"],
                                           "test": post_runtime["test_warnings"]},
                    "evaluation": post_evaluation},
    }
    (args.output / "gse172421.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
    write_markdown(report, args.output / "gse172421.md")
    coverage_state = ("informative" if protocol["coverage"]["informative"]
                      else "uninformative")
    print(f"{'PASS' if passed else 'FAIL'}: GSE172421 protocol comparison; empirical coverage "
          f"{coverage_state}; post hoc sensitivity "
          f"{'pass' if post_evaluation['passed'] else 'fail'} (not a gate); {args.output}")
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()
