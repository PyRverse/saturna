"""Hold R statistics fixed and compare fitted nulls from two Pasilla reports."""

import json

import numpy as np
from compare import EMPIRICAL_TOLERANCE, HERE, load_reference, verify_manifest
from scipy.stats import false_discovery_control

from saturna._empirical import EmpiricalNull, empirical_pvalues


def main() -> None:
    _, digest = verify_manifest()
    reference = load_reference("primary")
    reports = HERE.parents[1] / "reports"
    expected = reference["empirical_pval"].to_numpy()
    results = {}
    for directory in ("validated", "latest/pasilla"):
        report = json.loads((reports / directory / "pasilla.json").read_text())
        if report["manifest_sha256"] != digest:
            raise ValueError(f"Different benchmark inputs in {directory}")
        summary = report["model_summary"]
        for i, label in enumerate((directory, "satuRn")):
            if label in results:
                continue
            null = EmpiricalNull(*(summary[f"empirical null {key}"][i]
                                   for key in ("location", "scale", "observations")))
            p = empirical_pvalues(reference["pval"], reference["t"], null)
            results[label] = p
            outside = ~np.isclose(p, expected, **EMPIRICAL_TOLERANCE)
            calls = false_discovery_control(p) < 0.05
            print(label, null.location, null.scale, "outside", outside.sum(),
                  "max error", abs(p - expected).max(), "calls", calls.sum(),
                  "discordant", (calls != (reference["empirical_FDR"] < 0.05)).sum())
            if i == 0:
                print("reported outside",
                      report["primary"]["quantities"]["empirical_pvalue"]["outside_tolerance"])
    print("Maximum shift from swapping nulls",
          abs(results["validated"] - results["latest/pasilla"]).max())


if __name__ == "__main__":
    main()
