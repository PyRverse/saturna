"""Run the prespecified simulation from the repository root with R on PATH."""

import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from saturna import fit_dtu, test_dtu

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "reports/latest/mixtures"


def simulate(seed, shift):
    rng = np.random.default_rng(seed)
    group = np.repeat([0, 1], 4)
    design = np.column_stack([np.ones(8), group])
    delta = shift * (np.arange(200)[:, None] < 30) * group
    prob = np.stack([0.25 + delta, 0.35 - delta, np.full_like(delta, 0.4)], axis=2)
    counts = rng.multinomial(rng.integers(80, 801, (200, 8)), prob)
    return fit_dtu(counts.transpose(0, 2, 1).reshape(600, 8), np.repeat(np.arange(200), 3), design)


def score(row, name, bh):
    truth = (np.arange(600) < 90) & (np.arange(600) % 3 != 2) & (row["case"] != "null")
    calls = np.asarray(bh) < 0.05
    row[name + "_calls"] = calls.sum()
    row[name + "_fdp"] = (calls & ~truth).sum() / max(1, calls.sum())
    row[name + "_power"] = calls[truth].mean() if truth.any() else np.nan


def run(root):
    rows = []
    python = {}
    for k, (case, shift) in enumerate([("null", 0.0), ("weak", 0.03), ("mixed", 0.15)]):
        for i in range(24):
            seed = 64100 + 100 * k + i
            row = {"case": case, "seed": seed, "error": ""}
            rows.append(row)
            try:
                fit = simulate(seed, shift)
                regular = test_dtu(fit, [0, 1], empirical=False)
                regular[["pvalue", "statistic"]].to_csv(
                    root / f"input-{seed}.csv", index_label="id"
                )
                result = test_dtu(fit, [0, 1])
                null = result.attrs["empirical_null"]
                row.update(py_location=null["location"], py_scale=null["scale"])
                score(row, "py", result.empirical_fdr)
                python[seed] = result
            except (ValueError, ArithmeticError) as exc:
                row["error"] = str(exc)
    subprocess.run(["Rscript", "--vanilla", HERE / "reference.R", root], check=True)
    for row in rows:
        seed = row["seed"]
        path = root / f"ref-{seed}.csv"
        if not path.exists() and seed not in python:
            continue
        ref = pd.read_csv(path)
        if "error" in ref:
            row["error"] += " R: " + ref.error.iloc[0]
            continue
        np.testing.assert_array_equal(ref.id, np.arange(600))
        row.update(r_location=ref.location.iloc[0], r_scale=ref.scale.iloc[0])
        score(row, "r", ref.bh)
        if seed not in python:
            continue
        result = python[seed]
        for key in ("location", "scale"):
            row[key + "_error"] = abs(row["py_" + key] - row["r_" + key])
        for key, field in [("p", "empirical_pvalue"), ("bh", "empirical_fdr")]:
            error = abs(result[field].to_numpy() - ref[key].to_numpy())
            row[key + "_max"] = error.max()
            row[key + "_outside"] = (error > 3e-8 + 3e-6 * ref[key]).sum()
            if key == "p":
                row["tail_max"] = error[ref.p <= 0.01].max(initial=0)
        row["discordant"] = (
            (ref.bh.to_numpy() < 0.05) != (result.empirical_fdr.to_numpy() < 0.05)
        ).sum()
    return pd.DataFrame(rows)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        data = run(Path(tmp))
    OUT.mkdir(parents=True, exist_ok=True)
    data.to_csv(OUT / "replicates.csv", index=False)
    metrics = ["py_fdp", "py_power", "r_fdp", "r_power"]
    print(data.groupby("case")[metrics].agg(["count", "mean", "sem"]).to_string())
    print(data.error.value_counts())
    print(data.max(numeric_only=True))
    failed = (data.error != "") | (data.location_error >= 1e-5) | (data.scale_error >= 1e-5)
    failed |= (data.p_outside + data.bh_outside + data.discordant) > 0
    print("Runs failing comparison:", failed.sum())
    raise SystemExit(int(failed.any()))
