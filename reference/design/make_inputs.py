"""Write the synthetic inputs for the formula and contrast comparisons."""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def write(name, header, rows):
    with open(HERE / "inputs" / name, "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    rng = np.random.default_rng(20261222)
    n = 24
    table = {
        "sample_id": [f"s{i + 1}" for i in range(n)],
        "group": np.tile(["ctl", "trtB", "trtA"], n // 3),
        "sex": np.repeat(["M", "F"], n // 2),
        "batch": rng.choice(["b1", "b2", "b3"], n),
        "age": np.round(rng.normal(60, 10, n), 1),
        "rin": np.round(rng.normal(8, 0.5, n), 2),
        "id": np.resize([1, 2, 3, 4], n),
        "tissue site": np.resize(["skin", "heart", "liver", "skin", "liver"], n),
        "plate.id": np.resize([10, 9, 2, 2, 10], n),
        "treated": np.resize(["TRUE", "FALSE", "FALSE", "TRUE", "TRUE"], n),
        "stage": np.resize(["late", "early", "early", "late", "early", "late", "late"], n),
        "state": np.resize(["Tumor", "normal", "normal", "Tumor", "Border"], n),
    }
    write("samples.csv", table, zip(*table.values(), strict=True))

    genes, group, batch = 300, np.repeat(["A", "B", "C"], 4), np.tile(["x", "y"], 6)
    total = rng.negative_binomial(5, 5 / 305, (genes, 12)) + 5
    logit = np.tile(rng.normal(0, 0.7, (genes, 1)), 12)
    logit[:60, group == "B"] += 1.0
    logit[30:90, group == "C"] -= 1.0
    logit[60:90, (group == "B") & (batch == "y")] += 1.5
    usage = 1 / (1 + np.exp(-logit))
    precision = rng.lognormal(4, 0.8, (genes, 1))
    first = rng.binomial(total, rng.beta(precision * usage, precision * (1 - usage)))
    counts = np.stack([first, total - first], axis=1).reshape(2 * genes, 12)
    names = [f"r{i + 1}" for i in range(12)]
    write("dtu-counts.csv", ["transcript_id", "gene_id", *names],
          [[f"t{i + 1}", f"g{i // 2 + 1}", *row] for i, row in enumerate(counts.tolist())])
    write("dtu-samples.csv", ["sample_id", "group", "batch"],
          zip(names, group, batch, strict=True))


if __name__ == "__main__":
    main()
