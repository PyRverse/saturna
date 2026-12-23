"""Write the synthetic inputs for the per-transcript status comparisons."""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GROUPS = np.repeat(["A", "B", "C"], 4)


def counts(rng, genes, samples):
    """Two-isoform genes with overdispersed usage."""
    total = rng.negative_binomial(5, 5 / 205, (genes, samples)) + 5
    usage = rng.beta(10, 10, (genes, samples)) * rng.uniform(0.6, 1, (genes, 1))
    first = rng.binomial(total, usage)
    return np.stack([first, total - first], axis=1).reshape(2 * genes, samples)


def write(name, values, genes, design):
    samples = [f"s{i + 1}" for i in range(values.shape[1])]
    with open(HERE / "inputs" / f"{name}-counts.csv", "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["transcript_id", "gene_id", *samples])
        for i, (gene, row) in enumerate(zip(genes, values, strict=True)):
            writer.writerow([f"t{i + 1}", gene, *row.tolist()])
    with open(HERE / "inputs" / f"{name}-samples.csv", "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["sample_id", *design])
        writer.writerows(zip(samples, *design.values(), strict=True))


def main():
    rng = np.random.default_rng(20261222)
    genes = [f"g{i // 2 + 1}" for i in range(120)]
    base = counts(rng, 60, 12)
    base[20:24, [0, 4]] = 0  # two genes with fewer residual degrees of freedom
    samples = {
        "group": GROUPS,
        "copy": (GROUPS == "B").astype(int),
        "batch": np.tile(["x", "y"], 6),
        "depth": rng.integers(20_000_000, 60_000_000, 12),
    }
    write("base", base, genes, samples)

    groups = base.copy()
    groups[0:2, 0:4] = 0  # g1: no reads in A, the reference group
    groups[2:4, 8:12] = 0  # g2: no reads in C
    groups[4:6, 0:8] = 0  # g3: reads in C only
    groups[6:8, [1, 2, 3, 5, 6, 7, 9, 10, 11]] = 0  # g4: one sample per group
    groups[8:10, 1:] = 0  # g5: one sample
    groups[10:12, [0, 1, 2, 3, 5, 7]] = 0  # g6: no reads in A, few in B
    write("groups", groups, genes, samples)

    structural = base.copy()
    structural[2:4] = 0  # g2: no reads
    names = genes.copy()
    names[0], names[1] = "g1a", "g1b"  # two single-transcript genes
    write("structural", structural, names, samples)

    zero = base.copy()
    zero[1], zero[3] = zero[0], zero[2]  # g1 and g2: identical isoforms
    zero[4], zero[5] = 30, 90  # g3: constant usage other than one half
    write("zero_unequal_df", zero, genes, samples)
    zero[20:24] = counts(rng, 2, 12)
    write("zero_equal_df", zero, genes, samples)

    six = counts(rng, 60, 6)
    six[0:2] = [[100, 100, 0, 0, 800, 0], [300, 300, 400, 1000, 50, 3000]]
    six[2:4] = [[257, 129, 0, 0, 783, 0], [107, 306, 337, 941, 41, 3171]]
    write("divergent", six, genes, {"group": np.repeat(["A", "B"], 3)})


if __name__ == "__main__":
    main()
