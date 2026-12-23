"""Write made-up p-values for the two-stage references; see README.md."""

from pathlib import Path

import numpy as np
import pandas as pd

INPUTS = Path(__file__).resolve().parent / "inputs"


def table(rng, sizes, changed):
    """P-values of genes with these numbers of transcripts; the first ones have small values."""
    codes = np.repeat(np.arange(len(sizes)), sizes)
    values = rng.uniform(size=codes.size)
    small = codes < changed
    values[small] = 10 ** -rng.gamma(1.5, 2.5, small.sum())
    names = [f"g{gene}" for gene in codes]
    data = pd.DataFrame({"gene_id": names, "pvalue": values})
    data.index = [f"t{i}" for i in range(len(data))]
    # Genes are not kept together in real tables either.
    return data.iloc[rng.permutation(len(data))]


def main():
    rng = np.random.default_rng(20261223)
    sets = {"mixed": table(rng, rng.integers(2, 13, 600), 150)}
    sets["ties"] = table(rng, rng.integers(2, 13, 600), 100).round({"pvalue": 2})
    sets["pairs"] = table(rng, np.full(400, 2), 60)
    sets["nothing"] = table(rng, rng.integers(2, 6, 300), 0)
    sets["nothing"]["pvalue"] = 0.01 + 0.99 * sets["nothing"]["pvalue"]
    missing = sets["mixed"].copy()
    gene = missing["gene_id"]
    missing.loc[gene.isin([f"g{i}" for i in range(0, 600, 40)]), "pvalue"] = np.nan
    partly = gene.isin([f"g{i}" for i in range(5, 600, 30)]) & gene.duplicated()
    several = gene[partly].groupby(gene[partly]).cumcount() < 2
    missing.loc[several.index[several], "pvalue"] = np.nan
    sets["missing"] = missing
    INPUTS.mkdir(exist_ok=True)
    for name, data in sets.items():
        data.to_csv(INPUTS / f"{name}.csv", index_label="transcript_id", na_rep="NA",
                    float_format="%.17g", lineterminator="\n")


if __name__ == "__main__":
    main()
