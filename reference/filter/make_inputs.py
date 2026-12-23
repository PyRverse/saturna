"""Write synthetic counts and the list of filterByExpr calls to compare."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def counts(seed, transcripts, samples, fraction=False):
    rng = np.random.default_rng([20261223, seed])
    mean = np.exp(rng.normal(np.log(10), 1, (transcripts, 1)))
    values = rng.poisson(mean * np.exp(rng.normal(0, 0.15, samples)), (transcripts, samples))
    if fraction:
        values = np.round(values * rng.uniform(0.8, 1.2, values.shape), 3)
    return pd.DataFrame(values, index=[f"t{i}" for i in range(1, transcripts + 1)],
                        columns=[f"s{i}" for i in range(1, samples + 1)])


def main():
    tables = {"whole": counts(1, 400, 12), "fraction": counts(2, 400, 7, fraction=True),
              "wide": counts(3, 300, 45)}
    tables["odd"] = tables["whole"].iloc[:, :11]
    (HERE / "inputs").mkdir(exist_ok=True)
    for name, table in tables.items():
        table.to_csv(HERE / f"inputs/{name}.csv", lineterminator="\n")

    age = [23, 31, 28, 45, 52, 39, 61, 30, 47, 55, 26, 42]
    batch = [0, 1] * 6
    half = [0] * 6 + [1] * 6
    one = [1] * 12
    cases = {
        "whole_groups": ("whole", {"group": ["a"] * 6 + ["b"] * 6}, {}),
        "whole_unequal": ("whole", {"group": ["a"] * 3 + ["b"] * 4 + ["c"] * 5}, {}),
        "whole_pairs": ("whole", {"group": list("aabbccddeeff")}, {}),
        "whole_none": ("whole", {}, {}),
        "whole_two_group_design": ("whole", {"design": [one, half]}, {}),
        "whole_batch": ("whole", {"design": [one, half, batch]}, {}),
        "whole_covariate": ("whole", {"design": [one, half, age]}, {}),
        "whole_no_intercept": ("whole", {"design": [half, age]}, {}),
        "whole_redundant": ("whole", {"design": [one, half, [1 - x for x in half]]}, {}),
        "whole_strict": ("whole", {"group": ["a"] * 6 + ["b"] * 6},
                         {"min.count": 25, "min.total.count": 200}),
        "whole_lenient": ("whole", {"group": ["a"] * 6 + ["b"] * 6},
                          {"min.count": 1, "min.total.count": 60}),
        "whole_large_n": ("whole", {"group": ["a"] * 6 + ["b"] * 6},
                          {"large.n": 2, "min.prop": 0.5}),
        "whole_library_sizes": ("whole", {"group": ["a"] * 6 + ["b"] * 6,
                                          "lib.size": [5000 + 250 * i for i in range(12)]}, {}),
        "odd_groups": ("odd", {"group": ["a"] * 6 + ["b"] * 5}, {}),
        "fraction_groups": ("fraction", {"group": list("aaabbbb")}, {}),
        "fraction_none": ("fraction", {}, {}),
        "wide_groups": ("wide", {"group": ["a"] * 20 + ["b"] * 25}, {}),
        "wide_none": ("wide", {}, {}),
        "wide_vignette": ("wide", {"group": ["a"] * 20 + ["b"] * 25},
                          {"min.count": 10, "min.total.count": 30, "large.n": 20,
                           "min.prop": 0.7}),
        "pasilla_groups": ("pasilla", {"group": "knockdown"}, {}),
        "pasilla_design": ("pasilla", {"design": "all"}, {}),
        "pasilla_strict": ("pasilla", {"group": "knockdown"},
                           {"min.count": 50, "min.total.count": 1000}),
    }
    rows = [{"name": name, "table": table, **samples, "settings": settings}
            for name, (table, samples, settings) in cases.items()]
    (HERE / "inputs/cases.json").write_text(json.dumps(rows, indent=1) + "\n",
                                            encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
