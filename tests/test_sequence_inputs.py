"""Ordered donor selection and expression filters for the GTEx candidate sequence."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

folder = Path(__file__).parents[1] / "benchmarks/gtex-sequence"
spec = importlib.util.spec_from_file_location("prepare_sequence", folder / "prepare_sequence.py")
sequence = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sequence)


def metadata(per_site=2):
    rows = {}
    for name, sites in sequence.CANDIDATES.items():
        for s, site in enumerate(sites):
            for i in range(per_site):
                rows[f"X-{name.replace('-', '')}{s}{i}-1"] = {
                    "SMTSD": site, "SMRIN": "7.5", "SMGEBTCH": f"{name}-{i}"
                }  # fmt: skip
    return rows


def test_candidates_are_ordered_and_donors_never_repeat():
    rows = metadata()
    chosen = sequence.select_all(rows, set(), n=2)
    assert list(chosen) == ["heart", "esophagus", "muscle-heart"]
    donors = [sequence.skin.donor(s) for ids in chosen.values() for s in ids]
    assert len(donors) == len(set(donors)) == 12
    for name, ids in chosen.items():
        sites = [rows[s]["SMTSD"] for s in ids]
        first, second = sequence.CANDIDATES[name]
        assert sites == [first] * 2 + [second] * 2
        batches = [rows[s]["SMGEBTCH"] for s in ids]
        assert batches[:2] == batches[2:]


def test_earlier_studies_and_candidates_exclude_donors():
    rows = metadata(per_site=1)
    with pytest.raises(ValueError, match="Insufficient"):
        sequence.select_all(rows, {("X", "esophagus00")}, n=1)
    # The only muscle donor also gives the selected heart sample.
    rows["X-heart00-2"] = rows.pop("X-muscleheart00-1")
    with pytest.raises(ValueError, match="Insufficient"):
        sequence.select_all(rows, set(), n=1)


def test_expression_is_required_at_each_site():
    counts = pd.DataFrame(np.full((8, 48), 20.0), index=list("abcdefgh"))
    counts.iloc[[0, 2, 4], 0] = 30  # usage varies in the first three genes
    counts.iloc[0, 12:24] = 9  # present in exactly half of the first site
    counts.iloc[2, 24:37] = 9  # 11 of 24 at the second site, 24 at the first
    counts.iloc[4:6, 47] = 5  # gene total of 10 in one sample
    genes = pd.Series(list("aabbccdd"), index=counts.index)
    assert sequence.filter_rows(counts, genes).tolist() == [
        "", "", "expression", "isoforms", "total", "total", "constant", "constant"
    ]  # fmt: skip


def test_zero_gene_total_is_a_total_failure():
    counts = pd.DataFrame(np.full((2, 48), 20.0), index=list("ab"))
    counts.iloc[0, 1] = 25
    counts.iloc[:, 0] = 0
    genes = pd.Series(["g", "g"], index=counts.index)
    assert sequence.filter_rows(counts, genes).tolist() == ["total", "total"]


@pytest.mark.parametrize("value", [-1.0, np.nan, np.inf])
def test_invalid_counts_are_rejected(value):
    counts = pd.DataFrame(np.full((2, 48), 20.0), index=list("ab"))
    counts.iloc[1, 3] = value
    with pytest.raises(ValueError, match="Invalid"):
        sequence.filter_rows(counts, pd.Series(["g", "g"], index=counts.index))


def test_frozen_record_covers_every_row_of_every_candidate():
    frozen = json.loads((folder / "hashes.json").read_text())
    assert list(frozen) == list(sequence.CANDIDATES)
    for record in frozen.values():
        assert record["transcripts"] + sum(record["excluded"].values()) == 199324
        assert all(len(record[name]) == 64 for name in (*sequence.FILES, "binary64"))
