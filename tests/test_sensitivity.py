"""Empirical BH sensitivity on complete families, without an R dependency."""

import gzip
import json

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from benchmarks.sensitivity import replay


def test_driver_uses_suffix_minimum_and_stable_ties():
    # The first three rows share a single driver at rank three.
    bh = replay.adjust(np.array([0.03, 0.02, 0.03, 0.2]))
    np.testing.assert_array_equal(bh.rank, [2, 1, 3, 4])
    np.testing.assert_array_equal(bh.driver, [2, 2, 2, 3])
    np.testing.assert_allclose(bh.q, [0.04, 0.04, 0.04, 0.2])


def test_reject_incomplete_family():
    with pytest.raises(ValueError):
        replay.adjust(np.array([0.01, np.nan]))


def test_ranking_call_changes_and_threshold_ties():
    ids = np.array(list("abcd"))
    ref = replay.adjust(np.array([0.02, 0.02, 0.05, 0.05]))
    actual = replay.adjust(np.array([0.02, 0.05, 0.02, 0.05]))
    stats = replay.compare(ids, actual, ref)
    assert stats["rank_changes"] == {"b": [2, 3], "c": [3, 2]}
    assert stats["driver_changes"]["a"] == ["b", "c"]
    assert stats["lost"] == ["b"]
    assert stats["gained"] == ["c"]
    assert stats["below"] == {"value": 0.04, "ids": ["a", "c"]}
    assert stats["at_or_above"] == {"value": 0.05, "ids": ["b", "d"]}
    assert stats["bh_outside"] == 2


def test_fixed_window_normalization_and_inclusive_endpoints():
    z = np.array([-2, -1, 0, 1, 2])
    ids = np.array(list("abcde"))
    window, mask = replay.window(ids, z, (-1, 1), (0, 1), (0, 2))
    np.testing.assert_array_equal(mask, [False, True, True, True, False])
    assert window["selected"] == 3
    for key, sd in (("r", 1), ("python", 2)):
        mass = norm.cdf(1 / sd) - norm.cdf(-1 / sd)
        expected = np.log(sd * np.sqrt(2 * np.pi) * mass) + 1 / (3 * sd**2)
        assert window["mean_nll"][key] == pytest.approx(expected)


def test_stale_regular_data_rejected(tmp_path):
    path = tmp_path / "input.csv.gz"
    path.write_bytes(gzip.compress(b"pvalue,statistic\n0.1,2\n"))
    with pytest.raises(ValueError, match="SHA-256"):
        replay.read_checked(path, "0" * 64)


@pytest.mark.skipif(
    not (replay.BENCHMARKS / "gtex-skin/archive/results.csv.gz").exists(), reason="Git archive only"
)
def test_skin_reproduces_archived_failures_and_separates_scale(tmp_path):
    status = replay.run(tmp_path, mixtures=False)
    result = json.loads((tmp_path / "summary.json").read_text())["skin"]
    # Refitting can drift on a different platform. The frozen pair must still
    # reproduce the exact archived comparison and the drift must fail separately.
    second = result["stages"]["second"]
    delta = np.max(np.abs(np.subtract(second["python_refit"], second["python_fit"])))
    assert result["refit"]["passed"] == (delta <= 1e-8)
    assert status == (2 if delta > 1e-8 else 1)
    rows = pd.read_csv(tmp_path / "failures.csv")
    assert len(rows) == 1507 and rows.driver.nunique() == 262
    assert result["worst_failure"]["driver"] == "ENST00000474413.5"
    assert result["worst_failure"]["driver_rank"] == 120
    assert rows.multiplier_residual.abs().max() < 1e-14
    assert (rows.bh_delta.abs() > rows.tolerance).all()
    effects = rows[["r_replay", "location", "scale", "interaction", "regular"]]
    np.testing.assert_allclose(effects.sum(axis=1), rows.bh_delta, atol=1e-16, rtol=0)
    assert result["n"] == 50862
    variants = result["variants"]
    native = variants["native"]
    assert native["p_outside"] == 0
    assert native["bh_outside"] == 1507
    assert native["bh_max"] == pytest.approx(3.4405864e-6, abs=1e-12)
    assert native["calls"] == 1 and not native["lost"] and not native["gained"]
    assert len(native["rank_changes"]) == 4
    assert len(variants["reference"]["at_or_above"]["ids"]) == 5
    assert variants["shared_r"]["bh_outside"] == 0
    assert variants["location_only"]["bh_outside"] == 0
    assert variants["scale_only"]["bh_outside"] == 1514
    assert len(result["only_scale_failures"]) == 14
    assert len(result["only_native_failures"]) == 7
    assert not set(native["driver_changes"]).intersection(rows.id)
    stages = result["stages"]
    assert stages["first"]["r_window"]["selected"] == 40334
    assert stages["second"]["r_window"]["selected"] == 40281
    assert not stages["first"]["selection_changes"] and not stages["second"]["selection_changes"]
    assert variants["r_replay"]["p_max"] < 1e-12
    assert variants["r_replay"]["bh_max"] < 1e-12
    assert result["controlled_example"]["r_bh"] > 0.05
    assert result["controlled_example"]["python_bh"] < 0.05


def test_archived_mixture_controls_retain_failures_and_shared_null_check():
    archive = replay.BENCHMARKS / "sensitivity/summary.json"
    data = json.loads(archive.read_text())
    for seed, rank in (("64110", 1), ("64201", 9), ("64209", 10), ("64216", 2)):
        control = data[seed]
        native = control["variants"]["native"]
        assert control["n"] == 600 and native["bh_outside"] == 1
        assert native["below"] is None and native["at_or_above"]["value"] > 0.05
        assert not native["rank_changes"] and not native["calls"]
        assert control["variants"]["shared_r"]["bh_max"] < 1e-12
        assert control["worst_failure"]["driver_rank"] == rank
        assert control["worst_failure"]["multiplier"] == 600 / rank
        assert not control["stages"]["second"]["selection_changes"]


def test_refit_mismatch_keeps_its_own_failure_status():
    # Observed minimum-dependency refit relative to the archived skin pair.
    pair = (0.05870292482749805, 1.2503562065579554)
    refit = (0.05870289918407312, 1.2503561975873163)
    result = replay.check_refit(pair, refit)
    assert not result["passed"]
    assert result["max_error"] == pytest.approx(2.56434249e-8, abs=1e-15)
    assert replay.check_refit(pair, pair)["passed"]
