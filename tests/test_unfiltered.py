"""The full pasilla data, with the genes that earlier versions had to remove."""

import json
import runpy
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(
    not (ROOT / "benchmarks/pasilla/reference/unrestricted.csv").exists(),
    reason="Git archive only",
)
def test_all_pasilla_transcripts_match_saturn(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["compare.py", "pasilla", "--output", str(tmp_path)])
    with pytest.raises(SystemExit) as stop:
        runpy.run_path(str(ROOT / "benchmarks/unfiltered/compare.py"), run_name="__main__")
    assert stop.value.code == 0
    run = json.loads((tmp_path / "pasilla.json").read_text())["runs"][0]
    assert run["status"] == {"ok": 10003, "zero_dispersion": 104}
    calls = run["contrasts"]["knockdown"]["regular_calls"]
    assert calls == {"saturna": 373, "satuRn": 373, "both": 373}
