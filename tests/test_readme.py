"""Run the Python examples in the README as a user would."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest


def examples():
    readme = Path(__file__).resolve().parents[1] / "README.md"
    return re.findall(r"```python\n(.*?)```", readme.read_text(encoding="utf-8"), re.S)


def test_first_readme_example_runs(tmp_path):
    script = tmp_path / "example.py"
    script.write_text(examples()[0], encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True)


def test_all_readme_examples_run_in_order(tmp_path):
    pytest.importorskip("matplotlib")
    pytest.importorskip("formulaic")
    assert len(examples()) == 3
    script = tmp_path / "examples.py"
    script.write_text("\n".join(examples()), encoding="utf-8")
    subprocess.run([sys.executable, script], cwd=tmp_path, check=True,
                   env={**os.environ, "MPLBACKEND": "Agg"})
