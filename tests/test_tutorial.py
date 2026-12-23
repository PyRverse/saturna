"""Run every Python block of docs/tutorial.md in order, on small simulated data."""

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("formulaic")
matplotlib = pytest.importorskip("matplotlib")
TUTORIAL = Path(__file__).resolve().parents[1] / "docs/tutorial.md"
FIGURE = ["ENSMUST00000081554", "ENSMUST00000195963", "ENSMUST00000132062"]


def write_vignette_files(folder):
    """Simulated files with the names and columns of the satuRn vignette's data."""
    rng = np.random.default_rng(7)
    names = [*FIGURE, *(f"ENSMUST{i:011d}" for i in range(897))]
    genes = np.repeat([f"ENSMUSG{i:011d}" for i in range(300)], 3)
    cells = pd.DataFrame({
        "sample_name": [f"cell{i}" for i in range(30)],
        "brain_region": ["ALM"] * 20 + ["VISp"] * 10,
        "cluster": np.repeat(["L5_IT_ALM_Tnc", "L5_IT_ALM_Tmem163_Dmrtb1",
                              "L5_IT_VISp_Hsd11b1_Endou"], 10)})
    counts = rng.poisson(30 + rng.gamma(2, 20, (900, 1)), (900, 30))
    pd.DataFrame(counts, index=[f"{name}.1" for name in names],
                 columns=cells["sample_name"]).to_csv(folder / "tasic_counts.csv")
    cells.to_csv(folder / "tasic_cells.csv", index=False)
    pd.DataFrame({"isoform_id": names, "gene_id": genes}).to_csv(
        folder / "tx2gene.csv", index=False)


def test_every_block_runs(tmp_path, monkeypatch, capsys):
    matplotlib.use("Agg")
    monkeypatch.chdir(tmp_path)
    write_vignette_files(tmp_path)
    blocks = re.findall(r"```python\n(.*?)```", TUTORIAL.read_text(encoding="utf-8"), re.S)
    assert len(blocks) >= 10
    names, bulk = {}, None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for number, block in enumerate(blocks, 1):
            exec(compile(block, f"tutorial block {number}", "exec"), names)
            if "results.csv" in block:
                bulk = names["hits"]
    matplotlib.pyplot.close("all")
    swapped = {f"gene{i}" for i in range(40)}
    assert len(bulk) > 15 and bulk["gene_id"].isin(swapped).mean() > 0.9
    for name in ("results.csv", "null.png", "usage.png"):
        assert (tmp_path / name).stat().st_size > 0
    assert len(names["figure"].axes) == 3
    np.testing.assert_array_equal(names["fit"].status, "ok")


def test_images_and_links_exist():
    text = TUTORIAL.read_text(encoding="utf-8")
    for target in re.findall(r"\]\(([^)#]+)[^)]*\)", text):
        assert (TUTORIAL.parent / target).exists(), target
