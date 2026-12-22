"""Negative controls for archive inspection without building or installing."""

import runpy
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_script = runpy.run_path(str(ROOT / "scripts/check_distributions.py"))
check_files, sdist_sources = _script["check_files"], _script["sdist_sources"]
SDIST_EXCLUDED = _script["SDIST_EXCLUDED"]


def test_archive_requires_original_notices():
    expected = {"NOTICE.md": "NOTICE.md"}
    check_files({"NOTICE.md": (ROOT / "NOTICE.md").read_bytes()}, expected)
    with pytest.raises(ValueError, match="Missing"):
        check_files({}, expected)
    with pytest.raises(ValueError, match="Content differs"):
        check_files({"NOTICE.md": b""}, expected)


def test_archive_rejects_untracked_inputs():
    with pytest.raises(ValueError, match="unexpected"):
        check_files({"local.csv": b"sample"}, {})


@pytest.mark.parametrize(
    "path",
    [bytes(ROOT), b"/".join([b"", b"home", b"example"]), b"\\".join([b"C:", b"Users", b"example"])],
)
def test_metadata_rejects_local_paths(path):
    with pytest.raises(ValueError, match="Machine-specific"):
        check_files({"METADATA": path}, {"METADATA": None})


def test_short_local_paths_are_not_markers():
    build = Path("/srv/build/saturna")  # Uses backslashes on Windows.
    markers = runpy.run_path(str(ROOT / "scripts/check_distributions.py"))["local_paths"](
        "/", "/src", build
    )
    assert markers == {bytes(build)}
    check_files({"NOTICE.md": b"see /src/saturna and /"}, {"NOTICE.md": None}, markers)
    with pytest.raises(ValueError, match="Machine-specific"):
        check_files({"NOTICE.md": bytes(build / "x")}, {"NOTICE.md": None}, markers)


def _pyproject(exclude):
    return {"tool": {"hatch": {"build": {"targets": {"sdist": {"exclude": exclude}}}}}}


def test_sdist_exclusions_are_declared_and_enforced():
    import tomllib

    configured = tomllib.loads((ROOT / "pyproject.toml").read_text())
    tracked = ["README.md", *SDIST_EXCLUDED]
    sources = sdist_sources(tracked, "s", configured)
    assert set(sources) == {"s/README.md", "s/PKG-INFO"}
    # An archive that still contains an excluded table fails the member check.
    files = {"s/README.md": (ROOT / "README.md").read_bytes(), "s/PKG-INFO": b"",
             f"s/{SDIST_EXCLUDED[0]}": b"table"}
    with pytest.raises(ValueError, match="unexpected"):
        check_files(files, sources, markers=set())
    # Exclusions must match the build configuration and refer to tracked files.
    with pytest.raises(ValueError, match="differ from expected"):
        sdist_sources(tracked, "s", _pyproject([]))
    with pytest.raises(ValueError, match="differ from expected"):
        sdist_sources(tracked, "s", _pyproject([*SDIST_EXCLUDED, "README.md"]))
    with pytest.raises(ValueError, match="not tracked"):
        sdist_sources(["README.md"], "s", configured)
