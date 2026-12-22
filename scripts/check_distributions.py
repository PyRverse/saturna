"""Verify release artifacts against the Git index before installing them."""

import re
import subprocess
import tarfile
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
USER_PATH = re.compile(rb"(?:/(?:home|Users)/|[A-Za-z]:\\Users\\)[^/\\\s]+")


def local_paths(*paths):
    """Return specific local directories to search for; skip short ones such as / or /src."""
    markers = set()
    for path in paths:
        path = Path(path)
        if len(path.parts) >= 3:
            markers.add(bytes(path))
    return markers


def check_files(files, expected, markers=None):
    if markers is None:
        markers = local_paths(ROOT, Path.home())
    if files.keys() != expected.keys():
        raise ValueError(
            f"Missing: {expected.keys() - files.keys()}, "
            f"unexpected: {files.keys() - expected.keys()}"
        )
    for name, content in files.items():
        source = expected[name]
        if source and content != (ROOT / source).read_bytes():
            raise ValueError(f"Content differs from checkout in {name}")
        if any(marker in content for marker in markers) or USER_PATH.search(content):
            raise ValueError(f"Machine-specific path in {name}")


# Tracked files intentionally left out of the source archive. They must also be
# listed in [tool.hatch.build.targets.sdist] exclude in pyproject.toml.
SDIST_EXCLUDED = (
    "benchmarks/pasilla/reference/primary.csv",
    "benchmarks/pasilla/reference/unrestricted.csv",
    "benchmarks/gse172421/reference/results.csv.gz",
    "benchmarks/gse172421/reference/posthoc.csv.gz",
    "benchmarks/gtex-v8/archive/regular.csv.gz",
    "benchmarks/gtex-v8/archive/excluded.csv.gz",
    "benchmarks/gtex-skin/archive/excluded.csv.gz",
    "benchmarks/gtex-skin/archive/regular.csv.gz",
    "benchmarks/gtex-skin/archive/results.csv.gz",
    "benchmarks/gtex-sequence/archive/heart/excluded.csv.gz",
    "benchmarks/gtex-sequence/archive/heart/results.csv.gz",
)


def sdist_sources(tracked, stem, pyproject, excluded=SDIST_EXCLUDED):
    """Expected source archive members: tracked files minus the declared exclusions."""
    configured = (pyproject.get("tool", {}).get("hatch", {}).get("build", {})
                  .get("targets", {}).get("sdist", {}).get("exclude", []))
    if sorted(configured) != sorted(excluded):
        raise ValueError(f"sdist exclusions {configured} differ from expected {list(excluded)}")
    missing = set(excluded) - set(tracked)
    if missing:
        raise ValueError(f"Excluded sdist files are not tracked: {sorted(missing)}")
    sources = {f"{stem}/{path}": path for path in tracked if path and path not in excluded}
    sources[f"{stem}/PKG-INFO"] = None
    return sources


def main():
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text())
    project = pyproject["project"]
    stem = f"saturna-{project['version']}"
    artifacts = {
        path.name for path in (ROOT / "dist").iterdir() if path.name.endswith((".whl", ".tar.gz"))
    }
    if artifacts != {f"{stem}.tar.gz", f"{stem}-py3-none-any.whl"}:
        raise ValueError(f"Expected only the current source and wheel builds, found {artifacts}")
    tracked = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode().split("\0")
    sources = sdist_sources(tracked, stem, pyproject)
    with tarfile.open(ROOT / "dist" / f"{stem}.tar.gz") as archive:
        files = {}
        for member in archive:
            if not member.isfile() or member.name in files:
                raise ValueError(f"Unexpected archive member {member.name}")
            files[member.name] = archive.extractfile(member).read()
        check_files(files, sources)

    info = f"{stem}.dist-info"
    wheel = {path[4:]: path for path in tracked if path.startswith("src/saturna/")}
    for path in ("LICENSE", "NOTICE.md", "licenses/Artistic-2.0.txt"):
        wheel[f"{info}/licenses/{path}"] = path
    for name in ("METADATA", "WHEEL", "RECORD"):
        wheel[f"{info}/{name}"] = None
    with zipfile.ZipFile(ROOT / "dist" / f"{stem}-py3-none-any.whl") as archive:
        if len(archive.namelist()) != len(set(archive.namelist())):
            raise ValueError("Duplicate wheel member")
        check_files({name: archive.read(name) for name in archive.namelist()}, wheel)
    print(f"Verified {len(sources)} source and {len(wheel)} wheel files")


if __name__ == "__main__":
    main()
