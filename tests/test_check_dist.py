"""``.github/scripts/check_dist.py`` (TASKS.md R11): what a release uploads is one sdist and
one ``abi3`` wheel for each platform, all of one version, and each wheel holds the package's
tracked files and the compiled module, no more and no fewer.

The wheels and sdists here are made by hand, with empty files: the script reads names only.
"""

from __future__ import annotations

import io
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / ".github" / "scripts" / "check_dist.py"
VERSION = "9.8.7rc1"
PACKAGE = ("evehap/__init__.py", "evehap/cli.py", "evehap/data/NOTICE")
MODULE = "evehap/_core.abi3.so"
LINUX_X86 = "manylinux_2_17_x86_64.manylinux2014_x86_64"
LINUX_ARM = "manylinux_2_17_aarch64.manylinux2014_aarch64"
MAC_ARM = "macosx_11_0_arm64"
CRATE = (
    "Cargo.toml",
    "Cargo.lock",
    "pyproject.toml",
    "crates/evehap-python/Cargo.toml",
    "crates/evehap-python/src/lib.rs",
)


def _wheel(
    dist: Path,
    platform: str,
    *,
    version: str = VERSION,
    python: str = "cp311-abi3",
    members: tuple[str, ...] = (*PACKAGE, MODULE),
) -> Path:
    path = dist / f"evehap-{version}-{python}-{platform}.whl"
    with zipfile.ZipFile(path, "w") as wheel:
        for name in (*members, f"evehap-{version}.dist-info/METADATA"):
            wheel.writestr(name, "")
    return path


def _sdist(
    dist: Path, *, version: str = VERSION, members: tuple[str, ...] = (*PACKAGE, *CRATE)
) -> Path:
    path = dist / f"evehap-{version}.tar.gz"
    with tarfile.open(path, "w:gz") as sdist:
        for name in members:
            sdist.addfile(tarfile.TarInfo(f"evehap-{version}/{name}"), io.BytesIO(b""))
    return path


def _tracked(tmp_path: Path, names: tuple[str, ...] = PACKAGE) -> Path:
    listing = tmp_path / "tracked.txt"
    listing.write_text("".join(f"{name}\n" for name in names), encoding="utf-8")
    return listing


def _release(tmp_path: Path) -> Path:
    """A complete release: the sdist and the three wheels."""
    dist = tmp_path / "dist"
    dist.mkdir()
    _sdist(dist)
    for platform in (LINUX_X86, LINUX_ARM, MAC_ARM):
        _wheel(dist, platform)
    return dist


def _run(dist: Path, tmp_path: Path, *options: str) -> subprocess.CompletedProcess:
    command = [sys.executable, str(SCRIPT), str(dist), "--tracked", str(_tracked(tmp_path))]
    return subprocess.run([*command, *options], capture_output=True, text=True, check=False)


def test_a_complete_release_passes(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release")
    assert result.returncode == 0, result.stderr


def test_it_says_what_it_checked(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release")
    assert f"1 sdist and 3 wheels of evehap {VERSION}" in result.stdout


@pytest.mark.parametrize("platform", [LINUX_X86, LINUX_ARM, MAC_ARM])
def test_a_release_without_one_platform_s_wheel_is_refused(tmp_path: Path, platform: str) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}-cp311-abi3-{platform}.whl").unlink()
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "no wheel for" in result.stderr


def test_a_release_without_the_sdist_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}.tar.gz").unlink()
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "no sdist" in result.stderr


def test_a_wheel_that_is_not_manylinux_is_refused_for_a_release(tmp_path: Path) -> None:
    """``python -m build`` on a runner makes a ``linux_x86_64`` wheel, which PyPI refuses."""
    dist = _release(tmp_path)
    _wheel(dist, "linux_x86_64")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "linux_x86_64" in result.stderr


def test_a_wheel_for_one_python_version_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl").unlink()
    _wheel(dist, MAC_ARM, python="cp312-cp312")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "cp311-abi3" in result.stderr


def test_a_wheel_of_another_version_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}-cp311-abi3-{LINUX_ARM}.whl").unlink()
    _wheel(dist, LINUX_ARM, version="9.8.6")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "9.8.6" in result.stderr


def test_a_version_other_than_the_one_asked_for_is_refused(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release", "--version", "9.8.7")
    assert result.returncode == 1
    assert "9.8.7rc1" in result.stderr


def test_the_version_asked_for_passes(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release", "--version", VERSION)
    assert result.returncode == 0, result.stderr


def test_a_file_that_is_neither_a_wheel_nor_an_sdist_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / "notes.txt").write_text("x", encoding="utf-8")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "notes.txt" in result.stderr


def test_a_wheel_without_a_tracked_file_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _wheel(dist, MAC_ARM, members=("evehap/__init__.py", "evehap/cli.py", MODULE))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "lacks evehap/data/NOTICE" in result.stderr


def test_a_wheel_with_a_file_that_is_not_tracked_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _wheel(dist, MAC_ARM, members=(*PACKAGE, MODULE, "evehap/scratch.py"))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "holds evehap/scratch.py" in result.stderr


def test_a_wheel_without_the_compiled_module_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _wheel(dist, LINUX_X86, members=PACKAGE)
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert f"lacks {MODULE}" in result.stderr


def test_a_wheel_with_a_file_outside_the_package_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _wheel(dist, LINUX_X86, members=(*PACKAGE, MODULE, "tests/test_x.py"))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "holds tests/test_x.py" in result.stderr


@pytest.mark.parametrize("missing", CRATE)
def test_an_sdist_without_a_file_the_build_needs_is_refused(tmp_path: Path, missing: str) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=tuple(m for m in (*PACKAGE, *CRATE) if m != missing))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert f"lacks {missing}" in result.stderr


def test_an_sdist_without_a_tracked_package_file_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=("evehap/__init__.py", "evehap/cli.py", *CRATE))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "lacks evehap/data/NOTICE" in result.stderr


def test_without_release_one_wheel_of_any_platform_is_checked(tmp_path: Path) -> None:
    """CI's ``installed`` job and each wheel job check the one wheel they built."""
    dist = tmp_path / "dist"
    dist.mkdir()
    _wheel(dist, "linux_x86_64")
    result = _run(dist, tmp_path)
    assert result.returncode == 0, result.stderr


def test_without_release_a_wheel_is_still_held_to_the_tracked_files(tmp_path: Path) -> None:
    dist = tmp_path / "dist"
    dist.mkdir()
    _wheel(dist, "linux_x86_64", members=(*PACKAGE, MODULE, "evehap/scratch.py"))
    result = _run(dist, tmp_path)
    assert result.returncode == 1
    assert "holds evehap/scratch.py" in result.stderr


def test_an_empty_directory_is_refused(tmp_path: Path) -> None:
    dist = tmp_path / "dist"
    dist.mkdir()
    result = _run(dist, tmp_path)
    assert result.returncode == 1
    assert "nothing to check" in result.stderr


def test_every_problem_is_reported_not_only_the_first(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}.tar.gz").unlink()
    (dist / f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl").unlink()
    result = _run(dist, tmp_path, "--release")
    assert "no sdist" in result.stderr
    assert "no wheel for" in result.stderr
