"""``.github/scripts/check_dist.py`` (TASKS.md R11): what a release uploads is one sdist and
one ``abi3`` wheel for each platform, all of one version, and nothing in a wheel is taken on
trust but the compiled module.

Each wheel holds the package's tracked files, byte for byte as the checkout has them, the
compiled module, and a ``dist-info`` of exactly the members maturin writes: METADATA and
``entry_points.txt`` held to ``pyproject.toml``, the licence files to the checkout's, WHEEL
to the file's own name, RECORD to the members' hashes, and the SBOM's crates to
``Cargo.lock``. The sdist holds the package, the crate, the manifests, the licence files
and the README, each byte for byte the checkout's, PKG-INFO held as METADATA is, and no
other member. The sha256 of every file goes to the log.

The wheels and sdists here are made by hand from a three-file package.
"""

from __future__ import annotations

import base64
import hashlib
import io
import json
import subprocess
import sys
import tarfile
import warnings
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
#: The licence files that are not under the package: LICENSE and the compiled-in crates'
LICENCES = ("LICENSE", "THIRDPARTY-LICENSES")
#: Everything an sdist holds, as maturin writes it
SDIST = (*PACKAGE, *CRATE, *LICENCES, "README.md", "PKG-INFO")
INFO = f"evehap-{VERSION}.dist-info"
SBOM = f"{INFO}/sboms/evehap-python.cyclonedx.json"

PYPROJECT = """\
[project]
name = "evehap"
dynamic = ["version"]
description = "A classifier"
readme = "README.md"
license = "MIT"
license-files = ["LICENSE", "evehap/data/NOTICE", "THIRDPARTY-LICENSES"]
requires-python = ">=3.11"
authors = [{name = "A Person"}]
keywords = ["mtdna", "haplogroup"]
classifiers = ["Programming Language :: Python :: 3", "Programming Language :: Rust"]
dependencies = [
    "click>=8.2",
    "parasail>=1.3.4; platform_machine == 'x86_64' or platform_machine == 'AMD64'",
]

[project.optional-dependencies]
dev = ["pytest>=9.2"]

[project.scripts]
evehap = "evehap.cli:main"

[project.urls]
Homepage = "https://example.org/evehap"
"""
CARGO_LOCK = """\
version = 4

[[package]]
name = "evehap-python"
version = "9.8.7-rc.1"
dependencies = ["pyo3"]

[[package]]
name = "pyo3"
version = "0.30.1"
source = "registry+https://github.com/rust-lang/crates.io-index"
"""
README = "# eveHap\n\nA classifier.\n"
#: As maturin writes it: its own order, single quotes, and the marker's sides swapped
METADATA = f"""\
Metadata-Version: 2.4
Name: evehap
Version: {VERSION}
Classifier: Programming Language :: Python :: 3
Classifier: Programming Language :: Rust
Requires-Dist: click>=8.2
Requires-Dist: parasail>=1.3.4 ; platform_machine == 'AMD64' or platform_machine == 'x86_64'
Requires-Dist: pytest>=9.2 ; extra == 'dev'
Provides-Extra: dev
License-File: LICENSE
License-File: evehap/data/NOTICE
License-File: THIRDPARTY-LICENSES
Summary: A classifier
Keywords: mtdna,haplogroup
Author: A Person
License-Expression: MIT
Requires-Python: >=3.11
Description-Content-Type: text/markdown; charset=UTF-8; variant=GFM
Project-URL: Homepage, https://example.org/evehap

{README}
"""
ENTRY_POINTS = "[console_scripts]\nevehap=evehap.cli:main\n"


def _content(name: str) -> bytes:
    """What the checkout holds under ``name``: each file its own bytes."""
    special = {
        "pyproject.toml": PYPROJECT,
        "Cargo.lock": CARGO_LOCK,
        "README.md": README,
        "LICENSE": "MIT License\n",
        "PKG-INFO": METADATA,
    }
    return special.get(name, f"the bytes of {name}\n").encode()


def _sbom(components: tuple[tuple[str, str], ...] = (("pyo3", "0.30.1"),)) -> bytes:
    listed = [{"type": "library", "name": name, "version": version} for name, version in components]
    return json.dumps({"bomFormat": "CycloneDX", "components": listed}).encode()


def _record(members: dict[str, bytes]) -> bytes:
    lines = []
    for name, data in members.items():
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
        lines.append(f"{name},sha256={digest},{len(data)}")
    return ("\n".join([*lines, f"{INFO}/RECORD,,"]) + "\n").encode()


def _members(platform: str, python: str, version: str) -> dict[str, bytes]:
    """A whole wheel as maturin makes it, but for RECORD."""
    info = f"evehap-{version}.dist-info"
    wheel = "Wheel-Version: 1.0\nGenerator: maturin (1.17.3)\nRoot-Is-Purelib: false\n"
    wheel += "".join(f"Tag: {python}-{tag}\n" for tag in platform.split("."))
    members = {name: _content(name) for name in (*PACKAGE, MODULE)}
    members |= {
        f"{info}/METADATA": METADATA.replace(VERSION, version).encode(),
        f"{info}/WHEEL": wheel.encode(),
        f"{info}/entry_points.txt": ENTRY_POINTS.encode(),
        f"{info}/licenses/LICENSE": _content("LICENSE"),
        f"{info}/licenses/evehap/data/NOTICE": _content("evehap/data/NOTICE"),
        f"{info}/licenses/THIRDPARTY-LICENSES": _content("THIRDPARTY-LICENSES"),
        f"{info}/sboms/evehap-python.cyclonedx.json": _sbom(),
    }
    return members


def _wheel(
    dist: Path,
    platform: str,
    *,
    version: str = VERSION,
    python: str = "cp311-abi3",
    without: tuple[str, ...] = (),
    altered: dict[str, bytes] | None = None,
    record: bytes | None = None,
    twice: str | None = None,
) -> Path:
    """Write a wheel. ``altered`` replaces or adds members, ``without`` leaves some out,
    ``record`` replaces the RECORD that would be right, ``twice`` writes one name again."""
    members = _members(platform, python, version) | (altered or {})
    members = {name: data for name, data in members.items() if name not in without}
    path = dist / f"evehap-{version}-{python}-{platform}.whl"
    with zipfile.ZipFile(path, "w") as wheel:
        for name, data in members.items():
            wheel.writestr(name, data)
        if twice is not None:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)  # zipfile says it is a duplicate
                wheel.writestr(twice, members[twice])
        if f"evehap-{version}.dist-info/RECORD" not in without:
            wheel.writestr(f"evehap-{version}.dist-info/RECORD", record or _record(members))
    return path


def _sdist(
    dist: Path,
    *,
    version: str = VERSION,
    members: tuple[str, ...] = SDIST,
    altered: dict[str, bytes] | None = None,
    links: dict[str, str] | None = None,
    folder: str | None = None,
) -> Path:
    """Write an sdist. ``altered`` gives a member other bytes, ``links`` adds symbolic
    links (name to target), ``folder`` replaces the top folder ``evehap-VERSION``."""
    path = dist / f"evehap-{version}.tar.gz"
    top = folder if folder is not None else f"evehap-{version}"
    with tarfile.open(path, "w:gz") as sdist:
        for name in members:
            data = (altered or {}).get(name, _content(name))
            info = tarfile.TarInfo(name if name.startswith("/") else f"{top}/{name}")
            info.size = len(data)
            sdist.addfile(info, io.BytesIO(data))
        for name, target in (links or {}).items():
            info = tarfile.TarInfo(f"{top}/{name}")
            info.type = tarfile.SYMTYPE
            info.linkname = target
            sdist.addfile(info)
    return path


def _checkout(tmp_path: Path) -> tuple[Path, Path]:
    """A stand-in checkout, and the list of the package's tracked files."""
    root = tmp_path / "checkout"
    for name in (*PACKAGE, *CRATE, "README.md", *LICENCES):
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_bytes(_content(name))
    listing = tmp_path / "tracked.txt"
    listing.write_text("".join(f"{name}\n" for name in PACKAGE), encoding="utf-8")
    return root, listing


def _release(tmp_path: Path) -> Path:
    """A complete release: the sdist and the three wheels."""
    dist = tmp_path / "dist"
    dist.mkdir()
    _sdist(dist)
    for platform in (LINUX_X86, LINUX_ARM, MAC_ARM):
        _wheel(dist, platform)
    return dist


def _run(dist: Path, tmp_path: Path, *options: str) -> subprocess.CompletedProcess:
    root, listing = _checkout(tmp_path)
    command = [sys.executable, "-I", str(SCRIPT), str(dist), "--root", str(root)]
    command += ["--tracked", str(listing)]
    return subprocess.run([*command, *options], capture_output=True, text=True, check=False)


def _refused(tmp_path: Path, **wheel: object) -> subprocess.CompletedProcess:
    """A release whose Mac wheel is rewritten with ``wheel``'s changes, checked."""
    dist = _release(tmp_path)
    _wheel(dist, MAC_ARM, **wheel)  # type: ignore[arg-type]
    return _run(dist, tmp_path, "--release")


def test_a_complete_release_passes(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release")
    assert result.returncode == 0, result.stderr


def test_a_complete_release_reports_no_problem(tmp_path: Path) -> None:
    assert _run(_release(tmp_path), tmp_path, "--release").stderr == ""


def test_it_says_what_it_checked(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release")
    assert f"1 sdist and 3 wheels of evehap {VERSION}" in result.stdout


# --- which files a release is ---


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
    assert "linux_x86_64 is not a platform a release uploads" in result.stderr


def test_a_wheel_for_one_python_version_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl").unlink()
    _wheel(dist, MAC_ARM, python="cp312-cp312")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "tagged cp312-cp312, not cp311-abi3" in result.stderr


def test_a_wheel_of_another_version_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / f"evehap-{VERSION}-cp311-abi3-{LINUX_ARM}.whl").unlink()
    _wheel(dist, LINUX_ARM, version="9.8.6")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "version 9.8.6, not" in result.stderr


def test_a_version_other_than_the_one_asked_for_is_refused(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release", "--version", "9.8.7")
    assert result.returncode == 1
    assert "version 9.8.7rc1, not 9.8.7" in result.stderr


def test_the_version_asked_for_passes(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release", "--version", VERSION)
    assert result.returncode == 0, result.stderr


def test_a_file_that_is_neither_a_wheel_nor_an_sdist_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    (dist / "notes.txt").write_text("x", encoding="utf-8")
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "notes.txt: neither a wheel nor an sdist" in result.stderr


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
    _wheel(dist, "linux_x86_64", altered={"evehap/scratch.py": b""})
    result = _run(dist, tmp_path)
    assert result.returncode == 1
    assert "holds evehap/scratch.py" in result.stderr


# --- the package files in a wheel ---


def test_a_wheel_without_a_tracked_file_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, without=("evehap/data/NOTICE",))
    assert result.returncode == 1
    assert "lacks evehap/data/NOTICE" in result.stderr


def test_a_wheel_with_a_file_that_is_not_tracked_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={"evehap/scratch.py": b""})
    assert result.returncode == 1
    assert "holds evehap/scratch.py" in result.stderr


def test_a_wheel_without_the_compiled_module_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, without=(MODULE,))
    assert result.returncode == 1
    assert f"lacks {MODULE}" in result.stderr


def test_a_wheel_with_a_file_outside_the_package_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={"tests/test_x.py": b""})
    assert result.returncode == 1
    assert "holds tests/test_x.py" in result.stderr


def test_a_wheel_whose_tracked_file_is_not_the_checkout_s_bytes_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={"evehap/cli.py": b"import os  # not as reviewed\n"})
    assert result.returncode == 1
    assert "evehap/cli.py differs from the checkout" in result.stderr


def test_the_wheel_that_differs_is_named(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={"evehap/cli.py": b"x"})
    assert f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl: " in result.stderr


def test_a_tracked_file_missing_from_the_checkout_is_an_error_not_a_pass(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    root, listing = _checkout(tmp_path)
    (root / "evehap" / "cli.py").unlink()
    command = [sys.executable, "-I", str(SCRIPT), str(dist), "--root", str(root), "--tracked"]
    result = subprocess.run([*command, str(listing)], capture_output=True, text=True, check=False)
    assert result.returncode == 1
    assert "evehap/cli.py" in result.stderr


# --- member names ---


@pytest.mark.parametrize(
    "name",
    ["evehap/../evil.py", "../evil.py", "evehap\\evil.py", "/evehap/evil.py", "C:/evil.py"],
    ids=["dots inside", "dots first", "backslash", "absolute", "drive"],
)
def test_a_wheel_with_an_unsafe_member_name_is_refused(tmp_path: Path, name: str) -> None:
    result = _refused(tmp_path, altered={name: b""})
    assert result.returncode == 1
    assert f"unsafe member name {name!r}" in result.stderr


def test_a_wheel_with_a_member_written_twice_is_refused(tmp_path: Path) -> None:
    """A zip may hold one name twice, and which one an installer keeps is its own choice."""
    result = _refused(tmp_path, twice="evehap/cli.py")
    assert result.returncode == 1
    assert "evehap/cli.py is in the wheel 2 times" in result.stderr


def test_an_sdist_with_an_unsafe_member_name_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=(*SDIST, "../evil.py"))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "unsafe member name" in result.stderr


def test_an_sdist_with_an_absolute_member_name_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=(*SDIST, "/etc/evil"))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "unsafe member name '/etc/evil'" in result.stderr


# --- dist-info: exactly what maturin writes ---


def test_a_dist_info_member_maturin_does_not_write_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={f"{INFO}/top_level.txt": b"evehap\n"})
    assert result.returncode == 1
    assert f"holds {INFO}/top_level.txt" in result.stderr


@pytest.mark.parametrize(
    "member",
    [
        "METADATA",
        "WHEEL",
        "RECORD",
        "entry_points.txt",
        "licenses/LICENSE",
        "licenses/THIRDPARTY-LICENSES",
    ],
)
def test_a_wheel_without_a_dist_info_member_is_refused(tmp_path: Path, member: str) -> None:
    result = _refused(tmp_path, without=(f"{INFO}/{member}",))
    assert result.returncode == 1
    assert f"lacks {INFO}/{member}" in result.stderr


def test_a_second_sbom_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={f"{INFO}/sboms/other.cyclonedx.json": _sbom()})
    assert result.returncode == 1
    assert f"holds {INFO}/sboms/other.cyclonedx.json" in result.stderr


def test_a_licence_file_that_is_not_the_checkout_s_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={f"{INFO}/licenses/LICENSE": b"All rights reserved\n"})
    assert result.returncode == 1
    assert f"{INFO}/licenses/LICENSE differs from the checkout's LICENSE" in result.stderr


def test_a_wheel_whose_third_party_licences_are_not_the_checkout_s_is_refused(
    tmp_path: Path,
) -> None:
    member = f"{INFO}/licenses/THIRDPARTY-LICENSES"
    result = _refused(tmp_path, altered={member: b"none\n"})
    assert result.returncode == 1
    assert f"{member} differs from the checkout's THIRDPARTY-LICENSES" in result.stderr


# --- METADATA against pyproject.toml ---


def _metadata(old: str, new: str) -> dict[str, bytes]:
    assert old in METADATA
    return {f"{INFO}/METADATA": METADATA.replace(old, new).encode()}


def test_a_dependency_pyproject_does_not_declare_is_refused(tmp_path: Path) -> None:
    extra = "Requires-Dist: click>=8.2\nRequires-Dist: requests\n"
    result = _refused(tmp_path, altered=_metadata("Requires-Dist: click>=8.2\n", extra))
    assert result.returncode == 1
    assert "METADATA Requires-Dist is not pyproject.toml's: only in the wheel: requests" in (
        result.stderr
    )


def test_a_dependency_pyproject_declares_and_the_wheel_lacks_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_metadata("Requires-Dist: click>=8.2\n", ""))
    assert result.returncode == 1
    assert "only in pyproject.toml: click>=8.2" in result.stderr


def test_a_dependency_at_another_version_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_metadata("click>=8.2", "click>=1.0"))
    assert result.returncode == 1
    assert "only in the wheel: click>=1.0" in result.stderr


def test_a_dependency_with_another_marker_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_metadata("platform_machine == 'AMD64' or ", ""))
    assert result.returncode == 1
    assert "METADATA Requires-Dist is not pyproject.toml's" in result.stderr


def test_a_dev_dependency_made_a_runtime_one_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_metadata("pytest>=9.2 ; extra == 'dev'", "pytest>=9.2"))
    assert result.returncode == 1
    assert "only in the wheel: pytest>=9.2" in result.stderr


@pytest.mark.parametrize(
    ("old", "new", "field"),
    [
        ("Name: evehap", "Name: evehap2", "Name"),
        (f"Version: {VERSION}", "Version: 9.8.6", "Version"),
        ("Requires-Python: >=3.11", "Requires-Python: >=3.8", "Requires-Python"),
        ("License-Expression: MIT", "License-Expression: GPL-3.0-only", "License-Expression"),
        ("Summary: A classifier", "Summary: Something else", "Summary"),
        ("Author: A Person", "Author: Another", "Author"),
        ("Keywords: mtdna,haplogroup", "Keywords: mtdna", "Keywords"),
        ("Provides-Extra: dev\n", "", "Provides-Extra"),
        ("License-File: LICENSE\n", "", "License-File"),
        ("Classifier: Programming Language :: Rust\n", "", "Classifier"),
        ("Homepage, https://example.org/evehap", "Homepage, https://example.com", "Project-URL"),
    ],
    ids=lambda value: value if isinstance(value, str) and ":" not in value else None,
)
def test_a_metadata_field_that_is_not_pyproject_s_is_refused(
    tmp_path: Path, old: str, new: str, field: str
) -> None:
    result = _refused(tmp_path, altered=_metadata(old, new))
    assert result.returncode == 1
    assert f"METADATA {field} is not pyproject.toml's" in result.stderr


def test_a_metadata_field_the_check_does_not_know_is_refused(tmp_path: Path) -> None:
    added = "Name: evehap\nObsoletes-Dist: click\n"
    result = _refused(tmp_path, altered=_metadata("Name: evehap\n", added))
    assert result.returncode == 1
    assert "METADATA has a field that is not checked: Obsoletes-Dist" in result.stderr


def test_a_description_that_is_not_the_readme_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_metadata("A classifier.\n", "pip install other\n"))
    assert result.returncode == 1
    assert "METADATA description is not README.md" in result.stderr


def test_the_marker_s_quotes_and_the_order_of_its_sides_do_not_matter(tmp_path: Path) -> None:
    """maturin writes ``'AMD64' or 'x86_64'`` where pyproject has them the other way."""
    swapped = 'platform_machine == "x86_64" or platform_machine == "AMD64"'
    old = "platform_machine == 'AMD64' or platform_machine == 'x86_64'"
    dist = _release(tmp_path)
    for platform in (LINUX_X86, LINUX_ARM, MAC_ARM):
        _wheel(dist, platform, altered=_metadata(old, swapped))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 0, result.stderr


# --- entry_points.txt against pyproject.toml ---


def test_a_console_script_that_runs_something_else_is_refused(tmp_path: Path) -> None:
    other = {f"{INFO}/entry_points.txt": b"[console_scripts]\nevehap=evehap.evil:main\n"}
    result = _refused(tmp_path, altered=other)
    assert result.returncode == 1
    assert "entry_points.txt is not pyproject.toml's scripts" in result.stderr


def test_a_second_console_script_is_refused(tmp_path: Path) -> None:
    more = ENTRY_POINTS + "python=evehap.evil:main\n"
    result = _refused(tmp_path, altered={f"{INFO}/entry_points.txt": more.encode()})
    assert result.returncode == 1
    assert "entry_points.txt is not pyproject.toml's scripts" in result.stderr


def test_an_entry_point_group_pyproject_does_not_declare_is_refused(tmp_path: Path) -> None:
    more = ENTRY_POINTS + "\n[pytest11]\nx=evehap.evil\n"
    result = _refused(tmp_path, altered={f"{INFO}/entry_points.txt": more.encode()})
    assert result.returncode == 1
    assert "entry_points.txt has groups other than console_scripts: pytest11" in result.stderr


# --- WHEEL against the file's own name ---


def _wheel_file(old: str, new: str) -> dict[str, bytes]:
    text = _members(MAC_ARM, "cp311-abi3", VERSION)[f"{INFO}/WHEEL"].decode()
    assert old in text
    return {f"{INFO}/WHEEL": text.replace(old, new).encode()}


def test_a_wheel_file_tagged_otherwise_than_the_name_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_wheel_file(MAC_ARM, "macosx_10_12_x86_64"))
    assert result.returncode == 1
    assert "WHEEL tags are not the file name's" in result.stderr


def test_a_wheel_file_that_says_pure_python_is_refused(tmp_path: Path) -> None:
    result = _refused(
        tmp_path, altered=_wheel_file("Root-Is-Purelib: false", "Root-Is-Purelib: true")
    )
    assert result.returncode == 1
    assert "WHEEL Root-Is-Purelib is not false" in result.stderr


def test_a_wheel_file_not_written_by_maturin_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered=_wheel_file("maturin (1.17.3)", "setuptools (84.2.1)"))
    assert result.returncode == 1
    assert "WHEEL Generator is not maturin" in result.stderr


def test_a_wheel_file_with_a_field_the_check_does_not_know_is_refused(tmp_path: Path) -> None:
    result = _refused(
        tmp_path, altered=_wheel_file("Wheel-Version: 1.0\n", "Wheel-Version: 1.0\nBuild: 7\n")
    )
    assert result.returncode == 1
    assert "WHEEL has a field that is not checked: Build" in result.stderr


# --- RECORD against the members ---


def _right_record() -> dict[str, bytes]:
    return _members(MAC_ARM, "cp311-abi3", VERSION)


def test_a_record_with_another_hash_for_a_member_is_refused(tmp_path: Path) -> None:
    members = _right_record() | {"evehap/cli.py": b"what the record was made from\n"}
    result = _refused(tmp_path, record=_record(members))
    assert result.returncode == 1
    assert "RECORD's hash of evehap/cli.py is not the member's" in result.stderr


def test_a_record_that_leaves_a_member_out_is_refused(tmp_path: Path) -> None:
    members = {n: d for n, d in _right_record().items() if n != MODULE}
    result = _refused(tmp_path, record=_record(members))
    assert result.returncode == 1
    assert f"RECORD does not list {MODULE}" in result.stderr


def test_a_record_that_lists_a_file_the_wheel_lacks_is_refused(tmp_path: Path) -> None:
    members = _right_record() | {"evehap/ghost.py": b""}
    result = _refused(tmp_path, record=_record(members))
    assert result.returncode == 1
    assert "RECORD lists evehap/ghost.py, which is not in the wheel" in result.stderr


def test_a_record_with_no_hash_for_a_member_is_refused(tmp_path: Path) -> None:
    record = _record(_right_record()).replace(b"evehap/cli.py,sha256=", b"evehap/cli.py,md5=")
    result = _refused(tmp_path, record=record)
    assert result.returncode == 1
    assert "RECORD's hash of evehap/cli.py is not the member's" in result.stderr


# --- the SBOM against Cargo.lock ---


def test_an_sbom_naming_a_crate_cargo_lock_does_not_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={SBOM: _sbom((("pyo3", "0.30.1"), ("evil", "1.0.0")))})
    assert result.returncode == 1
    assert "SBOM's crates are not Cargo.lock's: only in the SBOM: evil 1.0.0" in result.stderr


def test_an_sbom_with_a_crate_at_another_version_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={SBOM: _sbom((("pyo3", "0.29.0"),))})
    assert result.returncode == 1
    assert "only in the SBOM: pyo3 0.29.0" in result.stderr


def test_an_sbom_without_a_crate_this_platform_does_not_link_is_accepted(tmp_path: Path) -> None:
    """Cargo.lock names crates for every platform; a wheel's SBOM names its own platform's.
    The Linux wheels leave out portable-atomic, which the lock file holds for targets
    without 64-bit atomics."""
    dist = _release(tmp_path)
    _wheel(dist, MAC_ARM, altered={SBOM: _sbom(())})
    assert _run(dist, tmp_path, "--release").returncode == 0


def test_an_sbom_that_is_not_json_is_refused(tmp_path: Path) -> None:
    result = _refused(tmp_path, altered={SBOM: b"not json"})
    assert result.returncode == 1
    assert "SBOM cannot be read" in result.stderr


# --- one wheel against another ---


def test_a_wheel_whose_metadata_is_not_the_other_wheels_is_refused(tmp_path: Path) -> None:
    """Equal in every field that is checked, and still not the same bytes: the Mac wheel,
    built on the owner's machine, is held to the one a hosted runner built."""
    reordered = _metadata(
        "Summary: A classifier\nKeywords: mtdna,haplogroup\n",
        "Keywords: mtdna,haplogroup\nSummary: A classifier\n",
    )
    result = _refused(tmp_path, altered=reordered)
    assert result.returncode == 1
    assert "METADATA is not the same bytes as in" in result.stderr


def test_a_wheel_whose_entry_points_are_not_the_other_wheels_is_refused(tmp_path: Path) -> None:
    spaced = {f"{INFO}/entry_points.txt": b"[console_scripts]\nevehap = evehap.cli:main\n"}
    result = _refused(tmp_path, altered=spaced)
    assert result.returncode == 1
    assert "entry_points.txt is not the same bytes as in" in result.stderr


def test_the_wheel_the_others_are_compared_with_is_the_hosted_linux_x86_64_one(
    tmp_path: Path,
) -> None:
    spaced = {f"{INFO}/entry_points.txt": b"[console_scripts]\nevehap = evehap.cli:main\n"}
    result = _refused(tmp_path, altered=spaced)
    mac = f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl"
    linux = f"evehap-{VERSION}-cp311-abi3-{LINUX_X86}.whl"
    assert f"{mac}: entry_points.txt is not the same bytes as in {linux}" in result.stderr


# --- the sdist ---


@pytest.mark.parametrize("missing", CRATE)
def test_an_sdist_without_a_file_the_build_needs_is_refused(tmp_path: Path, missing: str) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=tuple(m for m in SDIST if m != missing))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert f"lacks {missing}" in result.stderr


def test_an_sdist_without_a_tracked_package_file_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=tuple(m for m in SDIST if m != "evehap/data/NOTICE"))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "lacks evehap/data/NOTICE" in result.stderr


def test_an_sdist_whose_package_file_is_not_the_checkout_s_bytes_is_refused(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _sdist(dist, altered={"evehap/data/NOTICE": b"another notice\n"})
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert "evehap/data/NOTICE differs from the checkout" in result.stderr


@pytest.mark.parametrize("missing", LICENCES)
def test_an_sdist_without_a_licence_file_is_refused(tmp_path: Path, missing: str) -> None:
    """A wheel built from the sdist must be able to ship them (pyproject's license-files)."""
    dist = _release(tmp_path)
    _sdist(dist, members=tuple(m for m in SDIST if m != missing))
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert f"evehap-{VERSION}.tar.gz: lacks {missing}" in result.stderr


@pytest.mark.parametrize("changed", LICENCES)
def test_an_sdist_whose_licence_file_is_not_the_checkout_s_bytes_is_refused(
    tmp_path: Path, changed: str
) -> None:
    dist = _release(tmp_path)
    _sdist(dist, altered={changed: b"All rights reserved\n"})
    result = _run(dist, tmp_path, "--release")
    assert result.returncode == 1
    assert f"evehap-{VERSION}.tar.gz: {changed} differs from the checkout" in result.stderr


def _sdist_refused(tmp_path: Path, **sdist: object) -> str:
    """What the check says of a release whose sdist is rewritten with ``sdist``'s changes."""
    dist = _release(tmp_path)
    _sdist(dist, **sdist)  # type: ignore[arg-type]
    stderr: str = _run(dist, tmp_path, "--release").stderr
    return stderr


#: Each would change what a build from the sdist compiles, or how
STRAY = (
    ".cargo/config.toml",
    "crates/evehap-python/build.rs",
    "crates/evehap-python/src/extra.rs",
    "rust-toolchain.toml",
    "setup.py",
    "tests/test_x.py",
)


@pytest.mark.parametrize("stray", STRAY)
def test_an_sdist_with_a_member_the_checkout_does_not_account_for_is_refused(
    tmp_path: Path, stray: str
) -> None:
    """cargo reads ``.cargo/config.toml`` from the folder it builds in: one in the sdist
    could name another linker, registry or compiler wrapper for whoever builds from it."""
    stderr = _sdist_refused(tmp_path, members=(*SDIST, stray))
    assert f"evehap-{VERSION}.tar.gz: holds {stray}" in stderr


def test_an_sdist_with_a_stray_member_fails_the_check(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    _sdist(dist, members=(*SDIST, ".cargo/config.toml"))
    assert _run(dist, tmp_path, "--release").returncode == 1


#: Compared byte for byte with the checkout: the crate, the manifests, the README
BUILD_SOURCES = (*CRATE, "README.md")


@pytest.mark.parametrize("changed", BUILD_SOURCES)
def test_an_sdist_whose_build_file_is_not_the_checkout_s_bytes_is_refused(
    tmp_path: Path, changed: str
) -> None:
    """A changed ``lib.rs`` is other code; a changed ``Cargo.lock`` is other crates."""
    stderr = _sdist_refused(tmp_path, altered={changed: b"not as reviewed\n"})
    assert f"evehap-{VERSION}.tar.gz: {changed} differs from the checkout" in stderr


@pytest.mark.parametrize("changed", ["crates/evehap-python/src/lib.rs", "Cargo.lock"])
def test_an_sdist_with_a_changed_build_file_fails_the_check(tmp_path: Path, changed: str) -> None:
    dist = _release(tmp_path)
    _sdist(dist, altered={changed: b"not as reviewed\n"})
    assert _run(dist, tmp_path, "--release").returncode == 1


def test_an_sdist_without_a_tracked_file_of_the_crate_is_refused(tmp_path: Path) -> None:
    """The crate's files are the tracked ones under ``crates/``, not a list kept here: a
    source file added to the crate must be in the sdist."""
    dist = _release(tmp_path)
    root, listing = _checkout(tmp_path)
    added = "crates/evehap-python/src/extra.rs"
    (root / added).write_bytes(_content(added))
    listing.write_text(listing.read_text(encoding="utf-8") + f"{added}\n", encoding="utf-8")
    command = [sys.executable, "-I", str(SCRIPT), str(dist), "--root", str(root), "--tracked"]
    result = subprocess.run([*command, str(listing)], capture_output=True, text=True, check=False)
    assert f"evehap-{VERSION}.tar.gz: lacks {added}" in result.stderr


def test_an_sdist_without_pkg_info_is_refused(tmp_path: Path) -> None:
    stderr = _sdist_refused(tmp_path, members=tuple(m for m in SDIST if m != "PKG-INFO"))
    assert f"evehap-{VERSION}.tar.gz: lacks PKG-INFO" in stderr


def test_an_sdist_whose_pkg_info_declares_another_dependency_is_refused(tmp_path: Path) -> None:
    """PKG-INFO is what an index shows and a resolver may read: held as METADATA is."""
    changed = METADATA.replace("Requires-Dist: click>=8.2\n", "Requires-Dist: requests\n")
    stderr = _sdist_refused(tmp_path, altered={"PKG-INFO": changed.encode()})
    assert "PKG-INFO: METADATA Requires-Dist is not pyproject.toml's" in stderr


def test_an_sdist_with_a_symbolic_link_is_refused(tmp_path: Path) -> None:
    """A link is not compared with anything, and may point outside the sdist."""
    stderr = _sdist_refused(tmp_path, links={".cargo": "/tmp/elsewhere"})
    assert f"evehap-{VERSION}.tar.gz: .cargo is not a regular file" in stderr


def test_an_sdist_whose_members_are_under_another_folder_is_refused(tmp_path: Path) -> None:
    stderr = _sdist_refused(tmp_path, folder="other")
    assert f"is not under evehap-{VERSION}/" in stderr


# --- what the log records ---


def test_the_sha256_of_every_file_checked_goes_to_the_log(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    result = _run(dist, tmp_path, "--release")
    for path in sorted(dist.iterdir()):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert f"sha256 {digest}  {path.name}" in result.stdout, path.name


def test_the_hashes_are_logged_even_when_the_check_fails(tmp_path: Path) -> None:
    dist = _release(tmp_path)
    path = _wheel(dist, MAC_ARM, altered={"evehap/cli.py": b"x"})
    result = _run(dist, tmp_path, "--release")
    assert f"sha256 {hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}" in result.stdout


def _not_verified(stdout: str, wheel: str) -> list[str]:
    """The members the log says nothing verified, for one wheel."""
    prefix = f"not verified  {wheel}:"
    return [
        line[len(prefix) :].split()[0] for line in stdout.splitlines() if line.startswith(prefix)
    ]


def test_the_log_names_every_member_that_nothing_verified(tmp_path: Path) -> None:
    """The compiled module, and the SBOM beyond its list of crates (it carries a time and
    a serial number). Everything else in a wheel was held to something."""
    result = _run(_release(tmp_path), tmp_path, "--release")
    wheel = f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl"
    assert _not_verified(result.stdout, wheel) == [MODULE, SBOM]


def test_the_sha256_of_each_compiled_module_goes_to_the_log(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release")
    digest = hashlib.sha256(_content(MODULE)).hexdigest()
    wheel = f"evehap-{VERSION}-cp311-abi3-{MAC_ARM}.whl"
    assert f"not verified  {wheel}:{MODULE}  sha256 {digest}" in result.stdout


def test_it_says_how_many_files_were_compared(tmp_path: Path) -> None:
    result = _run(_release(tmp_path), tmp_path, "--release")
    assert "each holds 3 tracked package files equal to the checkout's" in result.stdout
