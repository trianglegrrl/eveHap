"""Check the files a build made before they are tested or uploaded (TASKS.md R11).

Every wheel in DIST must be an ``abi3`` wheel for Python 3.11 on, of the same version as the
others and the sdist, holding the package's tracked files and the compiled module
``evehap/_core.abi3.so`` and nothing else. maturin ships every file under ``evehap/`` that
git does not ignore, so a stray file there, or an ignore rule that names a tracked one,
would change the wheel unseen. An sdist must hold the tracked package files and what a
build needs: the crate, both Cargo files and ``pyproject.toml``.

Each tracked package file in a wheel or an sdist must also equal the checkout's, byte for
byte: the Mac wheel is built on a standing machine (TASKS.md R11), and this leaves the
compiled module as the one file of a wheel that nothing here verifies. The sha256 of every
wheel, sdist and compiled module is printed, so the log records what was uploaded.

With ``--release`` DIST must be exactly what is uploaded: one sdist and one wheel for each
of manylinux x86_64, manylinux aarch64 and macOS arm64. A plain ``linux_x86_64`` wheel,
which PyPI refuses, is an error there.

The checkout is the current directory, or ``--root``. The tracked files are ``git ls-files
evehap`` there, or the lines of the file given with ``--tracked``. Every problem found is
printed to stderr.

Usage: python .github/scripts/check_dist.py DIST [--release] [--version X.Y.Z] [--root DIR]
           [--tracked FILE]
"""

from __future__ import annotations

import argparse
import hashlib
import re
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

PACKAGE = "evehap"
MODULE = f"{PACKAGE}/_core.abi3.so"
#: One wheel serves every Python from 3.11 (pyproject's requires-python)
PYTHON_TAG = "cp311-abi3"
WHEEL = re.compile(
    rf"{PACKAGE}-(?P<version>[^-]+)-(?P<python>[^-]+-[^-]+)-(?P<platform>[^-]+)\.whl"
)
SDIST = re.compile(rf"{PACKAGE}-(?P<version>.+)\.tar\.gz")
#: The platforms a release uploads a wheel for, each by what its platform tag must match
RELEASE_PLATFORMS = {
    "manylinux x86_64": re.compile(r"manylinux\S*_x86_64"),
    "manylinux aarch64": re.compile(r"manylinux\S*_aarch64"),
    "macOS arm64": re.compile(r"macosx_\d+_\d+_arm64"),
}
#: What an sdist must hold for a build, beside the package
BUILD_FILES = (
    "pyproject.toml",
    "Cargo.toml",
    "Cargo.lock",
    "crates/evehap-python/Cargo.toml",
    "crates/evehap-python/src/lib.rs",
)


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def tracked_package_files(root: Path, listing: Path | None) -> dict[str, bytes]:
    """The package's tracked files and their bytes in the checkout at ``root``; the names
    are from ``listing``, or from git."""
    if listing is not None:
        text = listing.read_text(encoding="utf-8")
    else:
        text = subprocess.run(
            ["git", "ls-files", PACKAGE], cwd=root, capture_output=True, text=True, check=True
        ).stdout
    names = sorted(filter(None, text.splitlines()))
    if not names:
        raise ValueError(f"no tracked file under {PACKAGE}/: run from the checkout's root")
    return {name: (root / name).read_bytes() for name in names}


def differing(name: str, held: dict[str, bytes], tracked: dict[str, bytes]) -> list[str]:
    """The tracked files that ``held`` has with other bytes than the checkout's."""
    return [
        f"{name}: {member} differs from the checkout"
        for member, data in sorted(tracked.items())
        if member in held and held[member] != data
    ]


def wheel_problems(path: Path, tracked: dict[str, bytes]) -> list[str]:
    """What is wrong with one wheel's tags and members. Prints the compiled module's sha256."""
    match = WHEEL.fullmatch(path.name)
    assert match is not None
    problems = []
    if match["python"] != PYTHON_TAG:
        problems.append(f"{path.name}: tagged {match['python']}, not {PYTHON_TAG}")
    metadata = f"{PACKAGE}-{match['version']}.dist-info/"
    with zipfile.ZipFile(path) as wheel:
        names = [n for n in wheel.namelist() if not n.endswith("/") and not n.startswith(metadata)]
        held = {name: wheel.read(name) for name in names}
    expected = set(tracked) | {MODULE}
    problems += [f"{path.name}: lacks {name}" for name in sorted(expected - set(held))]
    problems += [f"{path.name}: holds {name}" for name in sorted(set(held) - expected)]
    problems += differing(path.name, held, tracked)
    if MODULE in held:
        print(f"sha256 {sha256(held[MODULE])}  {path.name}:{MODULE} (compiled, not compared)")
    return problems


def sdist_problems(path: Path, tracked: dict[str, bytes]) -> list[str]:
    """What an sdist lacks of the package and of the files a build needs, and which package
    files it holds with other bytes. maturin rewrites the manifests, so those are not
    compared."""
    held = {}
    with tarfile.open(path) as sdist:
        for member in sdist.getmembers():
            name = member.name.split("/", 1)[-1]
            if member.isfile():
                extracted = sdist.extractfile(member)
                held[name] = extracted.read() if extracted is not None else b""
    expected = set(tracked) | set(BUILD_FILES)
    problems = [f"{path.name}: lacks {name}" for name in sorted(expected - set(held))]
    return problems + differing(path.name, held, tracked)


def release_problems(wheels: list[Path], sdists: list[Path]) -> list[str]:
    """What keeps the wheels and sdists from being exactly what a release uploads."""
    problems = []
    if len(sdists) != 1:
        problems.append(f"no sdist, or more than one: {[p.name for p in sdists]}")
    platforms = {path: WHEEL.fullmatch(path.name)["platform"] for path in wheels}  # type: ignore[index]
    for name, pattern in RELEASE_PLATFORMS.items():
        matching = [p.name for p, platform in platforms.items() if pattern.fullmatch(platform)]
        if len(matching) != 1:
            problems.append(f"no wheel for {name}, or more than one: {matching}")
    for path, platform in platforms.items():
        if not any(pattern.fullmatch(platform) for pattern in RELEASE_PLATFORMS.values()):
            problems.append(f"{path.name}: {platform} is not a platform a release uploads")
    return problems


def problems_in(
    dist: Path, tracked: dict[str, bytes], release: bool, version: str | None
) -> list[str]:
    """Every problem with the files in ``dist``. Prints each file's sha256."""
    files = sorted(p for p in dist.iterdir() if p.is_file() and p.name != ".gitignore")
    for path in files:
        print(f"sha256 {sha256(path.read_bytes())}  {path.name}")
    wheels = [p for p in files if WHEEL.fullmatch(p.name)]
    sdists = [p for p in files if SDIST.fullmatch(p.name)]
    if not wheels and not sdists:
        return [f"{dist}: nothing to check, no wheel and no sdist"]
    problems = [
        f"{p.name}: neither a wheel nor an sdist of {PACKAGE}"
        for p in files
        if p not in wheels and p not in sdists
    ]
    versions = {p.name: WHEEL.fullmatch(p.name)["version"] for p in wheels}  # type: ignore[index]
    versions |= {p.name: SDIST.fullmatch(p.name)["version"] for p in sdists}  # type: ignore[index]
    wanted = version if version is not None else sorted(versions.values())[0]
    problems += [
        f"{name}: version {found}, not {wanted}"
        for name, found in versions.items()
        if found != wanted
    ]
    if release:
        problems += release_problems(wheels, sdists)
    for wheel in wheels:
        problems += wheel_problems(wheel, tracked)
    for sdist in sdists:
        problems += sdist_problems(sdist, tracked)
    if not problems:
        print(f"{len(sdists)} sdist and {len(wheels)} wheels of {PACKAGE} {wanted}")
        print(f"each holds {len(tracked)} tracked package files equal to the checkout's, byte for")
        print(f"byte; each wheel also holds {MODULE}, which is compared with nothing")
    return problems


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("dist", type=Path)
    parser.add_argument("--release", action="store_true")
    parser.add_argument("--version")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--tracked", type=Path)
    args = parser.parse_args(argv[1:])
    if not args.dist.is_dir():
        print(f"{args.dist} is not a directory", file=sys.stderr)
        return 1
    try:
        tracked = tracked_package_files(args.root, args.tracked)
    except (OSError, ValueError, subprocess.CalledProcessError) as e:
        print(f"cannot list the tracked package files: {e}", file=sys.stderr)
        return 1
    problems = problems_in(args.dist, tracked, args.release, args.version)
    for problem in problems:
        print(problem, file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
