"""Check the files a build made before they are tested or uploaded (TASKS.md R11).

The Mac wheel is built on a standing machine, so nothing in a wheel is taken on trust that
can be held to something. Every wheel in DIST must be an ``abi3`` wheel for Python 3.11 on,
of the same version as the others and the sdist, and hold exactly:

- the package's tracked files, each equal to the checkout's byte for byte (maturin ships
  every file under ``evehap/`` that git does not ignore, so a stray file there, or an
  ignore rule that names a tracked one, would change the wheel unseen);
- the compiled module ``evehap/_core.abi3.so``, the one file compared with nothing;
- the ``dist-info`` members maturin writes and no other: METADATA, whose every field and
  description are held to ``pyproject.toml`` and the README; ``entry_points.txt``, held to
  pyproject's scripts; the licence files, held to the checkout's; WHEEL, held to the
  file's own name; RECORD, held to the members' hashes; and one SBOM, whose crates are held
  to ``Cargo.lock`` (it also carries a time and a serial number, so it is not compared
  whole).

No member name may hold ``..``, a backslash or an absolute path, or appear twice. Where DIST
has several wheels, each one's METADATA and ``entry_points.txt`` must be the same bytes as
the manylinux x86_64 wheel's, which a hosted runner built.

An sdist must hold, under ``evehap-VERSION/``, exactly: the tracked package files,
pyproject's licence files, the README, and what a build needs (the crate's tracked files,
both Cargo manifests, ``Cargo.lock`` and ``pyproject.toml``), each with the checkout's
bytes; and PKG-INFO, held to ``pyproject.toml`` as a wheel's METADATA is. Any other member
is refused (a ``.cargo/config.toml`` there would configure the build of whoever installs
from source), and so is a member that is not a regular file.

With ``--release`` DIST must be exactly what is uploaded: one sdist and one wheel for each
of manylinux x86_64, manylinux aarch64 and macOS arm64. A plain ``linux_x86_64`` wheel,
which PyPI refuses, is an error there.

The sha256 of every wheel and sdist is printed, and a ``not verified`` line for each member
that nothing verified. The checkout is the current directory, or ``--root``. The tracked
files are ``git ls-files evehap crates`` there, or the lines of the file given with
``--tracked``.
Every problem found is printed to stderr. It needs nothing but Python 3.11's own library.

Usage: python .github/scripts/check_dist.py DIST [--release] [--version X.Y.Z] [--root DIR]
           [--tracked FILE]
"""

from __future__ import annotations

import argparse
import base64
import configparser
import email.parser
import hashlib
import json
import re
import subprocess
import sys
import tarfile
import tomllib
import zipfile
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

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
#: The wheel a hosted runner builds, which the others' METADATA and entry points must equal
REFERENCE_PLATFORM = RELEASE_PLATFORMS["manylinux x86_64"]
CRATES = "crates"
#: What an sdist must hold for a build, beside the package; with these, every tracked file
#: under crates/
BUILD_FILES = (
    "pyproject.toml",
    "Cargo.toml",
    "Cargo.lock",
    "crates/evehap-python/Cargo.toml",
    "crates/evehap-python/src/lib.rs",
)
SBOM = "sboms/evehap-python.cyclonedx.json"
#: An sdist's copy of the metadata; maturin writes the same bytes as a wheel's METADATA
PKG_INFO = "PKG-INFO"
#: Written by maturin and not from pyproject: the format's version and the README's type
FIXED_FIELDS = ("Metadata-Version", "Description-Content-Type")
UNSAFE_NAME = re.compile(r"(^|/)\.\.(/|$)|\\|^/|^[A-Za-z]:")


@dataclass(frozen=True)
class Checkout:
    """What the built files are held to."""

    tracked: dict[str, bytes]
    project: dict[str, Any]
    readme: str
    licences: dict[str, bytes]
    crates: frozenset[str]
    #: What an sdist is built from beside the package: the crate, the manifests, the README
    build: dict[str, bytes]


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_checkout(root: Path, listing: Path | None) -> Checkout:
    """The checkout at ``root``; the tracked names of the package and of the crate are
    from ``listing``, or git."""
    if listing is not None:
        text = listing.read_text(encoding="utf-8")
    else:
        text = subprocess.run(
            ["git", "ls-files", PACKAGE, CRATES],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
        ).stdout
    listed = sorted(filter(None, text.splitlines()))
    names = [name for name in listed if name.startswith(f"{PACKAGE}/")]
    build = {*BUILD_FILES, *(name for name in listed if name.startswith(f"{CRATES}/"))}
    if not names:
        raise ValueError(f"no tracked file under {PACKAGE}/: run from the checkout's root")
    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    lock = tomllib.loads((root / "Cargo.lock").read_text(encoding="utf-8"))
    # every crate but the workspace's own, which has no source in the lockfile
    crates = {f"{p['name']} {p['version']}" for p in lock["package"] if "source" in p}
    return Checkout(
        tracked={name: (root / name).read_bytes() for name in names},
        project=project,
        readme=(root / project["readme"]).read_text(encoding="utf-8"),
        licences={name: (root / name).read_bytes() for name in project["license-files"]},
        crates=frozenset(crates),
        build={name: (root / name).read_bytes() for name in sorted({*build, project["readme"]})},
    )


def name_problems(archive: str, names: list[str]) -> list[str]:
    """Member names that could land outside the package, or that appear twice."""
    problems = [f"{archive}: unsafe member name {n!r}" for n in names if UNSAFE_NAME.search(n)]
    problems += [
        f"{archive}: {name} is in the wheel {count} times"
        for name, count in sorted(Counter(names).items())
        if count > 1
    ]
    return problems


def differing(archive: str, held: dict[str, bytes], tracked: dict[str, bytes]) -> list[str]:
    """The tracked files that ``held`` has with other bytes than the checkout's."""
    return [
        f"{archive}: {member} differs from the checkout"
        for member, data in sorted(tracked.items())
        if member in held and held[member] != data
    ]


def requirement(text: str) -> str:
    """A requirement in one spelling: no spaces, single quotes, and the sides of each
    ``or`` and ``and`` of its marker in order. pyproject and maturin differ in all three."""
    spec, _, marker = text.partition(";")
    spec = re.sub(r"\s+", "", spec)
    if not marker.strip():
        return spec
    alternatives = []
    for alternative in re.split(r"\s+or\s+", marker.strip().replace('"', "'")):
        terms = sorted(re.sub(r"\s+", "", term) for term in re.split(r"\s+and\s+", alternative))
        alternatives.append(" and ".join(terms))
    return f"{spec}; {' or '.join(sorted(alternatives))}"


def declared_requirements(project: dict[str, Any]) -> list[str]:
    """pyproject's dependencies and extras as METADATA's Requires-Dist states them."""
    requires = [requirement(r) for r in project.get("dependencies", [])]
    for extra, requirements in project.get("optional-dependencies", {}).items():
        for text in requirements:
            spec, _, marker = text.partition(";")
            own = f"({marker.strip()}) and " if marker.strip() else ""
            requires.append(requirement(f"{spec}; {own}extra == '{extra}'"))
    return requires


def declared_metadata(project: dict[str, Any], version: str) -> dict[str, list[str]]:
    """The METADATA fields ``pyproject.toml`` asks for, in one spelling."""
    return {
        "Name": [project["name"]],
        "Version": [version],
        "Summary": [project["description"]],
        "Author": [", ".join(a["name"] for a in project.get("authors", []))],
        "Keywords": [",".join(project.get("keywords", []))],
        "License-Expression": [project["license"]],
        "Requires-Python": [project["requires-python"]],
        "Classifier": sorted(project.get("classifiers", [])),
        "Requires-Dist": sorted(declared_requirements(project)),
        "Provides-Extra": sorted(project.get("optional-dependencies", {})),
        "License-File": sorted(project["license-files"]),
        "Project-URL": sorted(f"{k}, {v}" for k, v in project.get("urls", {}).items()),
    }


def how_they_differ(found: list[str], wanted: list[str], theirs: str, ours: str) -> str:
    """How two lists differ, for a message."""
    parts = []
    if only := sorted(set(found) - set(wanted)):
        parts.append(f"only in {theirs}: {', '.join(only)}")
    if only := sorted(set(wanted) - set(found)):
        parts.append(f"only in {ours}: {', '.join(only)}")
    return "; ".join(parts) or f"{found} against {wanted}"


def metadata_problems(text: str, checkout: Checkout, version: str) -> list[str]:
    """Every METADATA field and the description, against pyproject.toml and the README."""
    message = email.parser.Parser().parsestr(text)
    declared = declared_metadata(checkout.project, version)
    problems = [
        f"METADATA has a field that is not checked: {field}"
        for field in sorted(set(message.keys()) - set(declared) - set(FIXED_FIELDS))
    ]
    for field, wanted in declared.items():
        found = [str(value) for value in message.get_all(field, [])]
        if field == "Requires-Dist":
            found = [requirement(value) for value in found]
        if sorted(found) != wanted:
            differ = how_they_differ(found, wanted, "the wheel", "pyproject.toml")
            problems.append(f"METADATA {field} is not pyproject.toml's: {differ}")
    if str(message.get_payload()).strip() != checkout.readme.strip():
        problems.append(f"METADATA description is not {checkout.project['readme']}")
    return problems


def entry_point_problems(text: str, project: dict[str, Any]) -> list[str]:
    """``entry_points.txt`` against pyproject's scripts: one group, the same commands."""
    parser = configparser.ConfigParser(delimiters=("=",), interpolation=None)
    parser.optionxform = str  # type: ignore[assignment,method-assign]
    try:
        parser.read_string(text)
    except configparser.Error as e:
        return [f"entry_points.txt cannot be read: {e}"]
    problems = []
    if others := sorted(set(parser.sections()) - {"console_scripts"}):
        problems.append(f"entry_points.txt has groups other than console_scripts: {others[0]}")
    scripts = dict(parser["console_scripts"]) if parser.has_section("console_scripts") else {}
    if scripts != project.get("scripts", {}):
        problems.append(f"entry_points.txt is not pyproject.toml's scripts: {scripts}")
    return problems


def wheel_file_problems(text: str, python: str, platform: str) -> list[str]:
    """WHEEL against the file's own name."""
    message = email.parser.Parser().parsestr(text)
    known = {"Wheel-Version", "Generator", "Root-Is-Purelib", "Tag"}
    problems = [
        f"WHEEL has a field that is not checked: {field}"
        for field in sorted(set(message.keys()) - known)
    ]
    if sorted(message.get_all("Tag", [])) != sorted(f"{python}-{p}" for p in platform.split(".")):
        problems.append(f"WHEEL tags are not the file name's: {message.get_all('Tag', [])}")
    if message.get("Root-Is-Purelib") != "false":
        problems.append("WHEEL Root-Is-Purelib is not false")
    if not str(message.get("Generator", "")).startswith("maturin "):
        problems.append(f"WHEEL Generator is not maturin: {message.get('Generator')}")
    if message.get("Wheel-Version") != "1.0":
        problems.append(f"WHEEL Wheel-Version is not 1.0: {message.get('Wheel-Version')}")
    return problems


def record_problems(text: str, members: dict[str, bytes], record_name: str) -> list[str]:
    """RECORD against the members: each listed with its sha256, and no other."""
    listed = {}
    for line in filter(None, text.splitlines()):
        name, _, digest = line.rpartition(",")[0].rpartition(",")
        listed[name] = digest
    problems = []
    for name, data in sorted(members.items()):
        if name == record_name:
            continue
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
        if name not in listed:
            problems.append(f"RECORD does not list {name}")
        elif listed[name] != f"sha256={digest}":
            problems.append(f"RECORD's hash of {name} is not the member's")
    problems += [
        f"RECORD lists {name}, which is not in the wheel"
        for name in sorted(set(listed) - set(members))
    ]
    return problems


def sbom_problems(data: bytes, crates: frozenset[str]) -> list[str]:
    """Every crate the SBOM names is one of Cargo.lock's, at its version.

    The lock file names crates for every platform and a wheel's SBOM names its own
    platform's, so a crate the SBOM leaves out is no problem: the Linux wheels leave out
    portable-atomic, which is locked for targets without 64-bit atomics."""
    try:
        found = [f"{c['name']} {c['version']}" for c in json.loads(data)["components"]]
    except (ValueError, KeyError, TypeError) as e:
        return [f"SBOM cannot be read: {e!r}"]
    if not (extra := sorted(set(found) - crates)):
        return []
    return [f"SBOM's crates are not Cargo.lock's: only in the SBOM: {', '.join(extra)}"]


def dist_info_problems(
    held: dict[str, bytes], info: str, checkout: Checkout, match: re.Match[str]
) -> list[str]:
    """What is wrong inside one wheel's dist-info, each member against what it is held to."""
    problems = []
    for licence, data in checkout.licences.items():
        member = f"{info}/licenses/{licence}"
        if member in held and held[member] != data:
            problems.append(f"{member} differs from the checkout's {licence}")
    if f"{info}/METADATA" in held:
        text = held[f"{info}/METADATA"].decode("utf-8")
        problems += metadata_problems(text, checkout, match["version"])
    if f"{info}/entry_points.txt" in held:
        text = held[f"{info}/entry_points.txt"].decode("utf-8")
        problems += entry_point_problems(text, checkout.project)
    if f"{info}/WHEEL" in held:
        text = held[f"{info}/WHEEL"].decode("utf-8")
        problems += wheel_file_problems(text, match["python"], match["platform"])
    if f"{info}/RECORD" in held:
        text = held[f"{info}/RECORD"].decode("utf-8")
        problems += record_problems(text, held, f"{info}/RECORD")
    if f"{info}/{SBOM}" in held:
        problems += sbom_problems(held[f"{info}/{SBOM}"], checkout.crates)
    return problems


def read_wheel(path: Path) -> tuple[list[str], dict[str, bytes]]:
    """A wheel's member names as written, and the bytes under each name."""
    with zipfile.ZipFile(path) as wheel:
        names = [info.filename for info in wheel.infolist() if not info.is_dir()]
        return names, {name: wheel.read(name) for name in names}


def expected_members(checkout: Checkout, info: str) -> set[str]:
    """Every member a wheel must hold, and the only ones it may."""
    expected = set(checkout.tracked) | {MODULE, f"{info}/{SBOM}"}
    expected |= {f"{info}/{name}" for name in ("METADATA", "WHEEL", "RECORD", "entry_points.txt")}
    return expected | {f"{info}/licenses/{name}" for name in checkout.licences}


def wheel_problems(path: Path, checkout: Checkout) -> list[str]:
    """What is wrong with one wheel. Prints a line for each member nothing verified."""
    match = WHEEL.fullmatch(path.name)
    assert match is not None
    problems = []
    if match["python"] != PYTHON_TAG:
        problems.append(f"tagged {match['python']}, not {PYTHON_TAG}")
    names, held = read_wheel(path)
    info = f"{PACKAGE}-{match['version']}.dist-info"
    expected = expected_members(checkout, info)
    problems += [f"lacks {name}" for name in sorted(expected - set(held))]
    problems += [f"holds {name}" for name in sorted(set(held) - expected)]
    problems += dist_info_problems(held, info, checkout, match)
    reasons = {MODULE: "compiled", f"{info}/{SBOM}": "only its crates, against Cargo.lock"}
    for name, why in reasons.items():
        if name in held:
            print(f"not verified  {path.name}:{name}  sha256 {sha256(held[name])}  ({why})")
    named = [f"{path.name}: {problem}" for problem in problems]
    return name_problems(path.name, names) + named + differing(path.name, held, checkout.tracked)


def read_sdist(path: Path) -> tuple[list[str], dict[str, bytes], list[str]]:
    """An sdist's member names as written, the bytes of each regular file under its name
    without the top folder, and the members that are neither a file nor a folder."""
    names, held, odd = [], {}, []
    with tarfile.open(path) as sdist:
        for member in sdist.getmembers():
            names.append(member.name)
            inside = member.name.split("/", 1)[-1]
            if member.isfile():
                extracted = sdist.extractfile(member)
                held[inside] = extracted.read() if extracted else b""
            elif not member.isdir():
                odd.append(inside)
    return names, held, odd


def sdist_problems(path: Path, checkout: Checkout) -> list[str]:
    """What is wrong with one sdist: a member outside its folder, one that is not a regular
    file, one the checkout does not account for, one that is missing, one with other bytes
    than the checkout's, and a PKG-INFO that is not pyproject.toml's."""
    match = SDIST.fullmatch(path.name)
    assert match is not None
    top = f"{PACKAGE}-{match['version']}"
    names, held, odd = read_sdist(path)
    compared = checkout.tracked | checkout.licences | checkout.build
    expected = set(compared) | {PKG_INFO}
    problems = [f"{n} is not under {top}/" for n in names if n != top and n.split("/")[0] != top]
    problems += [f"{name} is not a regular file" for name in sorted(odd)]
    problems += [f"lacks {name}" for name in sorted(expected - set(held))]
    problems += [f"holds {name}" for name in sorted(set(held) - expected)]
    if PKG_INFO in held:
        text = held[PKG_INFO].decode("utf-8")
        found = metadata_problems(text, checkout, match["version"])
        problems += [f"{PKG_INFO}: {problem}" for problem in found]
    named = [f"{path.name}: {problem}" for problem in problems]
    return name_problems(path.name, names) + named + differing(path.name, held, compared)


def platform_of(path: Path) -> str:
    match = WHEEL.fullmatch(path.name)
    assert match is not None
    return match["platform"]


def release_problems(wheels: list[Path], sdists: list[Path]) -> list[str]:
    """What keeps the wheels and sdists from being exactly what a release uploads."""
    problems = []
    if len(sdists) != 1:
        problems.append(f"no sdist, or more than one: {[p.name for p in sdists]}")
    for name, pattern in RELEASE_PLATFORMS.items():
        matching = [p.name for p in wheels if pattern.fullmatch(platform_of(p))]
        if len(matching) != 1:
            problems.append(f"no wheel for {name}, or more than one: {matching}")
    for path in wheels:
        platform = platform_of(path)
        if not any(pattern.fullmatch(platform) for pattern in RELEASE_PLATFORMS.values()):
            problems.append(f"{path.name}: {platform} is not a platform a release uploads")
    return problems


def between_wheels_problems(wheels: list[Path]) -> list[str]:
    """Each wheel's METADATA and entry points against the hosted manylinux x86_64 wheel's
    (the first wheel's, where there is none), byte for byte."""
    if len(wheels) < 2:
        return []
    reference = next((p for p in wheels if REFERENCE_PLATFORM.fullmatch(platform_of(p))), wheels[0])
    problems = []
    for member in ("METADATA", "entry_points.txt"):
        contents = {}
        for path in wheels:
            held = read_wheel(path)[1]
            contents[path] = next((d for n, d in held.items() if n.endswith(f"/{member}")), None)
        problems += [
            f"{path.name}: {member} is not the same bytes as in {reference.name}"
            for path, data in contents.items()
            if data != contents[reference]
        ]
    return problems


def version_problems(wheels: list[Path], sdists: list[Path], version: str | None) -> list[str]:
    """Files whose name states another version than the one asked for, or than the
    sdist's (the first wheel's, where there is none)."""
    versions = {p.name: m["version"] for p in wheels if (m := WHEEL.fullmatch(p.name))}
    versions |= {p.name: m["version"] for p in sdists if (m := SDIST.fullmatch(p.name))}
    first = (sdists or wheels)[0].name
    wanted = version if version is not None else versions[first]
    return [
        f"{n}: version {found}, not {wanted}" for n, found in versions.items() if found != wanted
    ]


def problems_in(dist: Path, checkout: Checkout, release: bool, version: str | None) -> list[str]:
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
    problems += version_problems(wheels, sdists, version)
    if release:
        problems += release_problems(wheels, sdists)
    for wheel in wheels:
        problems += wheel_problems(wheel, checkout)
    problems += between_wheels_problems(wheels)
    for sdist in sdists:
        problems += sdist_problems(sdist, checkout)
    if not problems:
        stated = WHEEL.fullmatch(wheels[0].name) if wheels else SDIST.fullmatch(sdists[0].name)
        assert stated is not None
        count = len(checkout.tracked)
        print(f"{len(sdists)} sdist and {len(wheels)} wheels of {PACKAGE} {stated['version']}")
        print(f"each holds {count} tracked package files equal to the checkout's, byte for byte;")
        print("each wheel's dist-info is held to pyproject.toml, the checkout and Cargo.lock;")
        print(f"each sdist holds those, {len(checkout.build)} build files and the licence files,")
        print("equal to the checkout's, a PKG-INFO held to pyproject.toml, and no other member")
    return problems


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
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
        checkout = read_checkout(args.root, args.tracked)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as e:
        print(f"cannot read the checkout at {args.root}: {e}", file=sys.stderr)
        return 1
    problems = problems_in(args.dist, checkout, args.release, args.version)
    for problem in problems:
        print(problem, file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
