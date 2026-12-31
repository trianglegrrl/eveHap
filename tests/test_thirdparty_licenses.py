"""THIRDPARTY-LICENSES (TASKS.md R11): the wheel's compiled module holds code from Rust
crates and from the Rust standard library, and their licences ask that the notices travel
with the binary. One file holds them; ``scripts/thirdparty_licenses.py`` writes it from the
crates' own licence files and the toolchain's notices, and these tests keep it from going
stale when ``Cargo.lock`` or the pinned compiler changes.

Which crates are linked is taken from ``cargo metadata``, not from the file under test:
the module's normal dependencies and theirs, on any platform, without procedural macros
(they run in the compiler). ``cargo tree -e normal`` shows the same for one platform.
"""

from __future__ import annotations

import importlib.util
import json
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parent.parent
FILE = ROOT / "THIRDPARTY-LICENSES"

_SPEC = importlib.util.spec_from_file_location(
    "thirdparty_licenses", ROOT / "scripts" / "thirdparty_licenses.py"
)
assert _SPEC is not None and _SPEC.loader is not None
thirdparty_licenses = importlib.util.module_from_spec(_SPEC)
sys.modules["thirdparty_licenses"] = thirdparty_licenses  # dataclasses look the module up
_SPEC.loader.exec_module(thirdparty_licenses)

pytestmark = pytest.mark.skipif(
    not (ROOT / "pyproject.toml").is_file(), reason="the file is checked in a source tree"
)


def _text() -> str:
    return FILE.read_text(encoding="utf-8")


def _named() -> dict[str, str]:
    """Each crate the file's list names, with the version it gives."""
    return dict(re.findall(r"^crate: (\S+) (\S+) \(.+\)$", _text(), re.M))


def _locked() -> dict[str, str]:
    lock = tomllib.loads((ROOT / "Cargo.lock").read_text(encoding="utf-8"))
    return {package["name"]: package["version"] for package in lock["package"]}


def _cargo_metadata() -> dict[str, Any]:
    if shutil.which("cargo") is None:
        pytest.skip("cargo is not on the path")
    done = subprocess.run(
        ["cargo", "metadata", "--locked", "--format-version", "1"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    metadata: dict[str, Any] = json.loads(done.stdout)
    return metadata


def test_the_file_is_one_of_the_package_s_licence_files() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert FILE.name in project["license-files"]


def test_the_file_names_some_crate() -> None:
    """Else the tests below pass on a pattern that matches nothing."""
    assert "pyo3" in _named()


def test_every_crate_the_file_names_is_at_cargo_lock_s_version() -> None:
    """Without cargo: a dependency bumped in ``Cargo.lock`` and not here fails."""
    locked = _locked()
    assert {name: locked.get(name) for name in _named()} == _named()


def test_the_crates_the_file_names_are_the_ones_the_module_links() -> None:
    linked = thirdparty_licenses.linked_packages(_cargo_metadata())
    assert _named() == {package["name"]: package["version"] for package in linked}


#: ``cargo tree -e normal`` for the three platforms a wheel is built for, read on 2026-12-30
LINKED_IN_THE_WHEELS = ("libc", "once_cell", "pyo3", "pyo3-ffi")


@pytest.mark.parametrize("crate", LINKED_IN_THE_WHEELS)
def test_each_crate_seen_linked_into_the_wheels_is_named(crate: str) -> None:
    assert crate in _named()


#: They build the module and are not in it
NOT_LINKED = ("pyo3-macros", "pyo3-macros-backend", "pyo3-build-config", "syn", "quote")


@pytest.mark.parametrize("crate", NOT_LINKED)
def test_a_crate_that_only_builds_the_module_is_not_named(crate: str) -> None:
    assert crate not in _named()


def test_every_named_crate_has_a_licence_text_under_its_name() -> None:
    text = _text()
    without = [
        name
        for name, version in _named().items()
        if not re.search(rf"^--- {re.escape(name)} {re.escape(version)}: \S+ ---$", text, re.M)
    ]
    assert without == []


def test_the_mit_text_is_given_once_for_each_crate_at_least() -> None:
    assert _text().count("Permission is hereby granted, free of charge") >= len(_named())


def test_the_file_holds_the_standard_library_s_notices() -> None:
    assert "Copyright notices for The Rust Standard Library" in _text()


def test_the_standard_library_s_notices_are_the_pinned_compiler_s() -> None:
    """``rust-toolchain.toml`` pins the compiler the wheels are built with."""
    channel = tomllib.loads((ROOT / "rust-toolchain.toml").read_text())["toolchain"]["channel"]
    stated = thirdparty_licenses.stated(_text(), "toolchain")
    assert stated is not None
    assert re.match(rf"rustc {re.escape(channel)}(\.\d+)? ", stated)


def test_the_script_would_write_the_file_as_it_is() -> None:
    """The crates' part everywhere; the standard library's part where the compiler is the
    version and host the file was written with."""
    _cargo_metadata()
    assert thirdparty_licenses.check(FILE) == []


# --- which packages count as linked ---


def _package(name: str, kind: str = "lib") -> dict[str, Any]:
    return {"id": name, "name": name, "version": "1.0.0", "targets": [{"kind": [kind]}]}


def _node(name: str, **deps: str | None) -> dict[str, Any]:
    """A resolve node; each dependency is given its kind: None, ``build`` or ``dev``."""
    listed = [{"pkg": dep, "dep_kinds": [{"kind": kind}]} for dep, kind in deps.items()]
    return {"id": name, "deps": listed}


def _metadata() -> dict[str, Any]:
    names = ("ours", "linked", "deeper", "macro", "macro_dep", "builder", "tester")
    packages = [_package(n, "proc-macro" if n == "macro" else "lib") for n in names]
    nodes = [
        _node("ours", linked=None, macro=None, builder="build", tester="dev"),
        _node("linked", deeper=None),
        _node("deeper"),
        _node("macro", macro_dep=None),
        _node("macro_dep"),
        _node("builder"),
        _node("tester"),
    ]
    return {"packages": packages, "resolve": {"nodes": nodes}, "workspace_members": ["ours"]}


def _linked() -> list[str]:
    return [p["name"] for p in thirdparty_licenses.linked_packages(_metadata())]


def test_a_dependency_and_its_own_dependency_are_linked() -> None:
    assert _linked() == ["deeper", "linked"]


@pytest.mark.parametrize("name", ["macro", "macro_dep", "builder", "tester", "ours"])
def test_what_is_not_in_the_binary_is_not_counted(name: str) -> None:
    """A procedural macro and what it uses, a build script's dependency, a test's, and the
    workspace's own crate."""
    assert name not in _linked()


# --- the notices as text ---


def test_a_pre_block_is_kept_as_written() -> None:
    text = thirdparty_licenses.html_as_text("<p>a</p><pre>line  one\n  line two</pre>")
    assert "line  one\n  line two\n" in text


def test_text_outside_a_pre_block_is_put_on_one_line() -> None:
    assert thirdparty_licenses.html_as_text("<p>one\n   two</p>") == "one two\n"


def test_character_references_are_read() -> None:
    assert thirdparty_licenses.html_as_text("<pre>&#60;a@b&#62;</pre>") == "<a@b>\n"


def test_the_page_s_head_is_left_out() -> None:
    assert thirdparty_licenses.html_as_text("<head><title>T</title></head><p>b</p>") == "b\n"


def test_a_link_s_address_follows_its_words() -> None:
    html = '<p>the <a href="http://example.org/mit">MIT</a> licence</p>'
    assert thirdparty_licenses.html_as_text(html) == "the MIT <http://example.org/mit> licence\n"


def test_a_block_inside_a_nested_div_is_set_in() -> None:
    html = "<div><p>outer</p><div><p>inner</p></div></div>"
    assert thirdparty_licenses.html_as_text(html) == "outer\n\n  inner\n"
