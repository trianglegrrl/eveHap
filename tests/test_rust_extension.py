"""The compiled module ``evehap._core`` (TASKS.md R11): it is built, it is current, it says
which crate version it was built from, and nothing in eveHap uses it yet.

R11 is packaging only. The module exports ``version`` and nothing else, and no module of the
package imports it, so no call can change. The first Rust piece removes the last test here.
"""

from __future__ import annotations

import importlib
import re
import tomllib
from pathlib import Path
from types import ModuleType

import pytest

import evehap

ROOT = Path(__file__).resolve().parent.parent
PACKAGE = ROOT / "evehap"
CARGO = ROOT / "Cargo.toml"
in_a_source_tree = pytest.mark.skipif(not CARGO.is_file(), reason="needs a source tree")


def _core() -> ModuleType:
    return importlib.import_module("evehap._core")


def _crate_version() -> str:
    version: str = tomllib.loads(CARGO.read_text(encoding="utf-8"))["workspace"]["package"][
        "version"
    ]
    return version


def test_the_extension_module_imports() -> None:
    assert _core().__name__ == "evehap._core"


def test_the_extension_module_is_compiled_not_python() -> None:
    assert Path(str(_core().__file__)).suffix in (".so", ".pyd")


def test_the_extension_module_is_inside_the_package() -> None:
    assert Path(str(_core().__file__)).resolve().parent == Path(evehap.__file__).resolve().parent


@in_a_source_tree
def test_version_is_the_crate_version_in_cargo_toml() -> None:
    assert _core().version() == _crate_version()


def test_the_extension_exports_version_and_nothing_else() -> None:
    assert [name for name in dir(_core()) if not name.startswith("__")] == ["version"]


def test_one_abi3_module_serves_every_python() -> None:
    """A second build under a version tag (``_core.cpython-312-...``) would be preferred by
    that Python and test old code without saying so."""
    directory = Path(evehap.__file__).resolve().parent
    built = sorted(p.name for p in directory.glob("_core.*") if p.suffix in (".so", ".pyd"))
    assert built == [Path(str(_core().__file__)).name]


def test_the_module_is_built_for_the_stable_abi() -> None:
    name = Path(str(_core().__file__)).name
    assert name in ("_core.abi3.so", "_core.pyd")


@in_a_source_tree
def test_the_compiled_module_is_newer_than_the_rust_sources() -> None:
    """In a checkout the module is built by ``pip install -e .``; one older than the sources
    would test old Rust code. An installed wheel is not compared."""
    extension = Path(str(_core().__file__)).resolve()
    if PACKAGE not in extension.parents:
        pytest.skip("evehap._core is installed from a wheel, not built in this checkout")
    sources = [*(ROOT / "crates").rglob("*.rs"), *(ROOT / "crates").rglob("Cargo.toml")]
    sources += [CARGO, ROOT / "Cargo.lock"]
    newest = max(sources, key=lambda p: p.stat().st_mtime)
    assert extension.stat().st_mtime >= newest.stat().st_mtime, (
        f"{newest.relative_to(ROOT)} changed after {extension.name} was built: "
        'run pip install -e ".[dev]" again'
    )


IMPORTS_CORE = re.compile(r"^\s*(from\s+evehap\s+import\s+.*\b_core\b|.*\bevehap\._core\b)", re.M)
RELATIVE_IMPORT = re.compile(r"^\s*from\s+\.+\s*import\s+.*\b_core\b|^\s*from\s+\.+_core\b", re.M)


def _python_files_using_the_extension() -> list[str]:
    using = []
    for path in sorted(Path(evehap.__file__).resolve().parent.rglob("*.py")):
        text = path.read_text(encoding="utf-8")
        if IMPORTS_CORE.search(text) or RELATIVE_IMPORT.search(text):
            using.append(path.name)
    return using


def test_no_module_of_the_package_uses_the_extension_yet() -> None:
    """R11 changes no behaviour: the module is shipped and not called."""
    assert _python_files_using_the_extension() == []
