"""The compiled module ``evehap._core`` (TASKS.md R11): it is built, it is current, and it
says which crate version it was built from.

Since R12 it holds the node scorer. One module of the package imports it,
``evehap/core/native_scorer.py``, so what crosses into Rust is in one place.
"""

from __future__ import annotations

import importlib
import os
import re
import subprocess
import sys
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


def test_the_extension_exports_the_scorer_its_ranking_and_the_version() -> None:
    exported = [name for name in dir(_core()) if not name.startswith("__")]
    assert exported == ["Scorer", "rank", "version"]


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


def test_one_module_of_the_package_uses_the_extension() -> None:
    """The boundary with Rust is one file (TASKS.md R12)."""
    assert _python_files_using_the_extension() == ["native_scorer.py"]


# --- the module is missing ------------------------------------------------------------------

#: Imports eveHap in a process where ``evehap._core`` cannot be found, as when the built
#: file is absent, and prints the ImportError that results. The built file is not touched
WITHOUT_THE_MODULE = """
import importlib.abc
import sys


class Absent(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        if name == "evehap._core":
            raise ModuleNotFoundError("No module named 'evehap._core'", name=name)
        return None


sys.meta_path.insert(0, Absent())
try:
    import evehap
except ImportError as error:
    print(f"{type(error).__name__}: {error}")
else:
    print("imported")
"""


def _import_without_the_module(engine: str | None) -> str:
    """What importing eveHap says with ``evehap._core`` absent and ``$EVEHAP_SCORER`` as
    given (None: not set)."""
    env = {name: value for name, value in os.environ.items() if name != "EVEHAP_SCORER"}
    if engine is not None:
        env["EVEHAP_SCORER"] = engine
    root = str(Path(evehap.__file__).resolve().parent.parent)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [root, env.get("PYTHONPATH", "")]))
    found = subprocess.run(
        [sys.executable, "-c", WITHOUT_THE_MODULE],
        capture_output=True,
        text=True,
        env=env,
        check=True,
    )
    return found.stdout.strip()


MISSING = (
    "ImportError: eveHap's compiled module evehap._core is missing or does not match this "
    "install; reinstall eveHap (pip install --force-reinstall evehap, or pip install -e . "
    "in a source checkout)"
)


def test_importing_evehap_without_the_compiled_module_says_to_reinstall() -> None:
    assert _import_without_the_module(None) == MISSING


def test_the_python_scorer_is_no_fallback_for_a_missing_compiled_module() -> None:
    """``EVEHAP_SCORER=python`` chooses the reference engine of a whole install, not a way
    to run a broken one."""
    assert _import_without_the_module("python") == MISSING
