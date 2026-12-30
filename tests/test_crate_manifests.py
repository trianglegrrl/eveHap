"""The Cargo workspace beside the package (TASKS.md R11, ``docs/design/rust-core.md``).

One crate, the extension module, never published on its own. The compiler is pinned for
builds that go through rustup, and ``Cargo.toml`` states the oldest one the build is tested
with for those that do not (conda-forge's, a user's own). ``Cargo.lock`` is tracked, and
maturin is told to refuse a build that would change it.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tomllib
from pathlib import Path
from typing import Any

import pytest

import evehap
from tests.packaging_rules import cargo_spelling

ROOT = Path(__file__).resolve().parent.parent
CRATE = ROOT / "crates" / "evehap-python"

pytestmark = pytest.mark.skipif(
    not (ROOT / "pyproject.toml").is_file(), reason="the manifests are in a source tree"
)


def _toml(path: Path) -> dict[str, Any]:
    return tomllib.loads(path.read_text(encoding="utf-8"))


def _workspace() -> dict[str, Any]:
    workspace: dict[str, Any] = _toml(ROOT / "Cargo.toml")["workspace"]
    return workspace


def _maturin() -> dict[str, Any]:
    table: dict[str, Any] = _toml(ROOT / "pyproject.toml")["tool"]["maturin"]
    return table


def _version_tuple(text: str) -> tuple[int, ...]:
    return tuple(int(part) for part in text.split("."))


def test_cargo_spells_a_release_candidate_with_a_hyphen_and_a_dot() -> None:
    assert cargo_spelling("2.0.0rc1") == "2.0.0-rc.1"


def test_cargo_spells_a_final_release_as_it_is() -> None:
    assert cargo_spelling("2.0.0") == "2.0.0"


def test_the_workspace_has_one_crate() -> None:
    assert sorted(p.parent.name for p in (ROOT / "crates").glob("*/Cargo.toml")) == [
        "evehap-python"
    ]


def test_the_workspace_lists_that_crate() -> None:
    assert _workspace()["members"] == ["crates/evehap-python"]


def test_the_crate_version_is_the_package_version() -> None:
    """``evehap/__init__.py`` is where the version is written; Cargo's copy, which maturin
    reads for the wheel's metadata, must say the same."""
    assert _workspace()["package"]["version"] == cargo_spelling(evehap.__version__)


def test_the_crate_takes_its_version_from_the_workspace() -> None:
    assert _toml(CRATE / "Cargo.toml")["package"]["version"] == {"workspace": True}


def test_the_lockfile_carries_the_crate_at_the_package_version() -> None:
    packages = _toml(ROOT / "Cargo.lock")["package"]
    ours = [p["version"] for p in packages if p["name"] == "evehap-python"]
    assert ours == [cargo_spelling(evehap.__version__)]


def test_the_lockfile_is_tracked() -> None:
    if shutil.which("git") is None or not (ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    tracked = subprocess.run(
        ["git", "ls-files", "--error-unmatch", "Cargo.lock"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert tracked.returncode == 0, tracked.stderr


def test_a_build_may_not_change_the_lockfile() -> None:
    assert _maturin()["locked"] is True


def test_the_crate_is_never_published_on_its_own() -> None:
    assert _toml(CRATE / "Cargo.toml")["package"]["publish"] is False


def test_the_crate_builds_a_python_extension_named_core() -> None:
    assert _toml(CRATE / "Cargo.toml")["lib"] == {"name": "_core", "crate-type": ["cdylib"]}


def test_maturin_puts_the_module_inside_the_package() -> None:
    assert _maturin()["module-name"] == "evehap._core"


def test_maturin_builds_the_crate_under_crates() -> None:
    assert _maturin()["manifest-path"] == "crates/evehap-python/Cargo.toml"


def test_pyo3_builds_for_the_stable_abi_from_the_oldest_supported_python() -> None:
    """One ``abi3-py311`` wheel a platform serves every supported Python."""
    requires = _toml(ROOT / "pyproject.toml")["project"]["requires-python"]
    assert requires == ">=3.11"
    assert "abi3-py311" in _workspace()["dependencies"]["pyo3"]["features"]


def test_pyo3_has_no_other_abi3_floor() -> None:
    features = _workspace()["dependencies"]["pyo3"]["features"]
    assert [f for f in features if f.startswith("abi3")] == ["abi3-py311"]


def test_the_toolchain_file_pins_one_compiler_release() -> None:
    channel = _toml(ROOT / "rust-toolchain.toml")["toolchain"]["channel"]
    assert re.fullmatch(r"1\.\d+(\.\d+)?", channel), channel


def test_the_toolchain_file_brings_the_formatter_and_the_linter() -> None:
    components = _toml(ROOT / "rust-toolchain.toml")["toolchain"]["components"]
    assert sorted(components) == ["clippy", "rustfmt"]


def test_cargo_states_the_oldest_compiler() -> None:
    assert re.fullmatch(r"1\.\d+", _workspace()["package"]["rust-version"])


def test_the_crate_takes_that_floor_from_the_workspace() -> None:
    assert _toml(CRATE / "Cargo.toml")["package"]["rust-version"] == {"workspace": True}


def test_the_pinned_compiler_is_not_older_than_the_floor() -> None:
    channel = _toml(ROOT / "rust-toolchain.toml")["toolchain"]["channel"]
    floor = _workspace()["package"]["rust-version"]
    assert _version_tuple(channel)[:2] >= _version_tuple(floor)


def test_the_build_output_is_not_tracked() -> None:
    ignored = (ROOT / ".gitignore").read_text(encoding="utf-8").splitlines()
    assert "/target/" in ignored
