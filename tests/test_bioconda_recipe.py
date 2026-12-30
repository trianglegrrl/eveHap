"""packaging/bioconda/meta.yaml is the draft recipe for the bioconda-recipes pull request
(TASKS.md L9). Only the version and the sdist's sha256 are left to fill at release; the
rest must agree with pyproject.toml.

Since TASKS.md R11 the package holds a compiled module, so the recipe is no longer
``noarch: python``: it builds for each Python and platform with conda-forge's Rust compiler
and maturin. It has not been built with conda-build, and is not submitted anywhere."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pytest

yaml = pytest.importorskip("yaml")

ROOT = Path(__file__).resolve().parent.parent
RECIPE = ROOT / "packaging" / "bioconda" / "meta.yaml"
PYPROJECT = ROOT / "pyproject.toml"

pytestmark = pytest.mark.skipif(not RECIPE.is_file(), reason="the recipe is in a source tree")


def _recipe() -> dict[str, Any]:
    """The recipe with its Jinja removed: `{% set %}` lines dropped, `{{ x }}` made a word."""
    text = re.sub(r"^\{%.*?%\}.*$", "", RECIPE.read_text(), flags=re.M)
    text = re.sub(r"\{\{\s*PYTHON\s*\}\}", "python", text)
    text = re.sub(r"\{\{[^}]*\}\}", "VALUE", text)
    recipe: dict[str, Any] = yaml.safe_load(text)
    return recipe


def _names(requirements: list[str]) -> dict[str, str]:
    return {r.split()[0]: " ".join(r.split()[1:]) for r in requirements}


def test_only_the_version_and_the_sha256_are_left_to_fill() -> None:
    text = RECIPE.read_text()
    assert text.count("FILL_AT_RELEASE") == 1  # the sha256; the version says X.Y.Z
    assert re.search(r'^\{% set version = "X\.Y\.Z" %\}', text, re.M)
    assert re.search(r"^  sha256: FILL_AT_RELEASE$", text, re.M)
    assert _recipe()["build"]["number"] == 0


def test_licence_is_mit_with_the_notice() -> None:
    about = _recipe()["about"]
    assert about["license"] == "MIT"
    assert about["license_family"] == "MIT"
    assert about["license_file"][:2] == ["LICENSE", "evehap/data/NOTICE"]


def test_dependencies_and_python_are_pyproject_s() -> None:
    project = PYPROJECT.read_text()
    run = _names(_recipe()["requirements"]["run"])
    for requirement in re.findall(r'^\s+"((?:click|pysam|biopython)[^"]*)",', project, re.M):
        name = re.match(r"[A-Za-z0-9_.-]+", requirement)
        assert name is not None
        assert run[name.group(0)] == requirement[len(name.group(0)) :]
    # pip's parasail is bioconda's parasail-python; bioconda has it for every machine
    parasail = re.search(r'^\s+"parasail(>=[\d.]+);', project, re.M)
    assert parasail is not None
    assert run["parasail-python"] == parasail.group(1)


def test_the_recipe_is_not_noarch() -> None:
    """A ``noarch: python`` package holds no compiled file."""
    assert "noarch" not in _recipe()["build"]


@pytest.mark.parametrize("section", ["host", "run"])
def test_python_is_left_to_the_build_matrix(section: str) -> None:
    """A compiled package is built once for each Python: conda-build pins ``python`` from
    its matrix only where the recipe gives it no version of its own."""
    assert _names(_recipe()["requirements"][section])["python"] == ""


def test_pythons_older_than_pyproject_allows_are_skipped() -> None:
    requires_python = re.search(r'^requires-python\s*=\s*">=3\.(\d+)"', PYPROJECT.read_text(), re.M)
    assert requires_python is not None
    skip = re.search(r"^  skip: True  # \[(.+)\]$", RECIPE.read_text(), re.M)
    assert skip is not None
    assert f"py < 3{requires_python.group(1)}" in skip.group(1).split(" or ")


def test_windows_is_skipped_as_no_wheel_is_built_for_it() -> None:
    skip = re.search(r"^  skip: True  # \[(.+)\]$", RECIPE.read_text(), re.M)
    assert skip is not None
    assert "win" in skip.group(1).split(" or ")


@pytest.mark.parametrize("language", ["c", "rust"])
def test_the_build_has_a_compiler(language: str) -> None:
    """Rust for the crate; C because the Rust compiler links with the C toolchain."""
    build = RECIPE.read_text().split("requirements:")[1].split("  host:")[0]
    assert f"    - {{{{ compiler('{language}') }}}}" in build.splitlines()


def test_the_build_has_the_c_standard_library_beside_its_compilers() -> None:
    """bioconda-utils' lint ``compiler_needs_stdlib_c`` refuses a recipe that asks for a
    compiler in ``requirements: build:`` without ``{{ stdlib('c') }}`` there."""
    build = RECIPE.read_text().split("requirements:")[1].split("  host:")[0]
    assert "    - {{ stdlib('c') }}" in build.splitlines()


@pytest.mark.parametrize("platform", ["linux-aarch64", "osx-arm64"])
def test_the_recipe_asks_for_the_arm_platforms_a_wheel_is_built_for(platform: str) -> None:
    """Bioconda builds linux-64 and osx-64 unless ``extra: additional-platforms`` names
    more (bioconda-docs, developer/aarch64); PyPI has a wheel for both of these."""
    assert platform in _recipe()["extra"]["additional-platforms"]


def test_the_recipe_asks_for_no_other_additional_platform() -> None:
    assert sorted(_recipe()["extra"]["additional-platforms"]) == ["linux-aarch64", "osx-arm64"]


def test_the_build_backend_is_pyproject_s_maturin() -> None:
    requires = re.search(r'^requires = \["maturin([^"]+)"\]', PYPROJECT.read_text(), re.M)
    assert requires is not None
    assert _names(_recipe()["requirements"]["host"])["maturin"] == requires.group(1)


def test_setuptools_is_no_longer_a_build_requirement() -> None:
    assert "setuptools" not in _names(_recipe()["requirements"]["host"])


def test_the_licences_of_the_compiled_in_crates_are_gathered_and_shipped() -> None:
    """conda-forge's way for a package that links Rust crates in."""
    recipe = _recipe()
    assert "cargo-bundle-licenses" in _names(recipe["requirements"]["build"])
    assert recipe["build"]["script"][0] == (
        "cargo-bundle-licenses --format yaml --output THIRDPARTY.yml"
    )
    assert recipe["about"]["license_file"][-1] == "THIRDPARTY.yml"


def test_the_licences_the_sdist_carries_for_the_compiled_in_code_are_shipped() -> None:
    """THIRDPARTY-LICENSES, which also holds the Rust standard library's notices; it is
    one of pyproject's licence files, so the sdist the recipe builds from has it."""
    assert "THIRDPARTY-LICENSES" in _recipe()["about"]["license_file"]


def test_the_package_is_installed_from_the_sdist_by_pip_without_isolation() -> None:
    assert _recipe()["build"]["script"][-1] == (
        "python -m pip install . -vv --no-deps --no-build-isolation"
    )


def test_the_tests_import_the_compiled_module() -> None:
    assert "evehap._core" in _recipe()["test"]["imports"]


def test_the_recipe_says_it_has_not_been_built_or_submitted() -> None:
    head = RECIPE.read_text().split("{% set name")[0]
    assert "NOT submitted" in head
    assert "has not been built with conda-build" in head


def test_the_tests_run_one_real_classification_and_check_the_version() -> None:
    commands = _recipe()["test"]["commands"]
    assert any(c.startswith("evehap classify") and "--output-format json" in c for c in commands)
    # the call is read by parsing the JSON, not by grepping its text
    check = next(c for c in commands if "json.load" in c)
    assert '\\"H2a2a1\\"' in check
    assert '\\"high\\"' in check
    assert "grep" not in check
    assert any("evehap --version" in c for c in commands)


def test_no_test_command_holds_a_square_bracket() -> None:
    """conda-build reads a bracketed expression in a recipe line as a selector and
    evaluates it: row[\\"haplogroup\\"] stopped the 1.0.0 recipe before its tests ran."""
    for command in _recipe()["test"]["commands"]:
        assert "[" not in command, command


def test_no_test_command_holds_a_single_quote() -> None:
    """bioconda's container test runs the commands inside bash -c '...', where a single
    quote ends the string: the 1.0.0 recipe's JSON check failed there and nowhere else."""
    for command in _recipe()["test"]["commands"]:
        assert "'" not in command, command


def test_entry_point_is_the_package_s_script() -> None:
    assert _recipe()["build"]["entry_points"] == ["evehap = evehap.cli:main"]
    assert re.search(r'^evehap = "evehap\.cli:main"$', PYPROJECT.read_text(), re.M)
