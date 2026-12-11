"""packaging/bioconda/meta.yaml is the draft recipe for the bioconda-recipes pull request
(TASKS.md L9). Only the version and the sdist's sha256 are left to fill at release; the
rest must agree with pyproject.toml."""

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
    assert about["license_file"] == ["LICENSE", "evehap/data/NOTICE"]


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
    requires_python = re.search(r'^requires-python\s*=\s*"([^"]+)"', project, re.M)
    assert requires_python is not None
    assert run["python"] == requires_python.group(1)
    setuptools = re.search(r'"setuptools(>=\d+)', project)
    assert setuptools is not None
    assert _names(_recipe()["requirements"]["host"])["setuptools"] == setuptools.group(1)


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
