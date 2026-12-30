"""The package version is written once, in ``evehap/__init__.py`` (TASKS.md L).

pyproject.toml carried a second, static ``version`` that the release workflow's tag check
did not read, so a tag could publish a wheel of another version. With setuptools pyproject
read the version from ``evehap.__version__``. maturin (TASKS.md R11) cannot: it takes the
wheel's version from ``Cargo.toml``, so that copy is held to ``evehap.__version__`` by
``tests/test_crate_manifests.py``, and the release checks the wheel against the tag.
"""

import importlib.metadata
import json
import re
import tomllib
from pathlib import Path

import pytest

import evehap

PYPROJECT = Path(__file__).parent.parent / "pyproject.toml"
# The [project] table: from its header to the next table header
PROJECT_TABLE = re.compile(r"^\[project\]\n(.*?)(?=^\[)", re.S | re.M)


def _project_table() -> str:
    if not PYPROJECT.is_file():
        pytest.skip("pyproject.toml is only present in a source tree")
    match = PROJECT_TABLE.search(PYPROJECT.read_text())
    assert match is not None, "pyproject.toml has no [project] table"
    return match.group(1)


def test_pyproject_has_no_static_version() -> None:
    table = _project_table()
    assert re.search(r"^version\s*=", table, re.M) is None
    assert re.search(r'^dynamic\s*=\s*\[[^\]]*"version"', table, re.M) is not None


def _pyproject() -> dict:
    _project_table()
    table: dict = tomllib.loads(PYPROJECT.read_text(encoding="utf-8"))
    return table


def test_the_build_backend_is_maturin() -> None:
    """It builds the extension module and takes the dynamic version from ``Cargo.toml``."""
    assert _pyproject()["build-system"]["build-backend"] == "maturin"


def test_no_setuptools_table_is_left_to_be_read_as_if_it_did_something() -> None:
    assert "setuptools" not in _pyproject()["tool"]


def test_no_manifest_in_is_left_to_be_read_as_if_it_did_something() -> None:
    """MANIFEST.in is setuptools'. maturin's sdist holds the package, the crates and the
    files pyproject names, and no tests."""
    _project_table()
    assert not (PYPROJECT.parent / "MANIFEST.in").exists()


CHECKOUT = Path(__file__).resolve().parent.parent
INIT = CHECKOUT / "evehap" / "__init__.py"


def _is_this_checkout(dist: importlib.metadata.Distribution, path: Path) -> bool:
    """Whether the metadata was made from this checkout: it lies inside it (an in-tree
    egg-info), or its install records this checkout as its source (``pip install -e .``)."""
    if CHECKOUT in path.parents:
        return True
    direct = dist.read_text("direct_url.json")
    if not direct:
        return False
    url = json.loads(direct).get("url")
    return bool(url == CHECKOUT.as_uri())


def _this_checkouts_metadata() -> importlib.metadata.Distribution:
    """The installed evehap metadata, if it was made from this checkout since the version
    was last written; else skip, saying why (the test failed after a version
    bump in an editable install, and raised with nothing installed)."""
    if Path(evehap.__file__).resolve() != INIT:
        pytest.skip(f"the evehap imported ({evehap.__file__}) is not this checkout's")
    try:
        dist = importlib.metadata.distribution("evehap")
    except importlib.metadata.PackageNotFoundError:
        pytest.skip("evehap is not installed (run via PYTHONPATH): there is no metadata")
    location = getattr(dist, "_path", None)
    if location is None:
        pytest.skip("the installed evehap metadata has no location on disk")
    path = Path(location).resolve()
    if not _is_this_checkout(dist, path):
        pytest.skip(f"the installed evehap ({path}) was not installed from this checkout")
    if path.stat().st_mtime < INIT.stat().st_mtime:
        pytest.skip(
            f"the installed metadata ({dist.version}, {path}) predates evehap/__init__.py: "
            "reinstall (pip install -e .) to compare"
        )
    return dist


def test_the_installed_metadata_version_is_the_package_version() -> None:
    """Metadata made from this checkout after its version was written says that version."""
    assert _this_checkouts_metadata().version == evehap.__version__


def test_the_licence_is_mit_by_spdx_expression_with_its_licence_files() -> None:
    """TASKS.md L3: MIT, declared as an SPDX expression (the table form and the
    ``License ::`` classifier are deprecated), shipping LICENSE and the data NOTICE; and,
    since the wheel holds compiled Rust (R11), the licences of what is compiled in."""
    table = _project_table()
    assert re.search(r'^license\s*=\s*"MIT"\s*$', table, re.M)
    assert _pyproject()["project"]["license-files"] == [
        "LICENSE",
        "evehap/data/NOTICE",
        "THIRDPARTY-LICENSES",
    ]
    assert "License ::" not in table


def test_the_build_needs_a_maturin_that_was_tested_and_not_the_next_major() -> None:
    """maturin 1.13.1 was seen to write the SPDX expression and both licence files (PEP 639)
    and to refuse a build that would change Cargo.lock; no older one was tried."""
    requires = _pyproject()["build-system"]["requires"]
    assert requires == ["maturin>=1.13,<2.0"]


def test_license_file_is_the_mit_text_naming_the_owner() -> None:
    text = (CHECKOUT / "LICENSE").read_text(encoding="utf-8")
    assert text.startswith("MIT License\n")
    assert re.search(r"^Copyright \(c\) 2026 Alaina Hardie$", text, re.M)
    assert "PolyForm" not in text


# --- TASKS.md L1: every place that states the version reads it from __init__.py ---


def _source_file(*parts: str) -> Path:
    path = CHECKOUT.joinpath(*parts)
    if not path.is_file():
        pytest.skip(f"{path} is only present in a source tree")
    return path


def test_cli_version_commands_print_the_package_version() -> None:
    from click.testing import CliRunner

    from evehap.cli import main

    runner = CliRunner()
    flag = runner.invoke(main, ["--version"])
    sub = runner.invoke(main, ["version"])
    assert flag.exit_code == 0
    assert sub.exit_code == 0
    assert evehap.__version__ in flag.output
    assert sub.output.startswith(f"eveHap v{evehap.__version__}\n")


def test_nextflow_manifest_states_the_package_version() -> None:
    config = _source_file("pipelines", "nextflow", "nextflow.config").read_text()
    match = re.search(r"^\s*version\s*=\s*'([^']+)'", config, re.M)
    assert match is not None, "nextflow.config has no manifest version"
    assert match.group(1) == evehap.__version__


@pytest.mark.parametrize("script", ["run_validation.py", "run_matrix_validation.py"])
def test_validation_scripts_do_not_hard_code_a_version(script: str) -> None:
    text = _source_file("validation", script).read_text()
    assert re.search(r"""evehap_version\W+["']\d""", text) is None
    assert re.search(r"""evehap_version[^\n]*=\s*["']\d""", text) is None


# --- TASKS.md L2: CITATION.cff ---


def _citation() -> dict:
    yaml = pytest.importorskip("yaml")
    citation: dict = yaml.safe_load(_source_file("CITATION.cff").read_text(encoding="utf-8"))
    return citation


def test_citation_version_is_the_package_version() -> None:
    assert str(_citation()["version"]) == evehap.__version__


#: The Citation File Format's own version (https://citation-file-format.github.io/), which a
#: release's version bump must leave alone: 1.2.0 is the format's latest, and the only one
#: whose schema Zenodo and GitHub read
CFF_FORMAT_VERSION = "1.2.0"


def test_citation_states_the_format_version_not_the_package_version() -> None:
    assert str(_citation()["cff-version"]) == CFF_FORMAT_VERSION


def test_citation_says_mit_and_names_a_person() -> None:
    citation = _citation()
    assert citation["license"] == "MIT"
    assert citation["authors"], "CITATION.cff names no author"
    for author in citation["authors"]:
        assert "family-names" in author, author
        assert "given-names" in author, author


#: Zenodo's DOI for every version of eveHap, registered when it archived v1.0.0 (TASKS.md C5)
ZENODO_DOI = "10.5281/zenodo.25009977"


def test_citation_has_the_registered_doi() -> None:
    """The DOI it carried before returned 404; Zenodo's all-versions DOI resolves to the
    newest archived release."""
    assert _citation()["doi"] == ZENODO_DOI
    assert "10.5281/zenodo.18305868" not in _source_file("CITATION.cff").read_text()


def test_the_readme_cites_no_unregistered_doi() -> None:
    """The README's Citation section kept the 404 DOI after CITATION.cff dropped it."""
    readme = _source_file("README.md").read_text()
    assert "10.5281/zenodo.18305868" not in readme
    assert f"https://doi.org/{ZENODO_DOI}" in readme


def test_citation_describes_the_archive() -> None:
    """Zenodo's GitHub link reads CITATION.cff (there is no .zenodo.json) for the
    record's title, authors, licence, description and keywords."""
    citation = _citation()
    assert citation["abstract"].strip()
    assert citation["keywords"]
    assert not (CHECKOUT / ".zenodo.json").exists(), "it would override CITATION.cff"


def test_citation_dates_are_iso_dates_when_present() -> None:
    released = _citation().get("date-released")
    if released is not None:
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(released))


def _is_final(version: str) -> bool:
    return re.fullmatch(r"\d+\.\d+\.\d+", version) is not None


def test_a_final_release_has_its_changelog_section_and_release_date() -> None:
    """TASKS.md L8: the release commit dates the CHANGELOG section and CITATION.cff alike,
    and the compare links move on from the last release."""
    version = evehap.__version__
    changelog = _source_file("CHANGELOG.md").read_text(encoding="utf-8")
    if not _is_final(version):
        assert "## [Unreleased]" in changelog
        return
    heading = re.search(
        rf"^## \[{re.escape(version)}\] - (\d{{4}}-\d{{2}}-\d{{2}})$", changelog, re.M
    )
    assert heading, f"CHANGELOG.md has no dated section for {version}"
    assert str(_citation().get("date-released")) == heading.group(1)
    link = f"[{version}]: https://github.com/trianglegrrl/eveHap/compare/"
    assert link in changelog, f"CHANGELOG.md has no compare link for {version}"
    assert f"compare/v{version}...HEAD" in changelog


# --- TASKS.md L4: dependencies and Python versions ---


def _requirement_names(lines: list[str]) -> set[str]:
    names = set()
    for line in lines:
        line = line.split("#")[0].strip().strip('",')
        match = re.match(r"[A-Za-z0-9_.-]+", line)
        if match:
            names.add(match.group(0).lower())
    return names


def _array(table: str, key: str) -> list[str]:
    match = re.search(rf"^{re.escape(key)}\s*=\s*\[(.*?)^\]", table, re.M | re.S)
    assert match is not None, f"pyproject.toml has no {key} array"
    return match.group(1).splitlines()


def test_requirements_txt_runtime_section_is_the_declared_dependencies() -> None:
    """requirements.txt listed pyfaidx, numpy and pandas (nothing imports them) and
    left out biopython."""
    runtime = _requirement_names(_array(_project_table(), "dependencies"))
    text = _source_file("requirements.txt").read_text().split("# Development dependencies")[0]
    assert _requirement_names(text.splitlines()) == runtime
    assert "biopython" in runtime


def test_python_classifiers_cover_every_tested_version() -> None:
    table = _project_table()
    declared = set(re.findall(r"Programming Language :: Python :: (3\.\d+)", table))
    assert declared == {"3.11", "3.12", "3.13", "3.14"}
    assert re.search(r'^requires-python\s*=\s*">=3\.11"', table, re.M)


@pytest.mark.parametrize("parts", [("README.md",), ("docs", "cli.md")], ids="/".join)
def test_no_example_output_states_a_version(parts: tuple[str, ...]) -> None:
    """The `evehap version` example said v0.1.2 after the release moved on. It is in
    docs/cli.md since TASKS.md D7; the README must not bring a printed version back."""
    text = _source_file(*parts).read_text(encoding="utf-8")
    assert re.search(r"eveHap v\d", text) is None


def test_the_version_example_output_shows_a_placeholder() -> None:
    cli = _source_file("docs", "cli.md").read_text(encoding="utf-8")
    assert "eveHap v<version>" in cli
