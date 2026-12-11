"""The BAM adapter's fallback reference must come from inside the package.

In 0.1.1 it pointed at the repository-root ``data/`` directory, which an
installed wheel does not have, and the adapter then silently used an empty
reference: BAM calls from PyPI and bioconda installs differed from a checkout.
"""

import fnmatch
import re
from importlib import metadata
from pathlib import Path

import pytest
from click.testing import CliRunner

import evehap
from evehap.adapters import bam
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA

RCRS_LENGTH = 16569


def test_default_reference_is_inside_the_package() -> None:
    package_dir = Path(evehap.__file__).parent
    assert package_dir in RCRS_FASTA.parents
    assert RCRS_FASTA.is_file()


def test_bundled_rcrs_loads_at_full_length() -> None:
    assert len(rcrs_sequence()) == RCRS_LENGTH


def test_the_bam_reader_reads_the_bundled_rcrs_through_roots() -> None:
    """One reader of the bundled rCRS (TASKS.md I1): its missing file is
    ``tests/test_resources.py``'s"""
    assert bam.rcrs_sequence is rcrs_sequence


def test_version_matches_package_metadata() -> None:
    assert evehap.__version__ == metadata.version("evehap")


def test_cli_reports_the_package_version() -> None:
    result = CliRunner().invoke(main, ["--version"])
    assert result.exit_code == 0
    assert metadata.version("evehap") in result.output


def test_every_bundled_data_file_is_declared_as_package_data() -> None:
    """A data file that is tracked but not declared is missing from the wheel.

    0.1.1 shipped without rCRS.fasta.fai, so pysam wrote the index into
    site-packages on first use and failed on a read-only install.
    """
    package_dir = Path(evehap.__file__).parent
    pyproject = package_dir.parent / "pyproject.toml"
    if not pyproject.is_file():
        pytest.skip("pyproject.toml is only present in a source tree")
    block = re.search(
        r"\[tool\.setuptools\.package-data\]\nevehap = \[(.*?)\]", pyproject.read_text(), re.S
    )
    assert block is not None
    patterns = re.findall(r'"([^"]+)"', block.group(1))
    data_files = [
        p.relative_to(package_dir).as_posix()
        for p in (package_dir / "data").rglob("*")
        if p.is_file() and not p.name.startswith(".")
    ]
    undeclared = [f for f in data_files if not any(fnmatch.fnmatch(f, pat) for pat in patterns)]
    assert undeclared == []
