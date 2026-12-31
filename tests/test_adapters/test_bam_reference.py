"""The BAM adapter's fallback reference must come from inside the package.

In 0.1.1 it pointed at the repository-root ``data/`` directory, which an
installed wheel does not have, and the adapter then silently used an empty
reference: BAM calls from PyPI and bioconda installs differed from a checkout.
"""

from importlib import metadata
from pathlib import Path

import pytest
from click.testing import CliRunner

import evehap
from evehap.adapters import bam
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA
from tests.packaging_rules import left_out_of_the_wheel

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


def test_no_bundled_data_file_is_left_out_of_the_wheel() -> None:
    """0.1.1 shipped without rCRS.fasta.fai, so pysam wrote the index into
    site-packages on first use and failed on a read-only install.

    Then a file was missing unless pyproject's package-data declared it. maturin ships every
    file of the package but those git ignores or it is told to exclude (TASKS.md R11).
    """
    package_dir = Path(evehap.__file__).parent
    if not (package_dir.parent / "pyproject.toml").is_file():
        pytest.skip("pyproject.toml is only present in a source tree")
    data_files = [
        p for p in (package_dir / "data").rglob("*") if p.is_file() and not p.name.startswith(".")
    ]
    assert left_out_of_the_wheel(data_files) == []
