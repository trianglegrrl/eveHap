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

RCRS_LENGTH = 16569


@pytest.fixture(autouse=True)
def _clear_reference_cache(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(bam, "_RCRS_SEQUENCE", None)


def test_default_reference_is_inside_the_package() -> None:
    package_dir = Path(evehap.__file__).parent
    assert package_dir in bam.DEFAULT_REFERENCE.parents
    assert bam.DEFAULT_REFERENCE.is_file()


def test_bundled_rcrs_loads_at_full_length() -> None:
    assert len(bam._load_rcrs_sequence()) == RCRS_LENGTH


def test_missing_bundled_reference_raises(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setattr(bam, "DEFAULT_REFERENCE", tmp_path / "absent.fasta")
    with pytest.raises(FileNotFoundError, match="rCRS"):
        bam._load_rcrs_sequence()


def test_version_matches_package_metadata() -> None:
    assert evehap.__version__ == metadata.version("evehap")


def test_cli_reports_the_package_version() -> None:
    result = CliRunner().invoke(main, ["--version"])
    assert result.exit_code == 0
    assert metadata.version("evehap") in result.output
