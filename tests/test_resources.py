"""One resolver for the bundled data (TASKS.md I1).

The package directory was found from ``__file__`` in seven modules, and the bundled rCRS
read by three readers. ``evehap.resources`` now names every bundled file, and
``evehap.core.roots.rcrs_sequence`` alone reads the rCRS.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

import evehap
from evehap import resources
from evehap.core.roots import rcrs_sequence

PACKAGE = Path(evehap.__file__).resolve().parent
#: Package modules other than the resolver
MODULES = sorted(p for p in PACKAGE.rglob("*.py") if p != PACKAGE / "resources.py")
#: A bundled file or directory named in code: a string that is one of them
BUNDLED_NAME = re.compile(
    r"""["'](data|rCRS\.fasta|RSRS\.fasta|NOTICE|tree-[a-z0-9]+\.xml|weights-[a-z0-9]+\.txt)["']"""
)


@pytest.mark.parametrize("module", MODULES, ids=lambda p: str(p.relative_to(PACKAGE)))
def test_no_other_module_finds_the_package_directory(module: Path) -> None:
    assert "__file__" not in module.read_text(encoding="utf-8")


@pytest.mark.parametrize("module", MODULES, ids=lambda p: str(p.relative_to(PACKAGE)))
def test_no_other_module_names_a_bundled_file(module: Path) -> None:
    assert BUNDLED_NAME.findall(module.read_text(encoding="utf-8")) == []


def test_the_package_directory_is_the_package() -> None:
    assert resources.PACKAGE_DIR == PACKAGE


@pytest.mark.parametrize("tree_type", sorted(resources.TREE_TYPES))
@pytest.mark.parametrize("kind", ["tree", "weights", "reference"])
def test_every_bundled_tree_file_is_in_the_data_directory(tree_type: str, kind: str) -> None:
    path = Path(resources.TREE_TYPES[tree_type][kind])
    assert resources.DATA_DIR in path.parents


@pytest.mark.parametrize("tree_type", sorted(resources.TREE_TYPES))
@pytest.mark.parametrize("kind", ["tree", "weights", "reference"])
def test_every_bundled_tree_file_exists(tree_type: str, kind: str) -> None:
    assert Path(resources.TREE_TYPES[tree_type][kind]).is_file()


def test_the_cli_keeps_its_tree_types() -> None:
    from evehap import cli

    assert cli.TREE_TYPES is resources.TREE_TYPES


def test_the_bam_reader_has_no_rcrs_reader_of_its_own() -> None:
    from evehap.adapters import bam

    assert not hasattr(bam, "_load_rcrs_sequence")


def test_the_fasta_reader_aligns_to_the_bundled_rcrs(tmp_path: Path) -> None:
    """``FASTAAdapter`` reads its reference with ``rcrs_sequence``, not its own reader."""
    from evehap.adapters.fasta import FASTAAdapter

    adapter = FASTAAdapter(str(resources.RCRS_FASTA))
    assert adapter._get_reference() is rcrs_sequence()


def test_a_missing_bundled_rcrs_says_to_reinstall(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from evehap.core import roots

    monkeypatch.setattr(roots, "RCRS_FASTA", tmp_path / "absent.fasta")
    roots.rcrs_sequence.cache_clear()
    try:
        with pytest.raises(FileNotFoundError, match="reinstall evehap"):
            roots.rcrs_sequence()
    finally:
        roots.rcrs_sequence.cache_clear()


def test_the_readers_share_one_contig_list() -> None:
    """The BAM and VCF readers try the names of ``evehap.adapters.contigs``, not copies."""
    from evehap.adapters import alignments, contigs, vcf

    assert (alignments.MTDNA_CONTIGS, vcf.MTDNA_CONTIGS) == (contigs.MTDNA_CONTIGS,) * 2
