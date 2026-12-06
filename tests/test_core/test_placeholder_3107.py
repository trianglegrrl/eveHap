"""A base a sample shows at rCRS's placeholder 3107 is the run's extra base (review BB M1).

rCRS keeps an ``N`` at 3107 that no molecule has, so a real molecule reads one base
shorter there: H2a2a1 is rCRS without that ``N``. PhyloTree's L3* carries ``3109.1T``,
one T more in the T run of 3108-3109; its real molecule (``ACTTTCA`` at 3105-3111) has
the length of rCRS (``ACNTTCA``), so it aligns base to base, the extra T against the
``N``, and reads as 3107T with no insertion. Every adapter read it so, and fell back to
L3. The classifier reads a base at 3107 as the bases inserted in the run instead, at
their 3'-most placement in rCRS without its ``N``, and 3107 as deleted, as other
molecules read (``evehap.core.tree_spellings``).
Only L3* in the rCRS tree carries such a state; the RSRS tree none.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
from functools import cache
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from tests.truth.bam_writer import write_bam
from tests.truth.haplotype import Haplotype, all_haplotypes
from tests.truth.writers import write_fasta, write_hsd, write_indexed_vcf

PLACEHOLDER = 3107


@cache
def _classifier() -> Classifier:
    config = TREE_TYPES["rcrs"]
    tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    with pysam.FastaFile(str(config["reference"])) as fasta:
        reference = fasta.fetch(fasta.references[0])
    return Classifier(tree, reference=reference, weights_path=str(config["weights"]))


def _real(node: str) -> Haplotype:
    """The node's real molecule spelled against rCRS: no base at 3107, so an insertion
    in the run beside it becomes a base at 3107 (3109.1T: 3107T)."""
    hap = all_haplotypes("rcrs")[node]
    run = [(anchor, bases) for anchor, bases in hap.insertions if 3106 <= anchor <= 3109]
    if not run:
        return replace(hap, deletions=tuple(sorted({*hap.deletions, PLACEHOLDER})))
    ((anchor, bases),) = run
    return replace(
        hap,
        substitutions=tuple(sorted([*hap.substitutions, (PLACEHOLDER, bases)])),
        insertions=tuple(i for i in hap.insertions if i[0] != anchor),
    )


def _fasta(path: Path, hap: Haplotype) -> AlleleProfile:
    reference = str(TREE_TYPES["rcrs"]["reference"])
    write_fasta(path / "s.fasta", [("s", hap.sequence())])
    return FASTAAdapter(reference_path=reference).extract_profile(str(path / "s.fasta"))


def _bam(path: Path, hap: Haplotype) -> AlleleProfile:
    return BAMAdapter().extract_profile(str(write_bam(path / "s.bam", hap)))


def _vcf(path: Path, hap: Haplotype) -> AlleleProfile:
    reference = str(TREE_TYPES["rcrs"]["reference"])
    return VCFAdapter(reference_path=reference).extract_profile(
        str(write_indexed_vcf(path / "s.vcf.gz", "s", hap))
    )


def _hsd(path: Path, hap: Haplotype) -> AlleleProfile:
    return HSDAdapter().extract_profile(str(write_hsd(path / "s.hsd", [("s", hap)])))


READERS: dict[str, Callable[[Path, Haplotype], AlleleProfile]] = {
    "fasta": _fasta,
    "bam": _bam,
    "vcf": _vcf,
    "hsd": _hsd,
}


@pytest.mark.parametrize("reader", sorted(READERS))
@pytest.mark.parametrize("node", ["L3*", "H2a2a1", "L3b"])
def test_a_real_molecule_reads_as_its_node(tmp_path: Path, node: str, reader: str) -> None:
    profile = READERS[reader](tmp_path, _real(node))
    assert _classifier().classify(profile).haplogroup == node


@pytest.mark.parametrize("base", ["T", "C", "A"])
def test_a_base_at_3107_reads_as_inserted_where_the_tree_writes_it(base: str) -> None:
    """A T lengthens 3108-3109 (3109.1T); a C the C at 3106 (3106.1C); an A, beside
    neither, is inserted after 3106 (3106.1A)."""
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    hap = Haplotype("s", ((PLACEHOLDER, base),), (), (), ())
    for position, allele in hap.substitutions:
        profile.add_observation(AlleleObservation(position, "N", {allele: 1.0}))
    read = _classifier().read_in_tree_notation(profile)
    anchor = 3109 if base == "T" else 3106
    assert read.insertions == {anchor: base}
    assert read.get_allele(PLACEHOLDER) == "-"
