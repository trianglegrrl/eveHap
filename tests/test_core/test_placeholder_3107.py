"""A base a sample shows at rCRS's placeholder 3107 is unobserved.

rCRS keeps an ``N`` at 3107 that no molecule has, so a real molecule reads one base
shorter there: H2a2a1 is rCRS without that ``N``. PhyloTree's L3* carries ``3109.1T``,
one T more in the T run of 3108-3109; its real molecule (``ACTTTCA`` at 3105-3111) has
the length of rCRS (``ACNTTCA``), so it aligns base to base, the extra T against the
``N``, and reads as 3107T with no insertion. Read as a base, its 3109.1T was absent and
every adapter fell back to L3; read as the run's extra base, every sample with a T
there (an aligner's or a reference's base against the ``N``) carried 3109.1T, and
H2a2a1 was called L3. The classifier leaves 3107 unobserved and the insertion the base
may be unknown (``evehap.core.tree_spellings``): L3* is called from its other states.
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
from evehap.core.hotspots import HOTSPOT_WARNING
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from tests.truth.bam_writer import write_bam
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence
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


def _with_base(node: str, base: str) -> Haplotype:
    """The node's molecule as an aligner may show it with ``base`` against the ``N``."""
    hap = all_haplotypes("rcrs")[node]
    return replace(hap, substitutions=tuple(sorted([*hap.substitutions, (PLACEHOLDER, base)])))


@pytest.mark.parametrize("reader", sorted(READERS))
@pytest.mark.parametrize("node", ["L3*", "H2a2a1", "L3b"])
def test_a_real_molecule_reads_as_its_node(tmp_path: Path, node: str, reader: str) -> None:
    profile = READERS[reader](tmp_path, _real(node))
    assert _classifier().classify(profile).haplogroup == node


@pytest.mark.parametrize("reader", sorted(READERS))
@pytest.mark.parametrize("base", ["T", "C", "A"])
def test_a_base_at_3107_changes_no_call(tmp_path: Path, reader: str, base: str) -> None:
    """H2a2a1 is rCRS without the ``N``; with a base against it, it is still H2a2a1,
    as sure, and nothing is a hotspot (a T was read as 3109.1T and called L3)."""
    result = _classifier().classify(READERS[reader](tmp_path, _with_base("H2a2a1", base)))
    plain = _classifier().classify(READERS[reader](tmp_path, _real("H2a2a1")))
    assert result.haplogroup == "H2a2a1"
    assert result.confidence == plain.confidence
    assert not any(HOTSPOT_WARNING in warning for warning in result.warnings)


@pytest.mark.parametrize("base", ["T", "C", "A"])
def test_a_base_at_3107_is_unobserved_and_the_run_s_insertion_unknown(base: str) -> None:
    """A T may be the T run's extra base (3109.1T), a C the C at 3106's (3106.1C), an A
    one inserted after 3106 (3106.1A), or a base the aligner shows against the ``N``:
    3107 is unobserved, and the insertion where the base would be stored unknown."""
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    profile.observes_insertions = True
    profile.add_observation(AlleleObservation(PLACEHOLDER, "N", {base: 1.0}))
    profile.add_observation(AlleleObservation(3109, "T", {"T": 1.0}))
    profile.add_observation(AlleleObservation(3106, "C", {"C": 1.0}))
    read = _classifier().read_in_tree_notation(profile)
    anchor = 3109 if base == "T" else 3106
    assert read.insertions == {}
    assert read.get_allele(PLACEHOLDER) is None
    assert PLACEHOLDER in read.unobserved_positions
    assert read.inserted_bases(anchor) is None
    assert read.inserted_bases(3109 + 3106 - anchor) == ""


@pytest.mark.parametrize("full", [False, True])
def test_a_base_at_3107_does_not_count_as_coverage(full: bool) -> None:
    """Left unobserved, 3107 is not covered: a sample observed everywhere but at 3107
    covers 16568 positions of 16569, with or without a base there."""
    covered = []
    for base in (None, "T"):
        profile = AlleleProfile(sample_id="s", source_format="FASTA")
        profile.observes_insertions = True
        profile.assumes_full_coverage = full
        for position, ref in enumerate(rcrs_sequence(), 1):
            if position != PLACEHOLDER:
                profile.add_observation(AlleleObservation(position, ref, {ref: 1.0}))
        if base is not None:
            profile.add_observation(AlleleObservation(PLACEHOLDER, "N", {base: 1.0}))
        else:
            profile.mark_unobserved(PLACEHOLDER)
        read = _classifier().read_in_tree_notation(profile)
        assert PLACEHOLDER not in read.covered_positions
        covered.append(read.coverage_fraction())
    assert covered == [16568 / 16569] * 2
