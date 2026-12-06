"""Edges of the indel reading review BB's mutants survived (review BB, low).

Each test fails with the mutant it names (``bbmut.py``) and passes without it. Two
survivors are equivalent and have no test: M5 (``region_alleles._rotated`` with
``as_fasta`` moving a deletion across a mismatched pair) cannot be reached, because the
move would turn a mismatch into a match, so the global alignment it is given was not
optimal (no difference in 200,000 random cases); M7 (``bam_insertion_evidence._windows``
widening only at the substituted positions, not one either side) cannot change a
window, because a substitution two positions outside it cannot lengthen a run unless the
position between is substituted too (none in 100,000 random cases).
"""

from __future__ import annotations

from collections import Counter

from evehap.adapters.bam_indels import IndelCounts, call_insertions
from evehap.adapters.bam_insertion_evidence import unspanned_anchors
from evehap.adapters.region_alleles import read_allele


def test_a_sequence_inserting_beside_the_majors_insertion_reads_as_rcrs_after_it() -> None:
    """The major inserts a C before the region's first base; a sequence inserts a G more
    there. Its gap stays at the major's own (``_MajorShape.keeps``: the base after one
    the major inserts), so it inserts CG and shows rCRS's G at the first position,
    rather than a C before and a G after it (M4: ``at - 1 in self.free`` dropped)."""
    reference = "GTGCCCCCCCCCCTCA"
    allele = read_allele(reference, "C" + reference, "CG" + reference)
    assert allele.inserted == ((-1, (0, 1)),)
    assert allele.shown[0] == (0, "G", 2)


def test_as_many_reads_as_min_depth_call_an_insertion() -> None:
    """One read inserting a C at min-depth 1 calls it (M8: ``total <= min_depth``
    left it unknown, so a single read never showed an insertion)."""
    counts = IndelCounts(insertions={500: Counter({"C": 1})})
    assert call_insertions(counts, 1, 0.9) == ({500: "C"}, set())


def test_a_run_the_sample_lengthens_ends_where_its_repeat_does() -> None:
    """rCRS 214-220 is AATTAAT; anchor 218 stores TA and TTA. With 217A and 218T the
    sample shows TATAT from 216, and 219 (A) does not continue it: a read ending at 219
    spans the window. Starting the search one base further (M13) skipped 219 and ran
    the window on to 221, so that read no longer spanned it."""
    assert unspanned_anchors({(100, 218): 1}, [218], 1, {217: "A", 218: "T"}) == set()
