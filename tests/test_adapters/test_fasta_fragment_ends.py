"""A fragment's ends do not say where an indel near them lies (review-p, B4).

A fragment is aligned with free reference ends, so a few bases between its end and an
indel are cheaper to misplace than to open a gap for: a record starting at 8271 read the
8281-8289 deletion as reference, one starting at 8270 read 8279C, one ending 4 bases
after it read 8281G 8282A 8283G. The positions within FRAGMENT_END_MARGIN of each end of
a fragment are not observed.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.fasta import FRAGMENT_END_MARGIN, FASTAAdapter
from evehap.cli import BUNDLED_REFERENCE
from evehap.core.indels import right_align_insertion
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

REF = rcrs_sequence()
FRAGMENT = 300
#: Offsets of the fragment's end from the indel: without the margin these indels were
#: misread up to 19 bases away
OFFSETS = tuple(range(26))

#: (deleted positions, {anchor: inserted bases}) in their 3'-most placement
INDELS = {
    "8281-8289d": (frozenset(range(8281, 8290)), {}),
    "309.1C": (frozenset(), {309: "C"}),
    "315.1C": (frozenset(), {315: "C"}),
    "16193.1C": (frozenset(), {16193: "C"}),
    "523-524d": (frozenset({523, 524}), {}),
    # Tandem duplications, misread 31 and 40 positions from the end with no margin
    "7812.AGTCCTCAT": (frozenset(), {7812: "AGTCCTCAT"}),
    "6963.GGTGGCCTGA": (frozenset(), {6963: "GGTGGCCTGA"}),
}


def _sample(deleted: frozenset, inserted: dict) -> tuple[str, int]:
    """The genome with the indel, and the index of its first deleted or inserted base
    (the base after the deletion)."""
    parts: list[str] = []
    first = None
    for pos in range(1, len(REF) + 1):
        if pos in deleted and first is None:
            first = len(parts)
        if pos not in deleted:
            parts.append(REF[pos - 1])
        if pos in inserted and first is None:
            first = len(parts)
        parts.extend(inserted.get(pos, ""))
    assert first is not None
    return "".join(parts), first


def _profile(tmp_path: Path, sequence: str) -> AlleleProfile:
    path = write_fasta(tmp_path / "f.fasta", [("f", sequence)])
    return FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))


def _misreads(profile: AlleleProfile, deleted: frozenset, inserted: dict) -> list:
    wrong = [
        pos
        for pos, obs in profile.observations.items()
        if obs.major_allele != ("-" if pos in deleted else REF[pos - 1])
    ]
    wrong += [a for a, bases in profile.insertions.items() if inserted.get(a) != bases]
    wrong += [
        a
        for a, bases in inserted.items()
        if {a, a + 1} <= set(profile.observations)
        and a not in profile.unobserved_positions
        and profile.insertions.get(a) != bases
    ]
    return sorted(wrong)


@pytest.mark.parametrize("name", list(INDELS))
def test_an_indel_near_a_fragment_end_is_not_misread(tmp_path: Path, name: str) -> None:
    deleted, inserted = INDELS[name]
    genome, first = _sample(deleted, inserted)
    size = len(deleted) + sum(map(len, inserted.values()))
    found = {}
    for t in OFFSETS:
        for end, fragment in (
            ("start", genome[first - t : first - t + FRAGMENT]),
            ("end", genome[first + size + t - FRAGMENT : first + size + t]),
        ):
            wrong = _misreads(_profile(tmp_path, fragment), deleted, inserted)
            if wrong:
                found[(end, t)] = wrong
    assert not found


def test_a_clean_fragment_loses_only_the_margin_at_each_end(tmp_path: Path) -> None:
    profile = _profile(tmp_path, REF[6000:12000])
    margin = FRAGMENT_END_MARGIN
    assert profile.covered_positions == set(range(6001 + margin, 12001 - margin))


@pytest.mark.parametrize("cut", range(1, 9))
def test_a_fragment_ending_inside_an_insertion_reports_no_insertion(
    tmp_path: Path, cut: int
) -> None:
    """A record ending (or starting) part-way through inserted bases shows only some of
    them: the insertion is at its end margin and not reported."""
    deleted, inserted = INDELS["7812.AGTCCTCAT"]
    genome, first = _sample(deleted, inserted)
    for fragment in (
        genome[first + cut - FRAGMENT : first + cut],
        genome[first + cut :][:FRAGMENT],
    ):
        profile = _profile(tmp_path, fragment)
        assert not profile.insertions
        assert not _misreads(profile, deleted, inserted)


@pytest.mark.parametrize("name", ["309.1C", "16193.1C", "7812.AGTCCTCAT"])
def test_an_insertion_is_reported_only_between_two_observed_positions(
    tmp_path: Path, name: str
) -> None:
    """An insertion at or beside an end margin is not reported: its anchor or the next
    position is not observed."""
    deleted, inserted = INDELS[name]
    genome, first = _sample(deleted, inserted)
    for t in range(FRAGMENT_END_MARGIN - 3, FRAGMENT_END_MARGIN + 3):
        for fragment in (genome[first - t :][:FRAGMENT], genome[: first + t][-FRAGMENT:]):
            profile = _profile(tmp_path, fragment)
            for anchor in profile.insertions:
                assert {anchor, anchor + 1} <= profile.covered_positions


#: Tandem duplications of 20-30 bases that the free ends misplaced while the margin
#: counted reference positions (review-r p_frag.py, b-fasta3 p_margin.py): a false gap
#: at an end used the margin up, so they were misread up to 46 bases from an end
DUPLICATIONS = {"dup20": (2540, 20), "dup24": (7722, 24), "dup27": (14214, 27), "dup30": (8028, 30)}


@pytest.mark.parametrize("name", list(DUPLICATIONS))
def test_a_duplication_near_a_fragment_end_is_not_misread(tmp_path: Path, name: str) -> None:
    """The margin counts the record's own bases, so a false gap does not use it up."""
    anchor, size = DUPLICATIONS[name]
    stored, bases = right_align_insertion(anchor, REF[anchor - size : anchor], REF)
    deleted, inserted = frozenset(), {stored: bases}
    genome = REF[:anchor] + REF[anchor - size : anchor] + REF[anchor:]
    found = {}
    for t in range(0, 61, 2):
        for end, fragment in (
            ("start", genome[anchor - t :][:500]),
            ("end", genome[: anchor + size + t][-500:]),
        ):
            wrong = _misreads(_profile(tmp_path, fragment), deleted, inserted)
            if wrong:
                found[(end, t)] = wrong
    assert not found


def test_a_window_with_dense_variants_near_its_end_keeps_them(tmp_path: Path) -> None:
    """L0k1a3's HVS-I has a variant every few bases (16172C 16187T 16189C 16209C 16223T
    16230G 16234T 16243C): a margin whose gapless run had to start with 12 matching bases
    reached 82 positions in from the window's end and hid all four sites in its middle."""
    window = haplotype("rcrs", "L0k1a3").sequence()[16100:16250]
    path = write_fasta(tmp_path / "one.fasta", [("one", window)])
    profile = FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))
    assert len(profile.covered_positions) == len(window) - 2 * FRAGMENT_END_MARGIN
    assert {(p, alt) for p, _, alt in profile.get_variants()} >= {
        (16172, "C"),
        (16187, "T"),
        (16189, "C"),
        (16209, "C"),
    }


@pytest.mark.parametrize("code", ["N", "R"])
def test_an_unread_base_near_a_fragment_end_does_not_lengthen_its_margin(
    tmp_path: Path, code: str
) -> None:
    """N and ambiguity codes are not mismatches: one among the first MARGIN_SEED bases
    leaves the margin where it was (review-t: counting it a mismatch survived, which
    restarts the margin after it and drops up to MARGIN_SEED more positions)."""
    start = 5000
    clean = REF[start : start + FRAGMENT]
    masked = clean[:3] + code + clean[4:-4] + code + clean[-3:]
    assert _profile(tmp_path, masked).covered_positions == (
        _profile(tmp_path, clean).covered_positions
    )
