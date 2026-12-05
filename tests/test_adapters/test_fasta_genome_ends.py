"""A complete genome is read the same wherever its record starts (review-r, B4).

Three ways a genome record was misread where its own start and end meet: junk before
position 1 ending in G looked like a rotation and was read as up to 34 false variants at
16520-16569; a genome rotated by 1-21 bases with a variant or N near the origin was
not rotated, and read as deletions plus an insertion; and a genome rotated by 298-310
with 315.1C was rotated one base off, giving false 302C/309T/310C. A complete genome not
starting at the origin is now cut at an anchor near the middle of the reference, so that
its own start and end meet inside the alignment; bases inserted there are not known to
be the genome's and are reported unobserved.
"""

from __future__ import annotations

import dataclasses
import random
from pathlib import Path

import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_junction import Column, _trusted_span
from evehap.adapters.fasta_placement import ROTATED, place, reverse_complement
from evehap.cli import BUNDLED_REFERENCE
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

REF = rcrs_sequence()

#: The review's junction cases (p_near.py), on H1
JUNCTION_CASES = {
    "16566A": {"subs": {16566: "A"}},
    "3C": {"subs": {3: "C"}},
    "16566A+3C": {"subs": {16566: "A", 3: "C"}},
    "N@16569": {"subs": {16569: "N"}},
    "N@1": {"subs": {1: "N"}},
    "16519C+73G": {"subs": {16519: "C", 73: "G"}},
}
SHIFTS = [*range(1, 61), *range(-60, 0)]


def _planted(
    node: str, subs: dict[int, str] | None = None, ins: dict[int, str] | None = None
) -> str:
    hap = haplotype("rcrs", node)
    return dataclasses.replace(
        hap,
        substitutions=tuple(sorted({**dict(hap.substitutions), **(subs or {})}.items())),
        insertions=tuple(sorted({**dict(hap.insertions), **(ins or {})}.items())),
    ).sequence()


def _rotated(genome: str, shift: int) -> str:
    shift %= len(genome)
    return genome[shift:] + genome[:shift]


def _profile(tmp_path: Path, sequence: str) -> AlleleProfile:
    path = write_fasta(tmp_path / "one.fasta", [("one", sequence)])
    return FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))


def _assert_reads_like(profile: AlleleProfile, genome: AlleleProfile) -> None:
    assert sorted(profile.get_variants()) == sorted(genome.get_variants())
    assert profile.insertions == genome.insertions
    assert profile.covered_positions == genome.covered_positions


@pytest.mark.parametrize("case", list(JUNCTION_CASES))
def test_every_rotation_near_the_origin_is_cut_like_any_other(case: str) -> None:
    """Every rotation by 1-60 bases either way is cut at the same anchor as a rotation
    by 8,000, so it is aligned, and read, exactly like it."""
    genome = _planted("H1", **JUNCTION_CASES[case])
    far = place(_rotated(genome, 8000), REF)
    for shift in SHIFTS:
        near = place(_rotated(genome, shift), REF)
        assert (near.sequence, near.rotation) == (far.sequence, far.rotation), shift


@pytest.mark.parametrize("case", list(JUNCTION_CASES))
@pytest.mark.parametrize("shift", [5, -20])
def test_a_genome_rotated_near_the_origin_reads_like_the_genome(
    tmp_path: Path, case: str, shift: int
) -> None:
    genome = _planted("H1", **JUNCTION_CASES[case])
    profile = _profile(tmp_path, _rotated(genome, shift))
    _assert_reads_like(profile, _profile(tmp_path, genome))
    assert ROTATED in profile.input_warnings


@pytest.mark.parametrize("turn", [False, True], ids=["forward", "reverse-complement"])
@pytest.mark.parametrize("junk", [2, 3, 5, 10, 20, 30, 50, 60])
def test_junk_ending_in_g_before_a_genome_is_not_read(
    tmp_path: Path, junk: int, turn: bool
) -> None:
    """rCRS 16569 is G, so junk ending in G plus the genome's first 19 bases occurs in
    circular rCRS across the origin. Junk ending like the genome (TG) is left out: it
    may repeat the genome's last bases, a tandem duplication read as an insertion."""
    genome = _planted("H1", subs={16519: "C", 73: "G"})
    rng = random.Random(junk)
    bases = genome[-2:]
    while genome.endswith(bases[-2:]):
        bases = "".join(rng.choice("ACGT") for _ in range(junk - 1)) + "G"
    record = bases + genome
    profile = _profile(tmp_path, reverse_complement(record) if turn else record)
    _assert_reads_like(profile, _profile(tmp_path, genome))
    assert ROTATED not in profile.input_warnings


@pytest.mark.parametrize("shift", range(298, 311))
def test_a_rotation_just_before_an_insertion_is_cut_at_the_right_base(
    tmp_path: Path, shift: int
) -> None:
    """315.1C lies between the record's start and its first anchor (review-r dbg300.py):
    no false substitution or deletion, and 315.1C is read or, this close to the
    record's own start, unobserved; never another insertion."""
    genome = _planted("H1", ins={315: "C"})
    profile = _profile(tmp_path, _rotated(genome, shift))
    unrotated = _profile(tmp_path, genome)
    assert sorted(profile.get_variants()) == sorted(unrotated.get_variants())
    assert profile.covered_positions == unrotated.covered_positions
    assert set(profile.insertions.items()) <= set(unrotated.insertions.items())
    assert profile.inserted_bases(315) in ("C", None)


@pytest.mark.parametrize("junk", [5, 30])
def test_junk_before_a_rotated_genome_is_not_read_as_variants(tmp_path: Path, junk: int) -> None:
    """Junk before a genome rotated by 8,000 lies where its own ends meet: inserted bases
    there are reported unobserved, not as an insertion (review-r p_ends.py)."""
    genome = _planted("U5b1")
    record = "".join(random.Random(junk).choice("ACGT") for _ in range(junk)) + _rotated(
        genome, 8000
    )
    profile = _profile(tmp_path, record)
    _assert_reads_like(profile, _profile(tmp_path, genome))
    assert ROTATED in profile.input_warnings


def _junk(count: int, seed: int) -> str:
    return "".join(random.Random(seed).choice("ACGT") for _ in range(count))


@pytest.mark.parametrize("turn", [False, True], ids=["forward", "reverse-complement"])
@pytest.mark.parametrize("junk", [1, 2, 13, 40])
def test_junk_after_a_genome_is_not_an_insertion(tmp_path: Path, junk: int, turn: bool) -> None:
    """Junk after a genome that starts at the origin was read as bases inserted after
    16569 (review-t): it is now cut like junk anywhere else, and unobserved."""
    genome = _planted("H1")
    record = genome + _junk(junk, junk)
    profile = _profile(tmp_path, reverse_complement(record) if turn else record)
    assert 16569 not in profile.insertions
    assert sorted(profile.get_variants()) == sorted(_profile(tmp_path, genome).get_variants())
    assert ROTATED not in profile.input_warnings


@pytest.mark.parametrize("side", ["before", "after"])
@pytest.mark.parametrize("junk", [8, 13, 30])
def test_junk_longer_than_the_rotation_keeps_rotated(tmp_path: Path, junk: int, side: str) -> None:
    """A genome rotated by 9 with more junk than that at one end runs across the origin
    all the same (review-t: ROTATED was lost)."""
    rotated = _rotated(_planted("H1"), 9)
    record = _junk(junk, 3) + rotated if side == "before" else rotated + _junk(junk, 3)
    assert ROTATED in _profile(tmp_path, record).input_warnings


@pytest.mark.parametrize("shift", range(1, 11))
def test_a_genome_starting_just_before_the_origin_is_rotated(tmp_path: Path, shift: int) -> None:
    profile = _profile(tmp_path, _rotated(_planted("U5b1"), -shift))
    assert ROTATED in profile.input_warnings


@pytest.mark.parametrize("trim", [1, 2, 5])
def test_a_genome_trimmed_at_its_start_is_not_rotated(tmp_path: Path, trim: int) -> None:
    """Without its first base, the genome's last base G can be aligned to position 1 (also
    G) as well as to 16569: that is not a record running across the origin (review-t)."""
    genome = _planted("H1")
    profile = _profile(tmp_path, genome[trim:])
    assert ROTATED not in profile.input_warnings
    assert profile.get_allele(16569) == "G"


def test_the_trusted_span_starts_where_its_first_anchor_run_starts() -> None:
    """From the first base of the first ANCHOR_LENGTH matching bases in a row to the last
    of the last (review-t: starting it at the run's end survived; no inserted base can
    lie inside a run, so only this pins it)."""
    junk = [Column(offset, 100, True, False, "A") for offset in range(3)]
    run = [Column(offset, 98 + offset, False, True, "C") for offset in range(3, 3 + 25)]
    assert _trusted_span([*junk, *run]) == (3, 27)
    assert _trusted_span(junk) == (0, 2)
