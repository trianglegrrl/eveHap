"""FASTA fragments, reverse complements and rotated records (TASKS.md B4).

Global alignment recorded the unsequenced ends of a fragment as covered deletions, so
three fragments of one genome came out as three confident rows each with coverage
0.9998. A reverse complement made the aligner raise OverflowError, and a genome starting
elsewhere on the circle got a wrong call. Now only the reference positions a record
aligns to are observed; a reverse complement is read turned (REVERSE_COMPLEMENTED) and a
rotated record is read around the origin (ROTATED); a file whose records are all much
shorter than the genome gets one warning that they look like fragments.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.adapters.fasta import FRAGMENT_END_MARGIN, FASTAAdapter
from evehap.adapters.fasta_placement import (
    REVERSE_COMPLEMENTED,
    ROTATED,
    place,
    reverse_complement,
)
from evehap.cli import BUNDLED_REFERENCE, main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

GENOME = haplotype("rcrs", "J1c2").sequence()
REF = rcrs_sequence()
FRAGMENT_NOTE = "look like fragments"


def _run(path: Path) -> Result:
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    return CliRunner().invoke(main, args)


def _rows(tmp_path: Path, records: list[tuple[str, str]]) -> tuple[list, Result]:
    result = _run(write_fasta(tmp_path / "in.fasta", records))
    return json.loads(result.stdout), result


def _profile(tmp_path: Path, sequence: str):
    path = write_fasta(tmp_path / "one.fasta", [("one", sequence)])
    return FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))


# Placement


def test_a_forward_genome_or_fragment_is_read_as_given() -> None:
    assert place(GENOME, REF) == (GENOME, 0, (), None)
    assert place(GENOME[6000:12000], REF) == (GENOME[6000:12000], 0, (), None)


def test_a_reverse_complement_is_turned() -> None:
    assert place(reverse_complement(GENOME), REF) == (GENOME, 0, (REVERSE_COMPLEMENTED,), None)


def test_a_rotated_genome_is_cut_where_its_anchor_is() -> None:
    """Cut at the anchor nearest the reference's middle: record and reference then
    start at the same base (ROTATED is decided once it is aligned)."""
    rotated = REF[8000:] + REF[:8000]
    sequence, rotation, warnings, cut = place(rotated, REF)
    assert sequence == REF[rotation:] + REF[:rotation]
    assert (rotation - 8000, warnings) == (cut, ())
    assert place(reverse_complement(rotated), REF) == (
        sequence,
        rotation,
        (REVERSE_COMPLEMENTED,),
        cut,
    )


#: Rotations near the origin from either side, a few and many bases (review-p B4 probe:
#: a genome rotated by 1-50 was read as given, giving 1-50d and an insertion at 16569)
ROTATIONS = (1, 2, 10, 49, 50, 51, 8000, 16540, 16568)


@pytest.mark.parametrize("turn", [False, True], ids=["forward", "reverse-complement"])
@pytest.mark.parametrize("shift", ROTATIONS)
def test_a_genome_rotated_by_any_amount_reads_like_the_genome(
    tmp_path: Path, shift: int, turn: bool
) -> None:
    forward = _profile(tmp_path, GENOME)
    rotated = GENOME[shift:] + GENOME[:shift]
    profile = _profile(tmp_path, reverse_complement(rotated) if turn else rotated)
    assert sorted(profile.get_variants()) == sorted(forward.get_variants())
    assert profile.insertions == forward.insertions
    assert profile.covered_positions == forward.covered_positions
    assert ROTATED in profile.input_warnings


def test_a_rotated_genome_with_a_deletion_after_its_start_is_rotated_at_its_start(
    tmp_path: Path,
) -> None:
    """The anchors before 8281-8289d say the record starts at 8000, the more numerous
    ones after it say 8009: the first anchor agreeing with them within the indel slack
    gives the start."""
    deleted = REF[:8280] + REF[8289:]
    forward = _profile(tmp_path, deleted)
    profile = _profile(tmp_path, deleted[8000:] + deleted[:8000])
    assert sorted(profile.get_variants()) == sorted(forward.get_variants())
    assert {pos for pos, _, alt in forward.get_variants() if alt == "-"} == set(range(8281, 8290))


@pytest.mark.parametrize("shift", [10, 8000])
def test_a_rotated_genome_keeps_its_insertions_where_they_are(tmp_path: Path, shift: int) -> None:
    """Inserted bases are anchored at their reference position, not at their place in
    the rotated reference (review-p: a surviving mutant)."""
    inserted = REF[:309] + "C" + REF[309:16193] + "C" + REF[16193:]
    forward = _profile(tmp_path, inserted)
    profile = _profile(tmp_path, inserted[shift:] + inserted[:shift])
    assert profile.insertions == forward.insertions == {309: "C", 16193: "C"}


@pytest.mark.parametrize(
    "record",
    [REF[:-30], REF[3000:5000] + REF[4970:6000]],
    ids=["trimmed-end", "duplication"],
)
def test_a_record_starting_at_its_start_is_read_as_given(record: str) -> None:
    """(A genome with junk after it is cut like any other: test_fasta_genome_ends.py.)"""
    assert place(record, REF) == (record, 0, (), None)


@pytest.mark.parametrize(
    ("record", "deleted"),
    [(REF[24:], set(range(1, 25))), ("ACGTA" + REF, set())],
    ids=["trimmed-start", "junk-prefix"],
)
def test_a_genome_that_does_not_cross_the_origin_is_not_rotated(
    tmp_path: Path, record: str, deleted: set[int]
) -> None:
    """Cut, as it does not start at the origin, but read as not running across it."""
    profile = _profile(tmp_path, record)
    assert {pos for pos, _, alt in profile.get_variants() if alt == "-"} == deleted
    assert len(profile.get_variants()) == len(deleted)
    assert ROTATED not in profile.input_warnings


def test_a_record_without_anchors_is_read_as_given() -> None:
    masked = "".join("N" if i % 2 else base for i, base in enumerate(REF))
    assert place(masked, REF) == (masked, 0, (), None)
    assert place("ACGTACGTACGT", REF) == ("ACGTACGTACGT", 0, (), None)


# Fragments: only the positions a record aligns to are observed, less the end margins


def test_a_fragment_observes_only_its_own_positions(tmp_path: Path) -> None:
    profile = _profile(tmp_path, GENOME[:8000])
    assert max(profile.covered_positions) <= 8000
    assert profile.coverage_fraction() < 0.5


def test_a_middle_fragment_observes_only_its_own_positions(tmp_path: Path) -> None:
    profile = _profile(tmp_path, REF[6000:12000])
    margin = FRAGMENT_END_MARGIN
    assert profile.covered_positions == set(range(6001 + margin, 12001 - margin))


def test_fragments_of_one_genome_are_not_confident_full_coverage_rows(tmp_path: Path) -> None:
    """The review's frag.fasta: 6000 + 6000 + 4569 bp of one genome."""
    pieces = [GENOME[:6000], GENOME[6000:12000], GENOME[12000:]]
    rows, result = _rows(tmp_path, [(f"frag{k}", piece) for k, piece in enumerate(pieces)])
    assert [r["sample_id"] for r in rows] == ["frag0", "frag1", "frag2"]
    for row, piece in zip(rows, pieces, strict=True):
        observed = len(piece) - 2 * FRAGMENT_END_MARGIN
        assert row["coverage_fraction"] == pytest.approx(observed / len(REF), abs=0.002)
        assert "LOW_COVERAGE" in row["warnings"]
    assert result.stderr.count(FRAGMENT_NOTE) == 1


@pytest.mark.parametrize(
    "records",
    [[("one", GENOME[:6000])], [("a", GENOME), ("b", GENOME[:6000])]],
    ids=["single-short-record", "one-full-length"],
)
def test_no_fragment_note_unless_every_record_is_short(
    tmp_path: Path, records: list[tuple[str, str]]
) -> None:
    _, result = _rows(tmp_path, records)
    assert FRAGMENT_NOTE not in result.stderr


# Reverse complement and rotation, through the CLI


@pytest.mark.parametrize(
    ("sequence", "warnings"),
    [
        (reverse_complement(GENOME), [REVERSE_COMPLEMENTED]),
        (GENOME[8000:] + GENOME[:8000], [ROTATED]),
        (reverse_complement(GENOME[5000:] + GENOME[:5000]), [REVERSE_COMPLEMENTED, ROTATED]),
    ],
    ids=["reverse-complement", "rotated", "both"],
)
def test_turned_and_rotated_genomes_get_the_genomes_call(
    tmp_path: Path, sequence: str, warnings: list[str]
) -> None:
    (forward,), _ = _rows(tmp_path, [("s", GENOME)])
    (row,), result = _rows(tmp_path, [("s", sequence)])
    assert result.exit_code == 0, result.stderr
    assert row["haplogroup"] == forward["haplogroup"] == "J1c2"
    assert [w for w in row["warnings"] if w in (REVERSE_COMPLEMENTED, ROTATED)] == warnings
    assert row["coverage_fraction"] == pytest.approx(forward["coverage_fraction"], abs=0.001)


def test_a_control_region_read_across_the_origin(tmp_path: Path) -> None:
    """16024-16569 then 1-576, as one record: every one of its positions but the end
    margins is observed, and no other."""
    profile = _profile(tmp_path, REF[16023:] + REF[:576])
    margin = FRAGMENT_END_MARGIN
    expected = set(range(16024 + margin, 16570)) | set(range(1, 577 - margin))
    assert profile.covered_positions == expected
    assert not profile.get_variants()
    assert ROTATED in profile.input_warnings
