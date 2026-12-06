"""More reads of one molecule never read less of it (review BB H1, P4).

Before, each sequencing indel seeded a region read only from the reads spanning it, so
the more reads, the more such regions chained, until none spanned them: a node called at
depth 300 fell back at depth 2000. Here a sample with B4'5's 8281-8289d is read at
depths 30 to 10,000 with Illumina-like errors (``_noisy``): a position observed at one
depth is observed, with the same allele, at every higher depth.
"""

from __future__ import annotations

import random
from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.core.profile import AlleleProfile
from tests.truth.bam_writer import Column, _header, _write_read, alignment_columns
from tests.truth.haplotype import Haplotype

# The stretch of rCRS read (1-based, inclusive), the reads' length and depths
FIRST, LAST = 8000, 8600
READ_LENGTH = 100
DEPTHS = (30, 300, 3000, 10000)
# Illumina-like errors: substitutions per base, a run of 3 or more one base longer or
# shorter per run, an indel per base
SUBSTITUTION_RATE = 0.005
RUN_ERROR_RATE = 0.001
INDEL_RATE = 0.00005
MIN_RUN = 3
SAMPLE = Haplotype("s", ((8251, "A"), (8473, "C")), tuple(range(8281, 8290)), (), ())
BASES = "ACGT"


def _run_starts(window: Sequence[Column]) -> set[int]:
    """Indices of the first column of each run of MIN_RUN or more equal read bases."""
    starts, k = set(), 0
    while k < len(window):
        j = k
        while j < len(window) and window[j][1] is not None and window[j][1] == window[k][1]:
            j += 1
        if j - k >= MIN_RUN:
            starts.add(k)
        k = max(j, k + 1)
    return starts


def _noisy(window: Sequence[Column], rng: random.Random) -> list[Column]:
    """The read with errors; a run's length error written at its 5' end (as BWA
    left-aligns it), never at the read's first or last base."""
    runs = _run_starts(window)
    out: list[Column] = [window[0]]
    for k in range(1, len(window) - 1):
        pos, base = window[k]
        if base is None or pos is None or out[-1][0] is None or out[-1][1] is None:
            out.append((pos, base))
            continue
        draw = rng.random()
        if (k in runs and draw < RUN_ERROR_RATE / 2) or draw < INDEL_RATE / 2:
            out.append((pos, None))
        elif (k in runs and draw < RUN_ERROR_RATE) or draw < INDEL_RATE:
            out += [(None, base), (pos, base)]
        elif rng.random() < SUBSTITUTION_RATE:
            out.append((pos, rng.choice([b for b in BASES if b != base])))
        else:
            out.append((pos, base))
    return out + [window[-1]]


def _profile(tmp_path: Path, depth: int) -> AlleleProfile:
    rng = random.Random(depth)
    columns = alignment_columns(SAMPLE)
    first = next(i for i, (pos, _) in enumerate(columns) if pos == FIRST)
    last = next(i for i, (pos, _) in enumerate(columns) if pos == LAST)
    span = last - first + 1
    reads = []
    for _ in range(depth * span // READ_LENGTH):
        start = first + rng.randrange(span - READ_LENGTH + 1)
        reads.append(_noisy(columns[start : start + READ_LENGTH], rng))
    path = tmp_path / f"d{depth}.bam"
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, read in enumerate(sorted(reads, key=lambda r: r[0][0] or 0)):
            _write_read(out, k, read, bool(k % 2))
    pysam.index(str(path))
    return BAMAdapter().extract_profile(str(path))


def _calls(profile: AlleleProfile) -> dict[int, str]:
    return {
        p: allele for p in range(FIRST, LAST + 1) if (allele := profile.get_allele(p)) is not None
    }


@pytest.fixture(scope="module")
def calls(tmp_path_factory: pytest.TempPathFactory) -> dict[int, dict[int, str]]:
    directory = tmp_path_factory.mktemp("depths")
    return {depth: _calls(_profile(directory, depth)) for depth in DEPTHS}


@pytest.mark.parametrize("depth", DEPTHS[1:])
def test_more_reads_never_leave_a_position_unobserved(
    calls: dict[int, dict[int, str]], depth: int
) -> None:
    lower = calls[DEPTHS[DEPTHS.index(depth) - 1]]
    assert {p: calls[depth].get(p) for p in lower} == lower


@pytest.mark.parametrize("depth", DEPTHS)
def test_the_deletion_is_read_at_every_depth(calls: dict[int, dict[int, str]], depth: int) -> None:
    assert [calls[depth].get(p) for p in range(8281, 8290)] == ["-"] * 9
    assert calls[depth][8251] == "A"
