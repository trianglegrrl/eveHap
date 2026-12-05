"""Short human records are read, not refused as "not human mtDNA" (review-r, B4).

A 120- or 150-bp HVS-I window of L1c1a1a1b has no 20-base stretch that occurs once in
rCRS: its variants are packed closer than every 20 bases. It was refused as "does not
look like human mtDNA", and so were one in five human 120-bp reads with 5% errors. A
record with few such anchors is now judged by its best local alignment to the reference:
human records score far above anything random, shuffled or repeated DNA reaches.
"""

from __future__ import annotations

import json
import random
from functools import cache
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta_placement import (
    ANCHOR_LENGTH,
    MIN_ANCHORS,
    MIN_CHECKED_BASES,
    _local_score,
    place,
    reverse_complement,
)
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import Haplotype, all_haplotypes, haplotype
from tests.truth.writers import write_fasta

REF = rcrs_sequence()
NOT_MT = "does not look like human mtDNA"
TREES = ("rcrs", "rsrs")
#: Window lengths swept over every node's control region
WINDOWS = (100, 120, 150, 200)
#: rCRS positions swept: the control region (16024-576) and 200 bases either side, so
#: that every window of up to 200 bases over it is whole
SWEEP_FIRST, SWEEP_LAST = 15824, 776
#: The control regions with the fewest anchors (review-r's p_refuse4.py)
HARDEST = ("L1c1a1a1b", "L0k1a3", "L5b1", "L1b2", "L0d2b1b")


def _control_region(hap: Haplotype) -> str:
    """The node's sequence over SWEEP_FIRST..16569 then 1..SWEEP_LAST."""
    subs, dels, ins = dict(hap.substitutions), set(hap.deletions), dict(hap.insertions)
    positions = [*range(SWEEP_FIRST, len(REF) + 1), *range(1, SWEEP_LAST + 1)]
    return "".join(
        ("" if pos in dels else subs.get(pos, REF[pos - 1])) + ins.get(pos, "") for pos in positions
    )


@cache
def _control_regions() -> tuple[str, ...]:
    """Every distinct control region of both trees."""
    return tuple(
        sorted({_control_region(hap) for tree in TREES for hap in all_haplotypes(tree).values()})
    )


@cache
def _unique_stretches() -> frozenset[str]:
    """The ANCHOR_LENGTH-base stretches that occur once on circular rCRS."""
    circular = REF + REF[: ANCHOR_LENGTH - 1]
    seen: dict[str, int] = {}
    for start in range(len(REF)):
        kmer = circular[start : start + ANCHOR_LENGTH]
        seen[kmer] = seen.get(kmer, 0) + 1
    return frozenset(kmer for kmer, count in seen.items() if count == 1)


def _few_anchor_windows(region: str, length: int) -> list[str]:
    """The windows of ``region`` of ``length`` bases with fewer than MIN_ANCHORS anchors
    (the others are placed by their anchors and never judged)."""
    unique = _unique_stretches()
    hits = [region[i : i + ANCHOR_LENGTH] in unique for i in range(len(region) - ANCHOR_LENGTH + 1)]
    sums = [0]
    for hit in hits:
        sums.append(sums[-1] + hit)
    stretches = length - ANCHOR_LENGTH + 1
    return [
        region[start : start + length]
        for start in range(len(region) - length + 1)
        if sums[start + stretches] - sums[start] < MIN_ANCHORS
    ]


def _refused(record: str) -> bool:
    try:
        place(record, REF)
    except ValueError as error:
        assert NOT_MT in str(error)
        return True
    return False


def test_no_window_of_any_nodes_control_region_is_refused() -> None:
    """Every window of 100, 120, 150 and 200 bases of each of the 3,525 distinct control
    regions of both trees; 2,623 have fewer than MIN_ANCHORS anchors."""
    judged = {
        w for region in _control_regions() for n in WINDOWS for w in _few_anchor_windows(region, n)
    }
    assert len(judged) > 1000
    assert [w for w in sorted(judged) if _refused(w)] == []


def test_no_coding_region_window_is_refused() -> None:
    rng = random.Random(7)
    for tree in TREES:
        haps = all_haplotypes(tree)
        for node in rng.sample(sorted(haps), 40):
            genome = haps[node].sequence()
            for _ in range(5):
                length = rng.choice(WINDOWS)
                start = rng.randrange(600, 16000 - length)
                assert not _refused(genome[start : start + length]), (tree, node, start, length)


def _with_errors(rng: random.Random, record: str, fraction: float) -> str:
    bases = list(record)
    for i in rng.sample(range(len(bases)), round(len(bases) * fraction)):
        bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)


@pytest.mark.parametrize("errors", [0.05, 0.10])
def test_human_reads_with_errors_are_not_refused(errors: float) -> None:
    """Reads of the hardest control regions with 5% or 10% of their bases wrong, on
    either strand: low quality, but human."""
    rng = random.Random(11)
    regions = [_control_region(haplotype(tree, n)) for tree in TREES for n in HARDEST]
    refused = []
    for _ in range(400):
        region = rng.choice(regions)
        length = rng.choice((100, 120, 150))
        start = rng.randrange(150, len(region) - length - 150)
        read = _with_errors(rng, region[start : start + length], errors)
        read = reverse_complement(read) if rng.random() < 0.5 else read
        refused += [read] if _refused(read) else []
    assert refused == []


def test_a_short_window_without_anchors_is_turned_when_reverse_complemented() -> None:
    window = haplotype("rcrs", "L1c1a1a1b").sequence()[16194:16314]
    assert place(reverse_complement(window), REF).sequence == window


def test_the_reviewers_hvs1_windows_get_their_call(tmp_path: Path) -> None:
    genome = haplotype("rcrs", "L1c1a1a1b").sequence()
    records = [("w120", genome[16194:16314]), ("w150", genome[16167:16317])]
    path = write_fasta(tmp_path / "hvs1.fasta", records)
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.stdout
    rows = json.loads(result.stdout)
    assert [row["status"] for row in rows] == ["ok", "ok"]
    assert [row["haplogroup"] for row in rows] == ["L1c1a1a1b", "L1c1a1a1b"]


# The thresholds, at their boundaries


def _random(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _with_anchors(count: int) -> str:
    """2,000 bases holding ``count`` separate 20-base stretches of rCRS, one anchor each,
    between complemented rCRS (no anchor, and no base agreeing with a stretch's
    neighbours): far too little of the record to be human."""
    complement = str.maketrans("ACGT", "TGCA")
    pieces = [
        REF[s - 90 : s].translate(complement)
        + REF[s : s + 20]
        + REF[s + 20 : s + 110].translate(complement)
        for s in range(500, 500 + 1000 * count, 1000)
    ]
    return ("".join(pieces) + _random(2000, 99))[:2000]


def test_min_anchors_place_a_record_without_judging_it() -> None:
    assert _refused(_with_anchors(MIN_ANCHORS - 1))
    assert not _refused(_with_anchors(MIN_ANCHORS))


def test_a_record_with_too_few_bases_is_read_as_given() -> None:
    assert place(_random(MIN_CHECKED_BASES - 1, 3), REF).warnings == ()
    assert _refused(_random(MIN_CHECKED_BASES, 3))


def test_the_fewest_bases_judged_is_the_measured_50() -> None:
    """Pinned as a number (review-t: 30 for MIN_CHECKED_BASES survived, as the test above
    moves with it): 49 random bases and an N are read as given, 50 random bases refused."""
    assert place(_random(49, 3) + "N", REF).warnings == ()
    assert _refused(_random(50, 3))


def _half_reference(matching: int) -> str:
    """``matching`` bases of rCRS (fewer than MIN_ANCHORS anchors), then random bases up
    to 56 in all; the seed is one where the best local alignment is the rCRS stretch."""
    rng = random.Random(1)
    return REF[2000 : 2000 + matching] + "".join(rng.choice("ACGT") for _ in range(56 - matching))


def test_a_record_scoring_half_its_bases_is_human() -> None:
    assert [_local_score(_half_reference(n), REF) for n in (28, 27)] == [28, 27]
    assert not _refused(_half_reference(28))
    assert _refused(_half_reference(27))
