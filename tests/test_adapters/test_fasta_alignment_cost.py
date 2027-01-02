"""What a FASTA record costs to read (TASKS.md F3, F1, B5).

F3: an N or another ambiguity code is missing, not a difference, when deciding whether
a record of the reference's length needs aligning: a 16,569-bp record with N runs took
the alignment path (2-5 s) instead of the direct comparison.
"""

from __future__ import annotations

import random
import time
from typing import Any

import pytest

from evehap.adapters import fasta_alignment, fasta_placement
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_alignment import (
    FREE_ENDS,
    MAX_ALIGNED_CELLS,
    NO_FREE_ENDS,
    SPLIT_SPACING,
)
from evehap.adapters.fasta_placement import (
    ANCHOR_LENGTH,
    COMPLETE_GENOME_SLACK,
    REVERSE_COMPLEMENTED,
    place,
    reverse_complement,
)
from evehap.cli import TREE_TYPES
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from tests.truth.haplotype import haplotype

REF = rcrs_sequence()
REFERENCE = str(TREE_TYPES["rcrs"]["reference"])
H2A2A1 = haplotype("rcrs", "H2a2a1").sequence()
#: Seconds to judge both strands of a genome masked base by base, twice (0.2-0.4 s with
#: parasail on the VM; Biopython's aligner took 11 s)
JUDGING_SECONDS = 3
#: Seconds to refuse a record whose alignment is over the cap, with parasail (judging its
#: strand, about 0.4 s; without parasail Biopython's aligner judges it in 6 s on an M-series
#: Mac and 15 s on a GitHub macOS runner, so the bound is not checked there)
REFUSING_SECONDS = 8


def _calls(adapter: FASTAAdapter, sequence: str) -> dict[int, dict[str, float]]:
    profile = adapter._profile("s", sequence)
    return {pos: dict(obs.alleles) for pos, obs in profile.observations.items()}


def _aligned(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Records each sample handed to the aligner from now on."""
    aligned: list[str] = []
    real = FASTAAdapter._align_sequences

    def recording(self: FASTAAdapter, ref: str, sample: str, *args: Any) -> object:
        aligned.append(sample)
        return real(self, ref, sample, *args)

    monkeypatch.setattr(FASTAAdapter, "_align_sequences", recording)
    return aligned


def _masked(code: str, runs: list[tuple[int, int]]) -> str:
    """rCRS with ``code`` over each 0-based [start, end) of ``runs`` and 73G."""
    bases = list(REF)
    for start, end in runs:
        bases[start:end] = code * (end - start)
    bases[72] = "G"
    return "".join(bases)


@pytest.mark.parametrize("code", ["N", "n", "R", "Y"])
def test_a_masked_record_of_the_references_length_is_not_aligned(
    monkeypatch: pytest.MonkeyPatch, code: str
) -> None:
    record = _masked(code, [(1000, 1600), (9000, 9300)])
    adapter = FASTAAdapter(reference_path=REFERENCE)
    aligned = _aligned(monkeypatch)
    calls = _calls(adapter, record)
    assert aligned == []
    assert calls[73] == {"G": 1.0}
    assert calls == _calls(FASTAAdapter(reference_path=REFERENCE, force_alignment=True), record)


def test_a_record_with_more_than_the_threshold_of_real_differences_is_still_aligned(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Only ambiguity codes are missing: a base that differs still counts."""
    bases = list(_masked("N", [(1000, 1600)]))
    for i in range(2000, 2000 + 3 * (FASTAAdapter.NAIVE_DIFF_THRESHOLD + 1), 3):
        bases[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}.get(bases[i], "A")
    aligned = _aligned(monkeypatch)
    FASTAAdapter(reference_path=REFERENCE)._profile("s", "".join(bases))
    assert len(aligned) == 1


# F1: the two local alignments that judge a record's strand (``_judged_reverse``) took
# 1.5-5 s each for a genome masked base by base. parasail's striped Smith-Waterman gives
# the same score (the same scoring, N scoring 0) in a tenth of a second; without it
# (no wheel for the machine) Biopython's aligner gives it, slowly.


def _mutated(rng: random.Random, sequence: str, rate: float, masked: float) -> str:
    out = []
    for base in sequence:
        roll = rng.random()
        if roll < masked:
            out.append("N")
        elif roll < masked + rate:
            out.append(rng.choice("ACGTRYN"))
        elif roll < masked + 1.2 * rate:
            continue  # a deletion
        elif roll < masked + 1.4 * rate:
            out.append(base + rng.choice("ACGT"))  # an insertion
        else:
            out.append(base)
    return "".join(out)


def test_the_local_score_is_biopythons() -> None:
    pytest.importorskip("parasail")
    rng = random.Random(20261209)
    for _ in range(150):
        length = rng.choice([5, 30, 60, 200, 1000])
        start = rng.randrange(len(REF))
        record = _mutated(
            rng, (REF + REF)[start : start + length], rng.choice([0, 0.05, 0.2, 0.6]), 0.1
        )
        if rng.random() < 0.3:
            record = reverse_complement(record)
        if rng.random() < 0.1:
            record = "".join(rng.choice("ACGTN") for _ in range(length))
        circular = REF + REF[: len(record)]
        expected = fasta_placement._biopython_local_score(record, circular)
        assert fasta_placement._local_score(record, REF) == expected, record


def test_a_genome_masked_base_by_base_is_judged_in_a_fraction_of_the_time() -> None:
    """The six half-masked G2a1 records of test_determinism.py took 18.2 s to judge."""
    pytest.importorskip("parasail")
    rng = random.Random(5)
    genome = "".join(base if rng.random() < 0.5 else "N" for base in REF)
    start = time.perf_counter()
    assert place(genome, REF).warnings == ()
    assert place(reverse_complement(genome), REF).warnings == (REVERSE_COMPLEMENTED,)
    assert time.perf_counter() - start < JUDGING_SECONDS


# F1: a genome one base short of rCRS took 1.7-5.7 s and about 780 MB to align whole.
# It is aligned in pieces cut in the middle of exact unique 20-base matches, which join
# into the alignment the whole gives.


def _whole(monkeypatch: pytest.MonkeyPatch) -> None:
    """Align every record whole from now on, as before F1."""
    monkeypatch.setattr(fasta_alignment, "cuts", lambda *plan: [])


def _profile(sequence: str) -> dict[str, Any]:
    return vars(FASTAAdapter(reference_path=REFERENCE)._profile("s", sequence))


def _tables(monkeypatch: pytest.MonkeyPatch) -> list[int]:
    """Records the cells of each table the aligner fills from now on: the product of the
    two lengths, which its time and memory follow. A cost is bounded by these counts and
    not by the clock: on a shared CI runner a read of 0.1 s took 2.8 s, over its 2 s."""
    tables: list[int] = []
    real = fasta_alignment._align_piece

    def recording(aligner: object, ref: str, sample: str) -> tuple[str, str]:
        tables.append(len(ref) * len(sample))
        return real(aligner, ref, sample)

    monkeypatch.setattr(fasta_alignment, "_align_piece", recording)
    return tables


def test_a_genome_one_base_short_is_aligned_in_pieces(monkeypatch: pytest.MonkeyPatch) -> None:
    """Whole, its table is 16,569 by 16,568: 275 million cells. In pieces, only the one
    that lacks the base is aligned (568 by 567), so every table together is smaller than
    one of three cut spacings a side."""
    record = REF[:5000] + REF[5001:]
    tables = _tables(monkeypatch)
    profile = _profile(record)
    assert sum(tables) < (3 * SPLIT_SPACING) ** 2
    assert profile["observations"][5001].alleles == {"-": 1.0}
    _whole(monkeypatch)
    assert _profile(record) == profile


@pytest.mark.parametrize(
    ("tree_type", "node", "cut"),
    [
        ("rcrs", "L3e2b1a", None),  # 16,570 bp: dense variants, 2156.1A, 8281-8289d
        ("rsrs", "L0d1a", None),
        ("rcrs", "H2a2a1", (6000, 7500)),  # a fragment
        ("rcrs", "U5a1", (15500, 500)),  # a fragment read across the origin
    ],
)
def test_the_pieces_join_into_the_whole_alignment(
    monkeypatch: pytest.MonkeyPatch, tree_type: str, node: str, cut: tuple[int, int] | None
) -> None:
    sequence = haplotype(tree_type, node).sequence()
    if cut is not None:
        first, last = cut
        sequence = sequence[first:last] if first < last else sequence[first:] + sequence[:last]
    pieces = _profile(sequence)
    _whole(monkeypatch)
    assert _profile(sequence) == pieces


def test_a_reverse_complement_one_base_long_is_read_as_the_genome() -> None:
    record = REF[:9000] + "A" + REF[9000:]
    turned = _profile(reverse_complement(record))
    assert turned["input_warnings"] == [REVERSE_COMPLEMENTED]
    assert turned["observations"] == _profile(record)["observations"]


def test_cuts_lie_inside_exact_matches_in_order() -> None:
    record = REF[:5000] + REF[5001:12000] + "TTT" + REF[12000:]
    found = fasta_alignment.cuts(REF, record)
    assert len(found) >= 10
    assert found == sorted(found)
    half = ANCHOR_LENGTH // 2
    for i, r in found:
        assert record[i - half : i + half] == REF[r - half : r + half]
    assert all(b[0] - a[0] >= SPLIT_SPACING for a, b in zip(found, found[1:], strict=False))


def test_a_genome_one_base_short_is_cut_about_every_500_bases() -> None:
    """R18: 16,568 bases with cuts at least 500 apart have at most 32, and a cut needs 140
    bases the same, which rCRS one base short has everywhere but at the base missing. At
    1,000 apart there were at most 15."""
    record = REF[:5000] + REF[5001:]
    assert 28 <= len(fasta_alignment.cuts(REF, record)) <= 32


def test_a_record_without_anchors_is_one_piece() -> None:
    rng = random.Random(3)
    masked = "".join(base if rng.random() < 0.5 else "N" for base in REF[:5000] + REF[5001:])
    assert fasta_alignment.cuts(REF, masked) == []


# B5: the alignment was uncapped: a record with too few anchors to cut its alignment
# filled a table of its length by the reference's, 1.5 GB for a genome masked base by
# base given twice. A piece over MAX_ALIGNED_CELLS is refused before it is aligned. The
# Ns at the ends of a record too long to align whole are not aligned: they show nothing.


def _half_masked(seed: int, sequence: str = REF) -> str:
    rng = random.Random(seed)
    return "".join(base if rng.random() < 0.5 else "N" for base in sequence)


def test_a_piece_too_large_to_align_is_refused_at_once() -> None:
    record = _half_masked(7, REF + REF)
    assert len(record) * len(REF) > MAX_ALIGNED_CELLS
    start = time.perf_counter()
    with pytest.raises(InputError, match=f"more than {MAX_ALIGNED_CELLS:,}"):
        FASTAAdapter(reference_path=REFERENCE)._profile("s", record)
    if fasta_placement.parasail_module() is not None:
        assert time.perf_counter() - start < REFUSING_SECONDS


@pytest.mark.parametrize("pad", [1_000, 10_000])
def test_a_masked_genome_padded_with_ns_is_read_without_its_end_ns(pad: int) -> None:
    """A genome masked base by base with 1 kb of N at each end (18,569 bp) was classified
    before the cap, then refused at 307,669,761 cells."""
    masked = _half_masked(7)
    record = "N" * pad + masked + "N" * pad
    assert len(record) * len(REF) > MAX_ALIGNED_CELLS
    assert _profile(record)["observations"] == _profile(masked.strip("N"))["observations"]


def test_the_largest_piece_a_genome_masked_base_by_base_needs_is_under_the_cap() -> None:
    """The longest human record that cannot be cut (TASKS.md B4's genome masked base by
    base, at the longest genome of both trees) fits."""
    longest = len(REF) + 18 + COMPLETE_GENOME_SLACK
    assert longest * len(REF) <= MAX_ALIGNED_CELLS


# Review of F1: a cut at an anchor off the optimal path changed calls. Near a tandem
# duplication the chain can take an anchor in the duplicated copy; the pieces then score
# lower than the whole and read the duplication elsewhere (6991:CTTTT, not the whole's
# 35 inserted bases). Genomes the reviewer found, as edits to rCRS (0-based).
DUPLICATIONS = [
    [(6990, 6990, "TGACTGGCATTGTATTAGCAAACTCATCACTCTTT")],
    [
        (11980, 11981, "A"),
        (11985, 11989, "G"),
        (11992, 11993, "T"),
        (11998, 11998, "ACACAATGGGGCTCACTCACC"),
    ],
    [(12000, 12000, "CCTCTACATATTTACCACA")],
    [(10003, 10003, "CTATTGATGAGGGTCTTACTCTTTTAGTAT"), (10017, 10047, "")],
    [(8999, 8999, "TCATTCAACCAATAGCCCTGGCCGT"), (9008, 9009, ""), (9010, 9012, "")],
    [(3985, 3985, "ACCTTCGCCCTATTCTTCATAGCCGA")],
    [(7004, 7004, "GAACTCAT"), (7007, 7007, "TAGACATCGTACTA")],
    [(2007, 2007, "ACCGAGCCT"), (2015, 2024, "")],
]


def _edited(edits: list[tuple[int, int, str]]) -> str:
    sequence = REF
    for start, end, bases in sorted(edits, reverse=True):
        sequence = sequence[:start] + bases + sequence[end:]
    return sequence


@pytest.mark.parametrize("edits", DUPLICATIONS, ids=[str(e[0][0]) for e in DUPLICATIONS])
def test_a_duplication_beside_a_cut_reads_as_the_whole_alignment(
    monkeypatch: pytest.MonkeyPatch, edits: list[tuple[int, int, str]]
) -> None:
    record = _edited(edits)
    pieces = _profile(record)
    _whole(monkeypatch)
    assert _profile(record) == pieces


def _event(rng: random.Random, window: str, at: int) -> str:
    """``window`` with a duplication, insertion or deletion (some with substitutions
    beside it) at ``at``."""
    kind = rng.choice(["del", "ins", "dup", "dup", "snps"])
    size = rng.choice([1, 2, 3, 5, 9, 15, 21, 30])
    if kind == "del":
        edited = window[:at] + window[at + size :]
    elif kind == "ins":
        edited = window[:at] + "".join(rng.choice("ACGT") for _ in range(size)) + window[at:]
    elif kind == "dup":
        edited = window[:at] + window[at - size : at] + window[at:]
    else:
        edited = window[:at] + window[at + rng.choice([1, 2]) :]
        for _ in range(2):
            j = at + rng.randint(-12, 12)
            edited = edited[:j] + rng.choice("ACGT") + edited[j + 1 :]
    return edited


def _equivalence_trials(seed: int, trials: int) -> list[tuple[int, str]]:
    """Windows of rCRS with two events within 25 bases of a cut whose pieces align
    otherwise than the whole: (window start, edited window)."""
    rng = random.Random(seed)
    aligner_for = FASTAAdapter(reference_path=REFERENCE)._get_aligner
    real = fasta_alignment.cuts
    failed = []
    for _ in range(trials):
        start = 1000 * rng.randrange(1, 14)
        window = REF[start : start + 3200]
        found = real(window, window[:1] + window[2:])
        if not found:
            continue
        edited = window
        for _ in range(2):
            edited = _event(rng, edited, found[0][0] + rng.randint(-25, 25))
        fragment = rng.random() < 0.25
        pieces = fasta_alignment.align(aligner_for, window, edited, fragment)
        whole_score = aligner_for(FREE_ENDS if fragment else NO_FREE_ENDS).score(window, edited)
        if _score(*pieces, fragment) != whole_score:
            failed.append((start, edited))
    return failed


def _trials_beside_any_cut(seed: int, trials: int) -> list[tuple[int, str]]:
    """As ``_equivalence_trials``, with the two events beside any of the window's cuts,
    half the time each beside its own: a window of 3,200 bases has five cuts 500 bases
    apart, where it had two at 1,000 (TASKS.md R18)."""
    rng = random.Random(seed)
    aligner_for = FASTAAdapter(reference_path=REFERENCE)._get_aligner
    failed = []
    for _ in range(trials):
        start = 1000 * rng.randrange(1, 14)
        window = REF[start : start + 3200]
        found = fasta_alignment.cuts(window, window[:1] + window[2:])
        if not found:
            continue
        edited = window
        cut = rng.choice(found)[0]
        for _ in range(2):
            if rng.random() < 0.5:
                cut = rng.choice(found)[0]
            edited = _event(rng, edited, cut + rng.randint(-25, 25))
        fragment = rng.random() < 0.25
        pieces = fasta_alignment.align(aligner_for, window, edited, fragment)
        whole_score = aligner_for(FREE_ENDS if fragment else NO_FREE_ENDS).score(window, edited)
        if _score(*pieces, fragment) != whole_score:
            failed.append((start, edited))
    return failed


def _score(aligned_ref: str, aligned_sample: str, fragment: bool) -> float:
    """The score of an alignment under the FASTA aligner's scoring."""
    columns = list(zip(aligned_ref.upper(), aligned_sample.upper(), strict=True))
    if fragment:  # reference bases beyond the sample's ends are free
        while columns and columns[0][1] == "-":
            columns.pop(0)
        while columns and columns[-1][1] == "-":
            columns.pop()
    total, gap = 0.0, ""
    for ref_base, sample_base in columns:
        if "-" in (ref_base, sample_base):
            kind = "insertion" if ref_base == "-" else "deletion"
            total += -0.5 if gap == kind else -10
            gap = kind
        else:
            total += 2 if ref_base == sample_base else -1
            gap = ""
    return total


def test_pieces_score_as_the_whole_beside_indels_and_duplications() -> None:
    """Seeded windows with two events within 25 bases of a cut: the pieces' alignment
    scores as the whole's (38 of 2,500 such windows changed a call before the fix)."""
    assert _equivalence_trials(20261209, 300) == []


@pytest.mark.slow
def test_pieces_score_as_the_whole_beside_indels_and_duplications_many() -> None:
    assert _equivalence_trials(99, 3000) == []


def test_pieces_score_as_the_whole_with_events_beside_any_cut() -> None:
    assert _trials_beside_any_cut(7, 300) == []


@pytest.mark.slow
def test_pieces_score_as_the_whole_with_events_beside_any_cut_many() -> None:
    assert _trials_beside_any_cut(7, 3000) == []


def _with_gaps(insertions: dict[int, str]) -> tuple[str, str]:
    """rCRS aligned to itself with ``insertions`` (bases after each 1-based position)."""
    aligned_ref, aligned_sample = [], []
    for position, base in enumerate(REF, start=1):
        aligned_ref.append(base)
        aligned_sample.append(base)
        bases = insertions.get(position, "")
        aligned_ref.append("-" * len(bases))
        aligned_sample.append(bases)
    return "".join(aligned_ref), "".join(aligned_sample)


def test_two_insertions_stored_at_one_anchor_are_both_kept() -> None:
    """Two single Cs inserted in the C tract 303-309 are 309.1CC, as one CC there is;
    the second replaced the first (309.1C), losing a base. Two pieces can each hold one."""
    adapter = FASTAAdapter(reference_path=REFERENCE)
    apart = adapter._extract_variants_from_alignment(*_with_gaps({304: "C", 307: "C"}), "s")
    together = adapter._extract_variants_from_alignment(*_with_gaps({305: "CC"}), "s")
    assert together.insertions == {309: "CC"}
    assert apart.insertions == together.insertions


def test_a_masked_record_with_an_indel_pair_of_the_references_length_is_aligned(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """16193.1C and a C deleted at 16260 keep rCRS's length; with 300 Ns the record had fewer than
    NAIVE_DIFF_THRESHOLD differences and was read position by position: 52 false
    substitutions between them. Read so only when every anchor lies on its own position."""
    record = REF[:16193] + "C" + REF[16193:16259] + REF[16260:]
    record = record[:2000] + "N" * 300 + record[2300:]
    assert len(record) == len(REF)
    aligned = _aligned(monkeypatch)
    profile = FASTAAdapter(reference_path=REFERENCE)._profile("s", record)
    assert len(aligned) == 1
    substitutions = [
        position
        for position, obs in profile.observations.items()
        if obs.alleles != {obs.ref_allele: 1.0} and "-" not in obs.alleles
    ]
    assert substitutions == []
    assert profile.observations[16262].alleles == {"-": 1.0}  # 16260d, 3'-most in CCC
    assert profile.insertions == {16193: "C"}


def test_without_parasail_biopython_gives_the_same_score(monkeypatch: pytest.MonkeyPatch) -> None:
    """Where parasail is not installed (no wheel, or its library fails to load) the
    strand is judged by Biopython's aligner, with the same score."""
    pytest.importorskip("parasail")
    rng = random.Random(11)
    records = [_mutated(rng, REF[start : start + 400], 0.05, 0.2) for start in (0, 8000, 16000)]
    with_parasail = [fasta_placement._local_score(record, REF) for record in records]
    monkeypatch.setattr(fasta_placement, "parasail", None)
    assert [fasta_placement._local_score(record, REF) for record in records] == with_parasail


@pytest.mark.parametrize("copies", [2, 3])
def test_a_genome_given_more_than_once_is_cut_and_read(copies: int) -> None:
    """An anchor's 20-mer must not recur in the record near it (a tandem duplication);
    a copy a genome away does not stop a cut. Counted over the whole record, every
    20-mer of a genome written twice recurred: it had no cut and was refused at the cap
    (1.1-work read it whole, 1.5 GB for two copies). Cut, the last copy is read against
    the reference and each copy before it lies beside the reference bases before the
    first cut (70 here), fewer than a cut spacing: 1.2 million cells for two copies and
    2.3 million for three, where the whole takes 16,569 squared for each copy."""
    record = H2A2A1[:300] + "T" + H2A2A1[301:]
    with pytest.MonkeyPatch.context() as monkeypatch:
        tables = _tables(monkeypatch)
        profile = _profile(record * copies)
    assert sum(tables) < SPLIT_SPACING * len(record) * (copies - 1)
    assert max(tables) < MAX_ALIGNED_CELLS // 10
    assert profile["observations"][301].alleles == {"T": 1.0}


def test_a_record_with_a_difference_every_50_bases_has_no_cut() -> None:
    """A cut needs CUT_RUN anchors in a row: 140 bases the same. B5's three copies of
    rCRS with a base changed every 50 have none, and are refused at the cap."""
    record = list(REF * 3)
    for i in range(0, len(record), 50):
        record[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}.get(record[i], "A")
    with pytest.raises(InputError, match="no run of exact 20-base matches"):
        _profile("".join(record))


def _large_duplications(seed: int, trials: int) -> dict[int, tuple[str, str, bool]]:
    """The reviewer's windows of rCRS (scratchpad cmp_bigdup2.py), by trial: 12 kb, a
    tandem duplication of 1.5-5 kb with substitutions in one copy (and, for
    ``dupends``, beside its junctions), or a block of dense variants; 20% fragments.
    Each is (window, sample, fragment)."""
    rng = random.Random(seed)
    made = {}
    for trial in range(trials):
        start = rng.randrange(0, len(REF) - 12000)
        window = REF[start : start + 12000]
        s = list(window)
        mode = rng.choice(["dup", "dense", "dup", "dupends"])
        if mode.startswith("dup"):
            k = rng.choice([1500, 2100, 2500, 3500, 5000])
            p = rng.randrange(k + 1200, 12000 - 1200)
            s[p:p] = s[p - k : p]
            low = p - k if rng.choice([0, 1]) == 0 else p
            for _ in range(rng.choice([1, 2, 3])):
                j = low + rng.randrange(k)
                s[j] = rng.choice("ACGT".replace(s[j], ""))
            if mode == "dupends":
                for j in (p + rng.randint(-5, 5), p - k + rng.randint(-5, 5)):
                    s[j] = rng.choice("ACGT".replace(s[j], ""))
        else:
            a = rng.randrange(1200, 2600)
            b = a + rng.randrange(60, 300)
            for j in range(a, b):
                if rng.random() < 0.08:
                    s[j] = rng.choice("ACGT".replace(s[j], ""))
            for _ in range(rng.choice([1, 2, 3])):
                j = rng.randrange(a, b)
                if rng.random() < 0.5:
                    del s[j : j + rng.choice([1, 2, 3])]
                else:
                    s[j:j] = rng.choice(["A", "C", "CC", "T", "AC"])
        sample = "".join(s)
        fragment = rng.random() < 0.2
        if fragment:
            sample = sample[rng.randrange(300) : len(sample) - rng.randrange(300)]
        made[trial] = (window, sample, fragment)
    return made


#: Trials of seed 1 whose pieces read otherwise than the whole when an anchor's 20-mer
#: could recur 2 kb away in the record (a 2.1-5 kb tandem duplication)
LARGE_DUPLICATIONS = (10, 52, 72, 165, 249, 274)


@pytest.mark.parametrize(
    "trial",
    [
        pytest.param(t, marks=pytest.mark.slow) if t not in (52, 165) else t
        for t in LARGE_DUPLICATIONS
    ],
)
def test_a_large_tandem_duplication_aligns_in_pieces_as_whole(trial: int) -> None:
    window, sample, fragment = _large_duplications(1, trial + 1)[trial]
    aligner_for = FASTAAdapter(reference_path=REFERENCE)._get_aligner
    pieces = fasta_alignment.align(aligner_for, window, sample, fragment)
    whole = fasta_alignment._align_piece(
        aligner_for(FREE_ENDS if fragment else NO_FREE_ENDS), window, sample
    )
    assert pieces == whole


def _large_duplications_differing(trials: int) -> list[int]:
    """The trials of ``_large_duplications`` (seed 1) whose pieces align otherwise than
    the whole."""
    aligner_for = FASTAAdapter(reference_path=REFERENCE)._get_aligner
    differing = []
    for trial, (window, sample, fragment) in _large_duplications(1, trials).items():
        pieces = fasta_alignment.align(aligner_for, window, sample, fragment)
        ends = FREE_ENDS if fragment else NO_FREE_ENDS
        if pieces != fasta_alignment._align_piece(aligner_for(ends), window, sample):
            differing.append(trial)
    return differing


@pytest.mark.slow
def test_the_first_sixty_large_duplications_align_in_pieces_as_whole() -> None:
    """Every trial, not only the six that once failed: with cuts 500 bases apart a 12 kb
    window has about 23 of them, not 11 (TASKS.md R18; all 300 were run for its proof)."""
    assert _large_duplications_differing(60) == []
