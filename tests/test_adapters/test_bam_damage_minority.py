"""With ``--damage-filter``, minority bases that are a damage-type change from the site's
majority are left out of its counts, at any distance from the read end (TASKS.md I14).

Double-stranded: a C>T or G>A in the read's own orientation, which in stored orientation is
a T where the majority is C or an A where it is G, on either strand. Single-stranded: C>T
in the read's orientation only, a T where the majority is C on a forward read, an A where
it is G on a reverse one. Without the filter nothing changes: a 10-20% C/T minor allele can
be real heteroplasmy. The changed bases here are 24 bases from either read end, far past
the read-end window (DEFAULT_END_POSITIONS).
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter, _without_damaged_minority
from evehap.adapters.bam_indels import ReadFilters, count_indel_regions
from evehap.core.damage import DamageFilter
from evehap.core.library import DOUBLE_STRANDED, SINGLE_STRANDED
from evehap.core.profile import DAMAGE_MASKED_BASES, AlleleProfile
from tests.test_adapters.test_bam_indel_alleles import _columns, _hap, _window
from tests.test_adapters.test_bam_indel_alleles import _write as _write_region
from tests.truth.bam_writer import _header, _trim, _write_read
from tests.truth.haplotype import rcrs_sequence

#: rCRS 975-1024: the reads' span; rCRS 999 is C and 1004 is G
START, LENGTH = 974, 50
C_SITE, G_SITE = 999, 1004
#: Reads per test site: MAJOR agree with rCRS, MINOR carry the change
MAJOR, MINOR = 8, 2


def _write(path: Path, minority: Sequence[tuple[int, str, bool]], major: int = MAJOR) -> str:
    """``major`` rCRS reads on alternating strands, then one read per (position, base,
    reverse) in ``minority`` carrying that base."""
    reference = rcrs_sequence()[START : START + LENGTH]
    reads = [(reference, bool(k % 2)) for k in range(major)]
    for position, base, reverse in minority:
        offset = position - 1 - START
        reads.append((reference[:offset] + base + reference[offset + 1 :], reverse))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": 16569}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, (sequence, reverse) in enumerate(reads):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = sequence
            read.flag = 16 if reverse else 0
            read.reference_id = 0
            read.reference_start = START
            read.mapping_quality = 60
            read.cigartuples = [(0, LENGTH)]
            read.query_qualities = pysam.qualitystring_to_array("I" * LENGTH)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def _profile(path: str, library: str | None) -> AlleleProfile:
    damage = DamageFilter(library=library) if library else None
    return BAMAdapter().extract_profile(path, damage_filter=damage)


def _site(profile: AlleleProfile, position: int) -> tuple[str, float | None] | str:
    """(called base, depth), or ``mixed`` for a site left unobserved as heteroplasmic."""
    if position in profile.observations:
        observation = profile.observations[position]
        return observation.major_allele, observation.depth
    assert position in profile.unobserved_positions
    return "mixed"


@pytest.mark.parametrize(("position", "base"), [(C_SITE, "T"), (G_SITE, "A")], ids=["C>T", "G>A"])
def test_without_the_filter_a_damage_type_minority_stays_a_mixed_site(
    tmp_path: Path, position: int, base: str
) -> None:
    path = _write(tmp_path / "s.bam", [(position, base, False), (position, base, True)])
    assert _site(_profile(path, None), position) == "mixed"


@pytest.mark.parametrize(
    ("position", "base", "major"), [(C_SITE, "T", "C"), (G_SITE, "A", "G")], ids=["C>T", "G>A"]
)
def test_double_stranded_drops_a_damage_type_minority_on_either_strand(
    tmp_path: Path, position: int, base: str, major: str
) -> None:
    """The left-out bases are counted with those the read-end mask drops."""
    path = _write(tmp_path / "s.bam", [(position, base, False), (position, base, True)])
    profile = _profile(path, DOUBLE_STRANDED)
    assert _site(profile, position) == (major, MAJOR)
    unchanged = _profile(_write(tmp_path / "u.bam", [], major=MAJOR + MINOR), DOUBLE_STRANDED)
    masked = profile.metadata[DAMAGE_MASKED_BASES]
    assert masked == unchanged.metadata[DAMAGE_MASKED_BASES] + MINOR


@pytest.mark.parametrize(
    ("position", "base", "major", "dropped_on_reverse"),
    [(C_SITE, "T", "C", False), (G_SITE, "A", "G", True)],
    ids=["C>T", "G>A"],
)
def test_single_stranded_drops_only_c_to_t_in_the_reads_orientation(
    tmp_path: Path, position: int, base: str, major: str, dropped_on_reverse: bool
) -> None:
    """A T over a C is C>T on a forward read and G>A on a reverse one; an A over a G the
    other way round. Only C>T is single-stranded damage."""
    dropped = _write(tmp_path / "d.bam", [(position, base, dropped_on_reverse)] * MINOR)
    assert _site(_profile(dropped, SINGLE_STRANDED), position) == (major, MAJOR)
    kept = _write(tmp_path / "k.bam", [(position, base, not dropped_on_reverse)] * MINOR)
    assert _site(_profile(kept, SINGLE_STRANDED), position) == "mixed"


@pytest.mark.parametrize("library", [DOUBLE_STRANDED, SINGLE_STRANDED])
def test_a_minority_that_is_not_a_damage_change_is_kept(tmp_path: Path, library: str) -> None:
    """A transversion (C>A), and T>C (a C under a T majority) are not damage."""
    transversion = _write(tmp_path / "a.bam", [(C_SITE, "A", False), (C_SITE, "A", True)])
    assert _site(_profile(transversion, library), C_SITE) == "mixed"
    reference = rcrs_sequence()
    t_site = next(p for p in range(START + 10, START + 40) if reference[p - 1] == "T")
    reverse_change = _write(tmp_path / "t.bam", [(t_site, "C", False), (t_site, "C", True)])
    assert _site(_profile(reverse_change, library), t_site) == "mixed"


def test_the_majority_is_the_sites_not_rcrs(tmp_path: Path) -> None:
    """Where every read carries a T over rCRS's C (a true C>T variant), the T is the
    majority and kept."""
    assert rcrs_sequence()[C_SITE - 1] == "C"
    reads = [(C_SITE, "T", bool(k % 2)) for k in range(MINOR)]
    path = _write(tmp_path / "v.bam", reads, major=0)
    assert _site(_profile(path, DOUBLE_STRANDED), C_SITE) == ("T", MINOR)


def test_a_minority_just_short_of_a_tie_is_dropped_too(tmp_path: Path) -> None:
    """No cap on the share dropped (TASKS.md I14, owner decision 2026-12-09): 11 C and 9 T,
    which could be real heteroplasmy, call C on the 11 (DEVIATIONS.md D13)."""
    minority = [(C_SITE, "T", bool(k % 2)) for k in range(9)]
    path = _write(tmp_path / "h.bam", minority, major=11)
    assert _site(_profile(path, DOUBLE_STRANDED), C_SITE) == ("C", 11)


def test_a_tie_drops_nothing(tmp_path: Path) -> None:
    """With no majority there is no damage-type change to drop: 8 C and 8 T stay a mix."""
    path = _write(tmp_path / "e.bam", [(C_SITE, "T", bool(k % 2)) for k in range(MAJOR)])
    assert _site(_profile(path, DOUBLE_STRANDED), C_SITE) == "mixed"


def _region_reads(path: Path, minority_reverse: bool) -> str:
    """A sample with 248G and 249d (rCRS 247-250 GAAT, the sample GGT; the deletion is
    written at 248): MAJOR reads on alternating strands read 249 G, MINOR reads on
    ``minority_reverse``'s strand read A."""
    plain = _window(_columns(_hap([(248, "G")], deletions=[249]), False), 242, 100)
    changed = [(pos, "A" if pos == 248 else base) for pos, base in plain]
    reads = [(plain, bool(k % 2)) for k in range(MAJOR)]
    reads += [(changed, minority_reverse)] * MINOR
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, (window, reverse) in enumerate(reads):
            _write_read(out, k, _trim(window), reverse)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("minority_reverse", [False, True], ids=["forward", "reverse"])
def test_an_indel_regions_counts_drop_the_same_minority(
    tmp_path: Path, minority_reverse: bool
) -> None:
    """Counted for the indel's region, the A over a G majority is dropped as an aligned
    base's is: on either strand double-stranded, on reverse reads only single-stranded (a
    forward read's A over a G is G>A in its own orientation)."""
    path = _region_reads(tmp_path / "r.bam", minority_reverse)
    assert _site(_profile(path, None), 248) == ("-", MAJOR + MINOR)
    assert _site(_profile(path, None), 249) == "mixed"
    assert _site(_profile(path, DOUBLE_STRANDED), 249) == ("G", MAJOR)
    single = _site(_profile(path, SINGLE_STRANDED), 249)
    assert single == (("G", MAJOR) if minority_reverse else "mixed")


def test_the_masked_count_includes_a_regions_dropped_bases(tmp_path: Path) -> None:
    path = _region_reads(tmp_path / "r.bam", minority_reverse=True)
    plain = _window(_columns(_hap([(248, "G")], deletions=[249]), False), 242, 100)
    unchanged = _write_region(tmp_path / "u.bam", [plain] * (MAJOR + MINOR))
    masked = _profile(path, DOUBLE_STRANDED).metadata[DAMAGE_MASKED_BASES]
    assert masked == _profile(unchanged, DOUBLE_STRANDED).metadata[DAMAGE_MASKED_BASES] + MINOR


@pytest.mark.parametrize(
    ("site", "kept"),
    [
        ((0, 3, 0, 2, 8), (0, 3, 0, 2, 8)),  # a deletion ahead of C: the T under C stays
        ((0, 5, 0, 1, 5), (0, 5, 0, 1, 5)),  # a deletion tied with C
        ((0, 6, 0, 2, 5), (0, 6, 0, 0, 5)),  # C ahead of a deletion: the T is dropped
    ],
    ids=["deletion-leads", "deletion-ties", "base-leads"],
)
def test_a_deletion_in_the_lead_or_tied_drops_nothing(
    site: tuple[int, ...], kept: tuple[int, ...]
) -> None:
    """Counts per allele of ALLELES (A, C, G, T, deletion), all on forward reads."""
    result, dropped = _without_damaged_minority(site, (0,) * 5, DamageFilter())
    assert result == kept
    assert dropped == sum(site) - sum(kept)


def test_a_site_below_min_depth_after_the_drop_is_uncovered(tmp_path: Path) -> None:
    """Dropped bases do not count towards --min-depth: 8 C and 2 T at --min-depth 9 is a
    mixed site without the filter and no site with it."""
    path = _write(tmp_path / "s.bam", [(C_SITE, "T", False), (C_SITE, "T", True)])
    adapter = BAMAdapter(min_depth=MAJOR + 1)
    plain = adapter.extract_profile(path)
    assert _site(plain, C_SITE) == "mixed"
    filtered = adapter.extract_profile(path, damage_filter=DamageFilter())
    assert C_SITE not in filtered.observations
    assert C_SITE not in filtered.unobserved_positions


def test_a_regions_reverse_counts_never_exceed_its_counts(tmp_path: Path) -> None:
    """249d in 12 reads; one reverse read deletes 248-249. The deletion it alone shows (at
    248 as the region is written) is unsupported and taken out of the region's counts
    (``_drop_errors``), and out of its reverse-read counts too."""
    majority = _window(_columns(_hap(deletions=[249]), False), 242, 100)
    longer = _window(_columns(_hap(deletions=[248, 249]), False), 242, 100)
    reads = [(majority, bool(k % 2)) for k in range(12)] + [(longer, True)]
    path = tmp_path / "e.bam"
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, (window, reverse) in enumerate(reads):
            _write_read(out, k, _trim(window), reverse)
    pysam.index(str(path))
    filters = ReadFilters(
        is_vote=lambda read: True, min_base_quality=20, damage_filter=DamageFilter()
    )
    with pysam.AlignmentFile(str(path)) as bam:
        counts = count_indel_regions(bam, "chrM", 16569, filters)
    assert counts.regions == [(247, 250)]
    assert counts.counts[247] == [12, 0, 0, 0, 0]  # rCRS 248
    for position, site in counts.counts.items():
        reverse_site = counts.reverse_counts[position]
        assert all(r <= c for r, c in zip(reverse_site, site, strict=True)), (
            position,
            reverse_site,
        )
