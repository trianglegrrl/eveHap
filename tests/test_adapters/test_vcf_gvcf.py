"""A gVCF's reference blocks are the positions it observes (TASKS.md H1).

A plain VCF never says which positions were sequenced: unlisted positions are read as the
reference and coverage is not measured. A gVCF does say: its reference blocks (ALT
``<NON_REF>`` or ``<*>``, INFO ``END``, a reference genotype) and its records are the
positions observed, and a position in neither is unobserved, not the reference.
"""

from __future__ import annotations

import gzip
import os
import threading
from pathlib import Path

import pysam
import pytest

from evehap.adapters.vcf import VCFAdapter
from evehap.core.profile import MTDNA_LENGTH, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from tests.gvcf import Line, block, blocks_except, ref_span, write_gvcf
from tests.truth.writers import VcfRecord, left_aligned_deletion, write_vcf

REFERENCE = Path(__file__).resolve().parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta"
RCRS = rcrs_sequence()
#: 73A>G, a common variant, called 1/1
VARIANT = Line(73, "A", "G", ("1/1",))


def _profile(path: Path, sample: str | None = None, **kwargs) -> AlleleProfile:
    return VCFAdapter(str(REFERENCE), sample_id=sample, **kwargs).extract_profile(str(path))


def _gvcf(tmp_path: Path, lines, samples=("S1",)) -> Path:
    return write_gvcf(tmp_path / "s.g.vcf", samples, lines)


def _seen(profile: AlleleProfile, position: int) -> str | None:
    return profile.called_allele(position, RCRS)


# ---------------------------------------------------------------- blocks are observed


def test_a_position_in_a_reference_block_is_the_reference(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 8000)]))
    assert _seen(profile, 5000) == RCRS[4999]


def test_a_position_in_no_block_and_no_record_is_unobserved(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 8000)]))
    assert _seen(profile, 9000) is None


def test_a_gvcf_measures_its_coverage(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 8000)]))
    assert profile.coverage_is_measured


def test_a_gvcf_reports_the_share_of_positions_its_blocks_cover(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 8000)]))
    assert profile.reported_coverage() == pytest.approx(8000 / MTDNA_LENGTH)


def test_a_gvcf_covering_every_position_reports_full_coverage(tmp_path: Path) -> None:
    lines = [VARIANT, *blocks_except(ref_span(VARIANT))]
    profile = _profile(_gvcf(tmp_path, lines))
    assert profile.reported_coverage() == 1.0


def test_a_gvcf_variant_is_called(tmp_path: Path) -> None:
    lines = [VARIANT, *blocks_except(ref_span(VARIANT))]
    profile = _profile(_gvcf(tmp_path, lines))
    assert _seen(profile, 73) == "G"


def test_a_record_outside_every_block_observes_its_own_positions(tmp_path: Path) -> None:
    """The variant's REF span is observed by the record itself."""
    profile = _profile(_gvcf(tmp_path, [block(1000, 2000), VARIANT]))
    assert _seen(profile, 73) == "G"


def test_a_record_counts_towards_the_coverage(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1000, 2000), VARIANT]))
    assert profile.reported_coverage() == pytest.approx(1002 / MTDNA_LENGTH)


def test_deepvariant_star_blocks_are_reference_blocks(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 100, alt="<*>")]))
    assert profile.reported_coverage() == pytest.approx(100 / MTDNA_LENGTH)


def test_a_block_with_no_alt_and_an_end_is_a_reference_block(tmp_path: Path) -> None:
    """Strelka2 writes its blocks with ALT ``.``."""
    profile = _profile(_gvcf(tmp_path, [block(1, 100, alt=".")]))
    assert profile.reported_coverage() == pytest.approx(100 / MTDNA_LENGTH)


def test_a_block_of_one_position_observes_it(tmp_path: Path) -> None:
    """With END declared, htslib gives a one-position block the length of an ordinary
    record; it observes the same position either way."""
    profile = _profile(_gvcf(tmp_path, [block(1, 100), block(200, 200)]))
    assert profile.reported_coverage() == pytest.approx(101 / MTDNA_LENGTH)


# ---------------------------------------------------------------- blocks that observe nothing


@pytest.mark.parametrize(
    "values",
    ["./.:0:0:0", "0/0:0:0:0", "0/0:30:0:25", "0/0:30:60:0", "1/1:30:60:25"],
    ids=["no-call", "no-reads", "gq-0", "min-dp-0", "non-ref-called"],
)
def test_a_block_without_evidence_for_the_reference_observes_nothing(
    tmp_path: Path, values: str
) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 8000), block(8001, 9000, (values,))]))
    assert _seen(profile, 8500) is None


def test_a_block_with_dp_0_and_no_min_dp_observes_nothing(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 8000), block(8001, 9000, ("0/0:0",), "GT:DP")]))
    assert _seen(profile, 8500) is None


def test_a_block_with_a_low_gq_above_0_observes_the_reference(tmp_path: Path) -> None:
    """eveHap applies no GQ or depth threshold to any VCF record; only none at all fails."""
    profile = _profile(_gvcf(tmp_path, [block(1, 9000, ("0/0:3:1:2",))]))
    assert _seen(profile, 8500) == RCRS[8499]


def test_a_block_with_only_a_gt_observes_the_reference(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 9000, ("0/0",), "GT")]))
    assert _seen(profile, 8500) == RCRS[8499]


def test_a_filtered_block_observes_nothing(tmp_path: Path) -> None:
    lines = [block(1, 8000), block(8001, 9000, filter="LowQual")]
    profile = _profile(_gvcf(tmp_path, lines))
    assert _seen(profile, 8500) is None


def test_a_filtered_block_is_read_with_include_filtered(tmp_path: Path) -> None:
    lines = [block(1, 8000), block(8001, 9000, filter="LowQual")]
    profile = _profile(_gvcf(tmp_path, lines), include_filtered=True)
    assert _seen(profile, 8500) == RCRS[8499]


def test_a_gvcf_with_no_called_block_observes_nothing(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, MTDNA_LENGTH, ("./.:0:0:0",))]))
    assert not profile.has_data()


def test_a_gvcf_with_no_called_block_reports_coverage_0(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, MTDNA_LENGTH, ("./.:0:0:0",))]))
    assert profile.reported_coverage() == 0.0


# ---------------------------------------------------------------- one sample at a time


def test_a_multi_sample_gvcf_reads_each_samples_own_genotype(tmp_path: Path) -> None:
    lines = [block(1, MTDNA_LENGTH, ("0/0:30:60:25", "./.:0:0:0"))]
    path = _gvcf(tmp_path, lines, samples=("S1", "S2"))
    assert _seen(_profile(path, "S1"), 8500) == RCRS[8499]


def test_a_multi_sample_gvcf_leaves_a_no_call_sample_unobserved(tmp_path: Path) -> None:
    lines = [block(1, MTDNA_LENGTH, ("0/0:30:60:25", "./.:0:0:0"))]
    path = _gvcf(tmp_path, lines, samples=("S1", "S2"))
    assert _seen(_profile(path, "S2"), 8500) is None


# ---------------------------------------------------------------- mixed sites


def test_a_bare_0_1_in_a_gvcf_is_a_mixed_site(tmp_path: Path) -> None:
    mixed = Line(73, "A", "G,<NON_REF>", ("0/1",))
    profile = _profile(_gvcf(tmp_path, [mixed, *blocks_except({73})]))
    assert 73 in profile.heteroplasmic_sites


def test_a_bare_0_1_in_a_gvcf_is_not_covered(tmp_path: Path) -> None:
    mixed = Line(73, "A", "G,<NON_REF>", ("0/1",))
    profile = _profile(_gvcf(tmp_path, [mixed, *blocks_except({73})]))
    assert profile.reported_coverage() == pytest.approx((MTDNA_LENGTH - 1) / MTDNA_LENGTH)


# ---------------------------------------------------------------- deletions and the origin


def _deletion_lines(gap: set[int]) -> list[Line]:
    """PhyloTree's 8281-8289d written left-aligned (8272-8280, anchored at 8271), and
    blocks everywhere else but ``gap``."""
    record = left_aligned_deletion(8281, 8289)
    deletion = Line(record.pos, record.ref, record.alt, ("1/1",))
    return [deletion, *blocks_except(ref_span(deletion) | gap)]


def test_a_deletion_moves_3_prime_across_blocked_positions(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, _deletion_lines(set())))
    assert _seen(profile, 8289) == "-"


def test_a_deletion_stops_at_the_edge_of_what_the_blocks_observe(tmp_path: Path) -> None:
    """8281-8289 are in no block: the sample's sequence there is unknown, so the deletion
    is not moved into them."""
    profile = _profile(_gvcf(tmp_path, _deletion_lines(set(range(8281, 8290)))))
    assert _seen(profile, 8280) == "-"


def test_the_deleted_positions_are_observed_without_a_block(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, _deletion_lines(set(range(8281, 8290)))))
    assert _seen(profile, 8272) == "-"


ORIGIN_DELETION = Line(16565, RCRS[16564:16569], RCRS[16564], ("1/1",))  # 16566-16569 deleted


def test_a_deletion_at_the_end_moves_across_the_origin_into_blocks(tmp_path: Path) -> None:
    """16566-16569d is 16569d 1d 2d 3d at its 3'-most placement (as for HSD, TASKS.md H4)."""
    lines = [ORIGIN_DELETION, *blocks_except(ref_span(ORIGIN_DELETION))]
    profile = _profile(_gvcf(tmp_path, lines))
    assert _seen(profile, 3) == "-"


def test_a_deletion_at_the_end_does_not_cross_the_origin_into_no_block(tmp_path: Path) -> None:
    lines = [ORIGIN_DELETION, *blocks_except(ref_span(ORIGIN_DELETION) | {1, 2, 3})]
    profile = _profile(_gvcf(tmp_path, lines))
    assert _seen(profile, 16566) == "-"


def test_blocks_on_both_sides_of_the_origin_observe_both_ends(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [block(1, 10), block(16560, MTDNA_LENGTH)]))
    assert profile.reported_coverage() == pytest.approx(20 / MTDNA_LENGTH)


# ---------------------------------------------------------------- malformed blocks


def test_a_block_ending_past_16569_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="END"):
        _profile(_gvcf(tmp_path, [block(1, 100), block(16000, MTDNA_LENGTH + 2)]))


def test_a_block_ending_before_it_starts_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="END"):
        _profile(_gvcf(tmp_path, [block(1, 99), block(100, 50)]))


def _plain_with(tmp_path: Path, info: str, declared: bool) -> AlleleProfile:
    """A plain VCF (no block) with a record of no ALT whose INFO is ``info``."""
    header = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chrM,length={MTDNA_LENGTH}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    ]
    if declared:
        header.append('##INFO=<ID=END,Number=1,Type=Integer,Description="End">')
    header.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]))
    header[-1] += "\tFORMAT\tS1"
    body = [
        "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1",
        f"chrM\t100\t.\t{RCRS[99]}\t.\t.\tPASS\t{info}\tGT\t0",
    ]
    path = tmp_path / "p.vcf"
    path.write_text("\n".join(header + body) + "\n")
    return _profile(path)


@pytest.mark.parametrize(
    ("info", "declared"),
    [("END=abc", False), ("END=50", False), ("END=20000", False), ("END=20000", True)],
    ids=["not-a-number", "before-pos", "past-16569", "past-16569-declared"],
)
def test_a_malformed_end_in_a_plain_vcf_is_not_a_block(
    tmp_path: Path, info: str, declared: bool
) -> None:
    """No block seen yet: the record is read as before, not refused (TASKS.md H1 review)."""
    assert _plain_with(tmp_path, info, declared).reported_coverage() is None


# ---------------------------------------------------------------- a plain VCF is unchanged


def _plain(tmp_path: Path) -> AlleleProfile:
    return _profile(write_vcf(tmp_path / "p.vcf", ["S1"], [VcfRecord(73, "A", "G", ("1",))]))


def test_a_plain_vcf_still_reads_an_unlisted_position_as_the_reference(tmp_path: Path) -> None:
    assert _seen(_plain(tmp_path), 9000) == RCRS[8999]


def test_a_plain_vcf_still_does_not_measure_its_coverage(tmp_path: Path) -> None:
    assert _plain(tmp_path).reported_coverage() is None


def test_a_non_ref_alt_without_end_does_not_make_a_gvcf(tmp_path: Path) -> None:
    """A called record with ``<NON_REF>`` among its ALTs is not a block."""
    path = _gvcf(tmp_path, [Line(73, "A", "G,<NON_REF>", ("1/1",))])
    assert _profile(path).reported_coverage() is None


# ---------------------------------------------------------------- reference calls on records


def _merged_gvcf(tmp_path: Path) -> Path:
    """Two samples merged as CombineGVCFs or ``bcftools merge --gvcf`` writes them: A calls
    16519T>C, so B's zero-depth block is split there and B gets a 0/0 with no reads on the
    variant record."""
    variant = Line(16519, "T", "C,<NON_REF>", ("1/1:30:60", "0/0:0:0"), format="GT:DP:GQ")
    lines = [
        block(1, 16518, ("0/0:30:60:25", "0/0:30:60:25")),
        variant,
        block(16520, MTDNA_LENGTH, ("0/0:30:60:25", "0/0:0:0:0")),
    ]
    return _gvcf(tmp_path, lines, samples=("A", "B"))


def test_a_reference_call_with_no_reads_on_a_gvcf_record_is_unobserved(tmp_path: Path) -> None:
    assert _seen(_profile(_merged_gvcf(tmp_path), "B"), 16519) is None


def test_a_reference_call_with_reads_on_a_gvcf_record_is_the_reference(tmp_path: Path) -> None:
    variant = Line(16519, "T", "C,<NON_REF>", ("0/0:30:60",), format="GT:DP:GQ")
    profile = _profile(_gvcf(tmp_path, [block(1, 16518), variant]))
    assert _seen(profile, 16519) == "T"


def test_the_other_sample_still_calls_the_variant(tmp_path: Path) -> None:
    assert _seen(_profile(_merged_gvcf(tmp_path), "A"), 16519) == "C"


# ---------------------------------------------------------------- bcftools: MIN_DP in INFO


def _info_block(min_dp: int, samples: tuple[str, ...] = ("0",)) -> Line:
    """A block as ``bcftools call --gvcf`` writes it: ALT ``.``, MIN_DP in INFO, FORMAT GT."""
    return Line(1, "G", ".", samples, f"END=9000;MIN_DP={min_dp}")


def test_an_info_min_dp_of_0_observes_nothing(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [_info_block(0)]))
    assert _seen(profile, 8500) is None


def test_an_info_min_dp_above_0_observes_the_reference(tmp_path: Path) -> None:
    profile = _profile(_gvcf(tmp_path, [_info_block(5)]))
    assert _seen(profile, 8500) == RCRS[8499]


def test_an_info_min_dp_is_not_read_for_one_of_several_samples(tmp_path: Path) -> None:
    """INFO is the site's, not a sample's: in a multi-sample file it is not read."""
    path = _gvcf(tmp_path, [_info_block(0, ("0", "0"))], samples=("S1", "S2"))
    assert _seen(_profile(path, "S1"), 8500) == RCRS[8499]


# ---------------------------------------------------------------- records before the first block


def test_a_record_before_the_first_block_observes_its_positions(tmp_path: Path) -> None:
    """Records read before the file is known to be a gVCF are noted once it is."""
    profile = _profile(_gvcf(tmp_path, [VARIANT, block(100, 8000)]))
    assert profile.reported_coverage() == pytest.approx(7902 / MTDNA_LENGTH)


def test_a_reference_call_with_no_reads_before_the_first_block_is_unobserved(
    tmp_path: Path,
) -> None:
    record = Line(73, "A", "G,<NON_REF>", ("0/0:0:0",), format="GT:DP:GQ")
    profile = _profile(_gvcf(tmp_path, [record, block(100, 8000)]))
    assert _seen(profile, 73) is None


def test_a_record_before_the_first_block_of_a_second_sample_is_noted(tmp_path: Path) -> None:
    lines = [Line(73, "A", "G", ("1/1", "./.")), block(100, 8000, ("0/0:30:60:25",) * 2)]
    profile = _profile(_gvcf(tmp_path, lines, samples=("S1", "S2")), "S1")
    assert _seen(profile, 73) == "G"


# ---------------------------------------------------------------- one-position blocks


def _one_position_blocks(tmp_path: Path) -> AlleleProfile:
    """A gVCF of one-position blocks only (END=POS, declared), 100-300, the last with no
    reads."""
    lines = [block(p, p) for p in range(100, 300)] + [block(300, 300, ("0/0:0:0:0",))]
    return _profile(_gvcf(tmp_path, lines))


def test_a_gvcf_of_one_position_blocks_is_a_gvcf(tmp_path: Path) -> None:
    assert _one_position_blocks(tmp_path).reported_coverage() == pytest.approx(200 / MTDNA_LENGTH)


def test_a_one_position_block_with_no_reads_is_unobserved(tmp_path: Path) -> None:
    assert _seen(_one_position_blocks(tmp_path), 300) is None


def _mixed_block_reported(tmp_path: Path, first: bool) -> bool:
    """Whether a one-position heteroplasmic block at 50 is reported, read before or after
    a longer block."""
    mixed = block(50, 50, ("0/1:20,10",), "GT:AD")
    longer = block(51, 8000) if first else block(1, 49)
    directory = tmp_path / str(first)
    directory.mkdir()
    return 50 in _profile(_gvcf(directory, [mixed, longer])).heteroplasmic_sites


def test_a_one_position_block_reads_the_same_before_or_after_a_longer_one(
    tmp_path: Path,
) -> None:
    assert _mixed_block_reported(tmp_path, True) == _mixed_block_reported(tmp_path, False)


@pytest.mark.parametrize("indexed", [False, True], ids=["bgzipped", "indexed"])
def test_a_record_before_the_first_block_of_a_bgzipped_gvcf_is_noted(
    tmp_path: Path, indexed: bool
) -> None:
    """The records read before the first block are read again from the file."""
    plain = _gvcf(tmp_path, [VARIANT, block(100, 8000)])
    path = tmp_path / "s.g.vcf.gz"
    pysam.tabix_compress(str(plain), str(path))
    if indexed:
        pysam.tabix_index(str(path), preset="vcf", keep_original=True)
    assert _profile(path).reported_coverage() == pytest.approx(7902 / MTDNA_LENGTH)


def test_a_record_before_the_first_block_of_a_gzipped_gvcf_is_noted(tmp_path: Path) -> None:
    """Plain gzip is read through a pipe, which cannot be read twice: the records are
    read again from the file, opened anew (TASKS.md B26)."""
    plain = _gvcf(tmp_path, [VARIANT, block(100, 8000)])
    path = tmp_path / "s.g.vcf.gz"
    path.write_bytes(gzip.compress(plain.read_bytes()))
    assert _profile(path).reported_coverage() == pytest.approx(7902 / MTDNA_LENGTH)


def _number_dot(tmp_path: Path, info: str, fmt: str, value: str) -> AlleleProfile:
    """A one-block gVCF whose MIN_DP (INFO) and DP (FORMAT) are declared Number=., which
    pysam reads as a tuple of one."""
    header = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chrM,length={MTDNA_LENGTH}>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=MIN_DP,Number=.,Type=Integer,Description="Least depth">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=.,Type=Integer,Description="Depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    lines = [
        "chrM\t1\t.\tG\t.\t.\tPASS\tEND=8000;MIN_DP=30\tGT:DP\t0:30",
        f"chrM\t8001\t.\t{RCRS[8000]}\t.\t.\tPASS\tEND=9000;{info}\t{fmt}\t{value}",
    ]
    path = tmp_path / "s.g.vcf"
    path.write_text("\n".join(header + lines) + "\n")
    return _profile(path)


@pytest.mark.parametrize(
    ("info", "fmt", "value"),
    [("MIN_DP=0", "GT", "0"), ("MIN_DP=30", "GT:DP", "0:0")],
    ids=["info-min-dp", "format-dp"],
)
def test_a_depth_of_0_declared_number_dot_observes_nothing(
    tmp_path: Path, info: str, fmt: str, value: str
) -> None:
    assert _seen(_number_dot(tmp_path, info, fmt, value), 8500) is None


# ---------------------------------------------------------------- pipes


@pytest.mark.parametrize("method", ["extract_profile", "extract_profiles"])
def test_a_pipe_is_refused_not_waited_on(tmp_path: Path, method: str) -> None:
    """A gVCF is read again from its file when a block follows a record, which a pipe
    cannot do: a pipe is refused at once (the read would wait for a writer forever)."""
    fifo = tmp_path / "s.g.vcf"
    os.mkfifo(fifo)
    outcome: list = []

    def read() -> None:
        adapter = VCFAdapter(str(REFERENCE))
        try:
            result = getattr(adapter, method)(str(fifo))
            outcome.append(list(result) if method == "extract_profiles" else result)
        except InputError as e:
            outcome.append(e)

    reader = threading.Thread(target=read, daemon=True)
    reader.start()
    reader.join(timeout=10)
    assert any(isinstance(o, InputError) and "not a regular file" in str(o) for o in outcome)


@pytest.mark.parametrize("change", ["ends-early", "other-record"])
def test_a_file_that_changes_before_it_is_read_again_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change: str
) -> None:
    """The records before the first block are read again; if they are not the same
    (the file was rewritten meanwhile), the read is refused, not noted wrongly."""
    original = VCFAdapter._mtdna_records
    calls: list = []

    def records(self, vcf, contig):
        calls.append(1)
        found = original(self, vcf, contig)
        if len(calls) == 1:
            return found
        return iter(()) if change == "ends-early" else (r for i, r in enumerate(found) if i)

    monkeypatch.setattr(VCFAdapter, "_mtdna_records", records)
    path = _gvcf(tmp_path, [VARIANT, Line(80, RCRS[79], "A", ("1/1",)), block(100, 8000)])
    with pytest.raises(InputError, match="changed while it was read"):
        _profile(path)
