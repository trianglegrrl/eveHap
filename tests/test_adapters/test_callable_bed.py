"""A callable-regions BED states which positions a plain VCF's calls cover (TASKS.md H1):
only they are observed, and the coverage is measured."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_coverage import read_callable_bed
from evehap.core.profile import MTDNA_LENGTH, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from tests.gvcf import block, write_bed, write_gvcf
from tests.truth.writers import VcfRecord, write_vcf

REFERENCE = Path(__file__).resolve().parents[2] / "evehap" / "data" / "reference" / "rCRS.fasta"
RCRS = rcrs_sequence()
#: 73A>G and 16519T>C, called
RECORDS = [VcfRecord(73, "A", "G", ("1",)), VcfRecord(16519, "T", "C", ("1",))]


def _profile(
    tmp_path: Path, bed: Path, records=RECORDS, samples=("S1",), sample=None
) -> AlleleProfile:
    vcf = write_vcf(tmp_path / "s.vcf", samples, records)
    adapter = VCFAdapter(str(REFERENCE), sample_id=sample, callable_bed=str(bed))
    return adapter.extract_profile(str(vcf))


def _bed(tmp_path: Path, *intervals: tuple[int, int], contig: str = "chrM") -> Path:
    return write_bed(tmp_path / "callable.bed", [(contig, s, e) for s, e in intervals])


def _seen(profile: AlleleProfile, position: int) -> str | None:
    return profile.called_allele(position, RCRS)


# ---------------------------------------------------------------- reading the BED


def test_a_bed_interval_is_0_based_and_end_exclusive(tmp_path: Path) -> None:
    assert read_callable_bed(str(_bed(tmp_path, (0, 3)))) == frozenset({1, 2, 3})


def test_intervals_on_other_contigs_are_skipped(tmp_path: Path) -> None:
    path = write_bed(tmp_path / "b.bed", [("chr1", 0, 100), ("MT", 9, 10)])
    assert read_callable_bed(str(path)) == frozenset({10})


def test_comment_track_and_browser_lines_are_skipped(tmp_path: Path) -> None:
    head = "# callable\ntrack name=callable\nbrowser position chrM:1-100\n\n"
    path = write_bed(tmp_path / "b.bed", [("chrM", 0, 1)], head=head)
    assert read_callable_bed(str(path)) == frozenset({1})


def test_extra_columns_are_ignored(tmp_path: Path) -> None:
    path = tmp_path / "b.bed"
    path.write_text("chrM\t4\t6\tCALLABLE\t0\t+\n")
    assert read_callable_bed(str(path)) == frozenset({5, 6})


def test_a_gzipped_bed_is_read(tmp_path: Path) -> None:
    path = tmp_path / "b.bed.gz"
    path.write_bytes(gzip.compress(b"chrM\t0\t2\n"))
    assert read_callable_bed(str(path)) == frozenset({1, 2})


def test_a_bed_with_no_mtdna_interval_is_refused(tmp_path: Path) -> None:
    path = write_bed(tmp_path / "b.bed", [("chr1", 0, 100)])
    with pytest.raises(InputError, match="no interval on the mtDNA"):
        read_callable_bed(str(path))


def test_an_interval_past_16569_is_refused(tmp_path: Path) -> None:
    """hg19's chrM is 16,571 bases: its BED is not in rCRS coordinates."""
    with pytest.raises(InputError, match="past rCRS"):
        read_callable_bed(str(_bed(tmp_path, (0, MTDNA_LENGTH + 2))))


def test_an_empty_interval_is_skipped(tmp_path: Path) -> None:
    path = write_bed(tmp_path / "b.bed", [("chrM", 10, 10), ("chrM", 0, 1)])
    assert read_callable_bed(str(path)) == frozenset({1})


def test_a_negative_start_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="negative"):
        read_callable_bed(str(_bed(tmp_path, (-1, 10))))


def test_an_interval_wrapping_the_origin_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="split it at the origin"):
        read_callable_bed(str(_bed(tmp_path, (16500, 100))))


def test_a_line_on_another_contig_is_not_checked(tmp_path: Path) -> None:
    path = tmp_path / "b.bed"
    path.write_text("chr1\tnot\ta number\nchrM\t0\t1\n")
    assert read_callable_bed(str(path)) == frozenset({1})


def test_a_header_line_is_skipped(tmp_path: Path) -> None:
    path = tmp_path / "b.bed"
    path.write_text("chrom\tstart\tend\nchrM\t0\t1\n")
    assert read_callable_bed(str(path)) == frozenset({1})


def test_fields_may_be_separated_by_spaces(tmp_path: Path) -> None:
    path = tmp_path / "b.bed"
    path.write_text("chrM  0 2\n")
    assert read_callable_bed(str(path)) == frozenset({1, 2})


def test_a_line_that_is_not_an_interval_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "b.bed"
    path.write_text("chrM\tone\ttwo\n")  # an mtDNA line
    with pytest.raises(InputError, match="line 1 is not a BED interval"):
        read_callable_bed(str(path))


# ---------------------------------------------------------------- a plain VCF with a BED


def test_a_position_in_the_bed_without_a_record_is_the_reference(tmp_path: Path) -> None:
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)))
    assert _seen(profile, 5000) == RCRS[4999]


def test_a_position_outside_the_bed_is_unobserved(tmp_path: Path) -> None:
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)))
    assert _seen(profile, 9000) is None


def test_a_call_inside_the_bed_is_kept(tmp_path: Path) -> None:
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)))
    assert _seen(profile, 73) == "G"


def test_a_call_outside_the_bed_is_not_scored(tmp_path: Path) -> None:
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)))
    assert _seen(profile, 16519) is None


def test_a_bed_measures_the_coverage(tmp_path: Path) -> None:
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)))
    assert profile.reported_coverage() == pytest.approx(8000 / MTDNA_LENGTH)


def test_a_no_call_inside_the_bed_is_not_covered(tmp_path: Path) -> None:
    records = [*RECORDS, VcfRecord(100, RCRS[99], "A", (".",))]
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)), records)
    assert profile.reported_coverage() == pytest.approx(7999 / MTDNA_LENGTH)


def test_a_mixed_site_outside_the_bed_is_not_reported(tmp_path: Path) -> None:
    records = [*RECORDS, VcfRecord(9000, RCRS[8999], "A", ("0/1",))]
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)), records)
    assert 9000 not in profile.heteroplasmic_sites


def test_a_mixed_site_inside_the_bed_is_reported(tmp_path: Path) -> None:
    records = [*RECORDS, VcfRecord(100, RCRS[99], "A", ("0/1",))]
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)), records)
    assert 100 in profile.heteroplasmic_sites


def test_an_insertion_outside_the_bed_is_unknown(tmp_path: Path) -> None:
    records = [*RECORDS, VcfRecord(9000, RCRS[8999], RCRS[8999] + "A", ("1",))]
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)), records)
    profile.observes_insertions = True
    assert profile.inserted_bases(9000) is None


def test_a_sample_with_no_called_record_is_still_no_called_records(tmp_path: Path) -> None:
    """A BED says where calls can be trusted, not that this sample was sequenced."""
    records = [VcfRecord(73, "A", "G", ("1", "."))]
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)), records, ("S1", "S2"), "S2")
    assert not profile.has_data()


def test_a_sample_with_no_called_record_keeps_coverage_unmeasured(tmp_path: Path) -> None:
    records = [VcfRecord(73, "A", "G", ("1", "."))]
    profile = _profile(tmp_path, _bed(tmp_path, (0, 8000)), records, ("S1", "S2"), "S2")
    assert not profile.coverage_is_measured


def test_a_gvcf_with_a_bed_observes_the_positions_in_both(tmp_path: Path) -> None:
    gvcf = write_gvcf(tmp_path / "s.g.vcf", ("S1",), [block(1, 8000)])
    adapter = VCFAdapter(str(REFERENCE), callable_bed=str(_bed(tmp_path, (4000, 9000))))
    profile = adapter.extract_profile(str(gvcf))
    assert profile.reported_coverage() == pytest.approx(4000 / MTDNA_LENGTH)


def _outside_only(tmp_path: Path) -> AlleleProfile:
    """The sample's only called record, 16519T>C, lies outside the BED."""
    return _profile(tmp_path, _bed(tmp_path, (0, 8000)), [VcfRecord(16519, "T", "C", ("1",))])


def test_a_sample_whose_called_records_all_lie_outside_the_bed_has_no_data(
    tmp_path: Path,
) -> None:
    """As a sample with no called record at all: the BED is no evidence it was sequenced."""
    assert not _outside_only(tmp_path).has_data()


def test_a_sample_whose_called_records_all_lie_outside_the_bed_is_unmeasured(
    tmp_path: Path,
) -> None:
    assert not _outside_only(tmp_path).coverage_is_measured


def test_a_deletion_reaching_into_the_bed_meets_it(tmp_path: Path) -> None:
    """A record meets the BED when any position of its REF is in it."""
    record = VcfRecord(7999, RCRS[7998:8003], RCRS[7998], ("1",))  # 8000-8003 deleted
    profile = _profile(tmp_path, _bed(tmp_path, (7999, 8000)), [record])
    assert profile.has_data()


def test_a_bed_whose_mtdna_intervals_are_all_empty_is_refused(tmp_path: Path) -> None:
    path = write_bed(tmp_path / "b.bed", [("chrM", 10, 10), ("chr1", 0, 100)])
    with pytest.raises(InputError, match="no interval on the mtDNA"):
        read_callable_bed(str(path))


def test_an_adapter_given_a_bed_and_positions_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="not both"):
        VCFAdapter(
            str(REFERENCE),
            callable_bed=str(_bed(tmp_path, (0, 10))),
            callable_positions=frozenset({1}),
        )


def test_an_adapter_given_no_positions_is_refused() -> None:
    with pytest.raises(InputError, match="no position"):
        VCFAdapter(str(REFERENCE), callable_positions=frozenset())


@pytest.mark.parametrize("position", [0, MTDNA_LENGTH + 1])
def test_an_adapter_given_a_position_outside_rcrs_is_refused(position: int) -> None:
    with pytest.raises(InputError, match="1-16569"):
        VCFAdapter(str(REFERENCE), callable_positions=frozenset({1, position}))


@pytest.mark.parametrize(
    ("fmt", "value"), [("GT", "./1"), ("GT:DP", "0:0")], ids=["half-call", "no-reads-reference"]
)
def test_a_call_in_the_bed_that_observes_nothing_does_not_open_it(
    tmp_path: Path, fmt: str, value: str
) -> None:
    """Only a call that observes its position (an ALT, or the reference with evidence) shows
    the sample was sequenced in the BED."""
    records = [
        VcfRecord(16519, "T", "C", ("1",)),
        VcfRecord(100, RCRS[99], "A", (value,), format=fmt),
    ]
    assert not _profile(tmp_path, _bed(tmp_path, (0, 8000)), records).has_data()


def test_a_reference_call_with_reads_in_the_bed_opens_it(tmp_path: Path) -> None:
    records = [VcfRecord(100, RCRS[99], "A", ("0:30",), format="GT:DP")]
    assert _profile(tmp_path, _bed(tmp_path, (0, 8000)), records).has_data()


@pytest.mark.parametrize("position", [True, 1.0, "1"], ids=["bool", "float", "text"])
def test_an_adapter_given_a_position_that_is_not_an_integer_is_refused(position) -> None:
    with pytest.raises(InputError, match="integers"):
        VCFAdapter(str(REFERENCE), callable_positions=frozenset({2, position}))
