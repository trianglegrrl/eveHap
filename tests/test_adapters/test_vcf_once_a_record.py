"""What a VCF record says is worked out once a record, not once a sample (TASKS.md R8).

Two things depend on the record alone: what calling one of its ALTs means (``_alt_key``),
and how a genotype with no allele depths reads (``_call_from_genotype``). The 1000 Genomes
chrMT VCF has 2,534 samples a record.
"""

from pathlib import Path

import pytest

from evehap.adapters import vcf_calls, vcf_records
from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_switch import FAST
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA

SAMPLES = ("s1", "s2", "s3", "s4", "s5")
RCRS = rcrs_sequence()


def _other(base: str, skip: int = 1) -> str:
    return "ACGT"[("ACGT".index(base) + skip) % 4]


def _records() -> list[tuple[int, str, str, tuple[str, ...]]]:
    """(POS, REF, ALT, each sample's GT): a substitution, a site with two ALTs, an
    insertion, a 9-base deletion, and a substitution only one sample has a call for."""
    return [
        (73, RCRS[72], _other(RCRS[72]), ("0", "1", "0", "1", "0")),
        (
            152,
            RCRS[151],
            f"{_other(RCRS[151])},{_other(RCRS[151], 2)}",
            ("0", "1", "2", "0", "0"),
        ),
        (315, RCRS[314], RCRS[314] + "C", ("1", "1", "1", "0", "0")),
        (8280, RCRS[8279:8289], RCRS[8279], ("0", "0", "0", "0", "1")),
        (16189, RCRS[16188], _other(RCRS[16188]), (".", ".", "0/1", ".", "1")),
    ]


#: The ALTs of ``_records``
DISTINCT_ALTS = 6
#: The distinct (GT, alleles) pairs of ``_records`` with a genotype: 0 and 1 at 73; 0, 1
#: and 2 at 152; 0 and 1 at 315; 0 and 1 at 8280; 0/1 and 1 at 16189
DISTINCT_GENOTYPES = 11
#: Those the fast reader reads (TASKS.md R17): it does not visit a cell that is ``0`` under
#: a FORMAT of ``GT`` alone, so the 0 of the first four records is not read at all
DISTINCT_GENOTYPES_VISITED = 7


@pytest.fixture
def vcf(tmp_path: Path) -> str:
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=MT,length={len(RCRS)}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"])
        + "\t"
        + "\t".join(SAMPLES),
    ]
    for pos, ref, alt, genotypes in _records():
        lines.append("\t".join(["MT", str(pos), ".", ref, alt, ".", "PASS", ".", "GT", *genotypes]))
    path = tmp_path / "five.vcf"
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def _read(path: str) -> list:
    vcf_records._alt_note.cache_clear()
    vcf_calls._genotype_call.cache_clear()
    return list(VCFAdapter(str(RCRS_FASTA)).extract_profiles(path))


def test_every_sample_is_read(vcf: str) -> None:
    assert [read.sample_id for read in _read(vcf)] == list(SAMPLES)


def test_an_alt_is_keyed_once_a_record(vcf: str, monkeypatch: pytest.MonkeyPatch) -> None:
    keyed: list[tuple[int, str, str]] = []
    alt_key = vcf_records._alt_key

    def counted(pos: int, ref: str, alt: str) -> vcf_records.AltKey:
        keyed.append((pos, ref, alt))
        return alt_key(pos, ref, alt)

    monkeypatch.setattr(vcf_records, "_alt_key", counted)
    _read(vcf)
    assert len(keyed) == DISTINCT_ALTS


def test_a_genotype_is_read_once_a_record(vcf: str, monkeypatch: pytest.MonkeyPatch) -> None:
    read: list[tuple] = []
    from_genotype = vcf_calls._call_from_genotype

    def counted(gt: tuple, n_alleles: int) -> vcf_calls.SiteCall:
        read.append((gt, n_alleles))
        return from_genotype(gt, n_alleles)

    monkeypatch.setattr(vcf_calls, "_call_from_genotype", counted)
    _read(vcf)
    fast = VCFAdapter(str(RCRS_FASTA)).engine == FAST
    assert len(read) == (DISTINCT_GENOTYPES_VISITED if fast else DISTINCT_GENOTYPES)


def test_a_called_alt_is_in_the_profile_of_the_sample_called(vcf: str) -> None:
    profiles = {read.sample_id: read.profile for read in _read(vcf)}
    assert profiles["s2"].observations[73].major_allele == _other(RCRS[72])


def test_a_refused_alt_is_not_in_the_profile_of_the_sample_refusing(vcf: str) -> None:
    profiles = {read.sample_id: read.profile for read in _read(vcf)}
    assert 73 not in profiles["s1"].observations


def test_the_second_alt_goes_to_the_sample_called_with_it(vcf: str) -> None:
    profiles = {read.sample_id: read.profile for read in _read(vcf)}
    assert profiles["s3"].observations[152].major_allele == _other(RCRS[151], 2)


def test_a_missing_genotype_leaves_the_position_unobserved(vcf: str) -> None:
    profiles = {read.sample_id: read.profile for read in _read(vcf)}
    assert 16189 in profiles["s1"].unobserved_positions


def test_two_samples_with_one_genotype_have_their_own_observations(vcf: str) -> None:
    profiles = {read.sample_id: read.profile for read in _read(vcf)}
    assert profiles["s2"].observations[73] is not profiles["s4"].observations[73]
