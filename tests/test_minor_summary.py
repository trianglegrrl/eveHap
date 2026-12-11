"""The heteroplasmy and contamination summary from the command line (TASKS.md H3).

BAMs are written from the tree's own haplotypes (``tests/truth``): a U5a1 sample with 15%
of its reads from L2a1, a mixture whose minor haplogroup is known (L2a1), and the same
sample unmixed.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.output.result import MINOR_FIELDS, TSV_COLUMNS
from tests.truth.bam_writer import write_mixed_bam
from tests.truth.haplotype import all_haplotypes, rcrs_sequence
from tests.truth.simulation.samples import with_base

#: Each test writes or classifies a 20-30x BAM: a second or more
pytestmark = pytest.mark.slow

MAJOR, MINOR = "U5a1", "L2a1"
#: Where the damage test looks for a C that U5a1 keeps: any would do, away from the
#: control region's hotspots
C_SEARCH_FROM = 1000


def _c_site() -> int:
    """The first rCRS C from C_SEARCH_FROM that U5a1 does not change."""
    changed = dict(all_haplotypes("rcrs")[MAJOR].substitutions)
    rcrs = rcrs_sequence()
    return next(
        p for p in range(C_SEARCH_FROM, len(rcrs)) if rcrs[p - 1] == "C" and p not in changed
    )


def _classify(path: Path, *extra: str) -> dict:
    args = ["classify", str(path), "-q", "--output-format", "json", *extra]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    row: dict = json.loads(result.stdout)[0]
    return row


@pytest.fixture(scope="module")
def mixed_bam(tmp_path_factory: pytest.TempPathFactory) -> Path:
    haps = all_haplotypes("rcrs")
    path = tmp_path_factory.mktemp("mixed") / "mixed.bam"
    write_mixed_bam(path, haps[MAJOR], haps[MINOR], 0.15, depth=20, read_length=50, seed=1)
    return path


@pytest.fixture(scope="module")
def mixed_row(mixed_bam: Path) -> dict:
    return _classify(mixed_bam)


def test_a_contaminated_sample_keeps_its_own_call(mixed_row: dict) -> None:
    assert mixed_row["haplogroup"] == MAJOR


def test_the_minor_alleles_are_called_as_the_contaminant(mixed_row: dict) -> None:
    assert mixed_row["minor_haplogroup"] == MINOR


def test_the_contamination_is_called_a_second_haplotype(mixed_row: dict) -> None:
    assert mixed_row["minor_verdict"] == "second_haplotype"


def test_every_mixed_site_is_listed(mixed_row: dict) -> None:
    assert len(mixed_row["mixed_site_list"]) == mixed_row["mixed_sites"]


def test_the_minor_counts_cover_the_listed_minor_bases(mixed_row: dict) -> None:
    counted = mixed_row["minor_support"] + mixed_row["minor_conflict"]
    assert counted == len(mixed_row["mixed_site_list"])


def test_an_unmixed_sample_has_too_few_sites(tmp_path: Path) -> None:
    path = tmp_path / "clean.bam"
    write_mixed_bam(path, all_haplotypes("rcrs")[MAJOR], all_haplotypes("rcrs")[MAJOR], 0.0)
    assert _classify(path)["minor_verdict"] == "too_few_sites"


def test_a_fasta_is_not_measured(tmp_path: Path) -> None:
    path = tmp_path / "s.fa"
    path.write_text(">s\n" + all_haplotypes("rcrs")[MAJOR].sequence() + "\n")
    assert _classify(path)["minor_verdict"] == "not_measured"


def test_the_damage_filter_says_it_removed_a_mixed_site(tmp_path: Path) -> None:
    """A 30% T minority over a C, at 30x: a mixed site without the filter, dropped as
    damage with it."""
    major = all_haplotypes("rcrs")[MAJOR]
    minor = with_base(major, _c_site(), "T")
    path = tmp_path / "ct.bam"
    write_mixed_bam(path, major, minor, 0.3, depth=30, read_length=50, seed=2)
    assert _classify(path, "--damage-filter")["damage_removed_mixed_sites"] == 1


def test_without_the_filter_nothing_is_said_of_removed_sites(mixed_row: dict) -> None:
    assert mixed_row["damage_removed_mixed_sites"] is None


def test_the_summary_columns_come_after_every_earlier_column() -> None:
    assert TSV_COLUMNS[-len(MINOR_FIELDS) :] == MINOR_FIELDS


def test_the_tsv_row_gives_the_minor_haplogroup(mixed_bam: Path) -> None:
    args = ["classify", str(mixed_bam), "-q"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    header, row = result.stdout.splitlines()
    fields = dict(zip(header.split("\t"), row.split("\t"), strict=True))
    assert fields["minor_haplogroup"] == MINOR


def test_the_text_output_names_the_second_haplotype(mixed_bam: Path) -> None:
    args = ["classify", str(mixed_bam), "-q", "--output-format", "text"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    assert f"  Second haplotype: {MINOR} (" in result.stdout
