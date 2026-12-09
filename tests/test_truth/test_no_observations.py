"""An input with no observation gives one NA row, in every format, with a reason."""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.output.result import QC_WARNINGS
from tests.truth.cli import classify
from tests.truth.writers import RCRS_LENGTH, VcfRecord, write_fasta, write_vcf

# 5 is rCRS C; no PhyloTree mutation sits there
UNINFORMATIVE_POSITION = 5

#: Columns of a TSV row, pinned here so a dropped or added column is noticed
TSV_COLUMN_COUNT = 33


def _all_n_fasta(tmp_path: Path) -> Path:
    return write_fasta(tmp_path / "s.fasta", [("s", "N" * RCRS_LENGTH)])


def _hsd_without_polymorphisms(tmp_path: Path) -> Path:
    # No range and no polymorphism: nothing observed, whatever A6 makes of the range
    path = tmp_path / "s.hsd"
    path.write_text("s\t\t?\n")
    return path


def _microarray_without_mt_calls(tmp_path: Path) -> Path:
    # mtDNA rows, every one a no-call (a file with no mtDNA row at all is an error, A12)
    path = tmp_path / "s.txt"
    path.write_text("# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAA\ni2\tMT\t73\t--\n")
    return path


def _header_only_vcf(tmp_path: Path) -> Path:
    return write_vcf(tmp_path / "s.vcf", ("s",), [])


def _all_missing_vcf(tmp_path: Path) -> Path:
    records = [VcfRecord(73, "A", "G", ("./.",)), VcfRecord(263, "A", "G", ("./.",))]
    return write_vcf(tmp_path / "s.vcf", ("s",), records)


@pytest.mark.parametrize(
    ("write", "warning"),
    [
        (_all_n_fasta, "NO_DATA"),
        # The HSD line also has no range, which it says (TASKS.md A6)
        (_hsd_without_polymorphisms, "NO_DATA;HSD_NO_RANGE"),
        (_microarray_without_mt_calls, "NO_DATA"),
        (_header_only_vcf, "NO_CALLED_RECORDS"),
        (_all_missing_vcf, "NO_CALLED_RECORDS"),
    ],
)
def test_input_with_no_observation_gives_the_na_row(tmp_path, write, warning):
    run = classify([write(tmp_path)], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert len(run.rows) == 1
    assert len(run.stdout.splitlines()[1].split("\t")) == TSV_COLUMN_COUNT
    row = run.rows[0]
    assert row.haplogroup == "NA"
    assert row.quality == "low"
    assert row.method == "none"
    assert float(row.score) == 0.0
    assert row.warnings == warning


def test_no_called_records_message_says_what_to_supply():
    message = QC_WARNINGS["NO_CALLED_RECORDS"]
    assert "no called mtDNA record" in message
    assert "rCRS" in message
    assert "gVCF" in message
    assert "all-sites VCF" in message


@pytest.mark.parametrize("method", ["kulczynski", "auto"])
def test_nothing_scored_is_the_na_row_not_unknown(method):
    profile = AlleleProfile("s", "FASTA")
    profile.add_observation(AlleleObservation(UNINFORMATIVE_POSITION, "C", {"C": 1.0}))
    result = Classifier(Phylotree(), method=method).classify(profile)
    assert result.haplogroup == "NA"
    assert result.method == "none"
    assert result.confidence == 0.0
    assert result.warnings == ["NO_MATCH"]
    assert "NO_MATCH" in QC_WARNINGS
