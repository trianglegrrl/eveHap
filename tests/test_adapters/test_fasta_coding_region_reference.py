"""A FASTA record whose coding region is the rCRS's, base for base, says so (TASKS.md A41).

Of 74 public records eveHap 2.0.0rc1 placed on the reference's lineage where Haplogrep 3
placed them outside R0, 54 hold the rCRS coding region (577-16023) verbatim beside real
control-region variants: a control-region sequence padded with the reference, a consensus
filled in from it, or the reference itself. The call (H2a2a1) is right for the sequence as
written and nothing about it moves; the row gains ``CODING_REGION_IS_REFERENCE``.

The records are made by hand from the rCRS (NC_012920.1, the bundled reference): a base
is changed, cut out, put in or masked at a position named in the test.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta_switch import ENGINE_ENV, ENGINES
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from evehap.output.result import QC_WARNINGS
from tests.truth.writers import write_fasta

CODE = "CODING_REGION_IS_REFERENCE"
RCRS = rcrs_sequence()
#: Control-region variants of a sample that is not on the reference's lineage: 73G, 263G
#: and 16519C, which the rCRS lacks and most genomes carry
CONTROL_VARIANTS = ((73, "G"), (263, "G"), (16519, "C"))
OTHER_BASE = {"A": "G", "G": "A", "C": "T", "T": "C"}


def _with(sequence: str, changes: tuple[tuple[int, str], ...]) -> str:
    """``sequence`` with the base at each 1-based position replaced."""
    bases = list(sequence)
    for position, base in changes:
        bases[position - 1] = base
    return "".join(bases)


def _changed(position: int) -> str:
    """The rCRS with another base at ``position`` and the control-region variants."""
    return _with(RCRS, (*CONTROL_VARIANTS, (position, OTHER_BASE[RCRS[position - 1]])))


PADDED = _with(RCRS, CONTROL_VARIANTS)


def _rows(tmp_path: Path, records: list[tuple[str, str]], tree: str = "rcrs") -> dict:
    path = write_fasta(tmp_path / "records.fasta", records)
    args = ["classify", str(path), "--tree-type", tree, "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    return {row["sample_id"]: row for row in json.loads(result.stdout)}


def _warns(tmp_path: Path, sequence: str, tree: str = "rcrs") -> bool:
    return CODE in _rows(tmp_path, [("s", sequence)], tree)["s"]["warnings"]


@pytest.fixture(params=ENGINES, autouse=True)
def reader(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    """Each test runs with each of the two FASTA readers."""
    monkeypatch.setenv(ENGINE_ENV, request.param)


def test_a_copy_of_the_reference_warns(tmp_path: Path) -> None:
    assert _warns(tmp_path, RCRS)


def test_a_copy_of_the_reference_is_still_called_the_references_haplogroup(
    tmp_path: Path,
) -> None:
    assert _rows(tmp_path, [("s", RCRS)])["s"]["haplogroup"] == "H2a2a1"


def test_control_region_variants_on_the_references_coding_region_warn(tmp_path: Path) -> None:
    assert _warns(tmp_path, PADDED)


def test_one_coding_variant_does_not_warn(tmp_path: Path) -> None:
    """750G, which nearly every genome off the reference's lineage carries."""
    assert RCRS[749] == "A"
    assert not _warns(tmp_path, _with(PADDED, ((750, "G"),)))


@pytest.mark.parametrize("position", [577, 16023])
def test_a_change_at_either_end_of_the_coding_region_does_not_warn(
    tmp_path: Path, position: int
) -> None:
    assert not _warns(tmp_path, _changed(position))


@pytest.mark.parametrize("position", [576, 16024])
def test_a_change_just_outside_the_coding_region_warns(tmp_path: Path, position: int) -> None:
    assert _warns(tmp_path, _changed(position))


def test_a_control_region_only_record_does_not_warn(tmp_path: Path) -> None:
    """The record shows no coding position, so nothing is known of its coding region."""
    control = PADDED[16023:] + PADDED[:576]
    assert not _warns(tmp_path, control)


def test_a_record_of_the_coding_region_alone_warns(tmp_path: Path) -> None:
    """The fragment's ends are not read (40 bases), so it starts and ends outside."""
    assert _warns(tmp_path, RCRS[576 - 60 : 16023 + 60])


def test_a_fragment_of_the_coding_region_does_not_warn(tmp_path: Path) -> None:
    assert not _warns(tmp_path, RCRS[576:9000])


def test_an_unread_coding_base_does_not_warn(tmp_path: Path) -> None:
    assert not _warns(tmp_path, _with(PADDED, ((5000, "N"),)))


def test_an_ambiguity_code_in_the_coding_region_does_not_warn(tmp_path: Path) -> None:
    assert not _warns(tmp_path, _with(PADDED, ((5000, "R"),)))


def test_a_coding_insertion_does_not_warn(tmp_path: Path) -> None:
    """5899.1C: a C put in after the run of five C that ends at 5899."""
    assert RCRS[5894:5899] == "CCCCC"
    assert not _warns(tmp_path, PADDED[:5899] + "C" + PADDED[5899:])


def test_a_coding_deletion_does_not_warn(tmp_path: Path) -> None:
    """The 9-bp deletion 8281-8289, as haplogroup B carries."""
    assert not _warns(tmp_path, PADDED[:8280] + PADDED[8289:])


def test_a_control_region_insertion_beside_it_warns(tmp_path: Path) -> None:
    """315.1C, as in the records found: 263G, the 303-315 insertion and 16519C."""
    assert _warns(tmp_path, PADDED[:315] + "C" + PADDED[315:])


def test_a_record_without_the_references_placeholder_warns(tmp_path: Path) -> None:
    """The rCRS holds an N at 3107, where no genome has a base: a genome as sequenced
    is one base shorter there and differs from the reference at no position."""
    assert RCRS[3106] == "N"
    assert _warns(tmp_path, PADDED[:3106] + PADDED[3107:])


def test_a_base_written_at_the_references_placeholder_does_not_warn(tmp_path: Path) -> None:
    assert not _warns(tmp_path, _with(PADDED, ((3107, "C"),)))


def test_a_reverse_complemented_copy_warns(tmp_path: Path) -> None:
    turned = PADDED[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
    assert _warns(tmp_path, turned)


def test_a_copy_that_starts_in_the_coding_region_warns(tmp_path: Path) -> None:
    assert _warns(tmp_path, PADDED[8000:] + PADDED[:8000])


def test_a_lower_case_copy_warns(tmp_path: Path) -> None:
    assert _warns(tmp_path, PADDED.lower())


def test_it_is_the_same_on_the_rsrs_tree(tmp_path: Path) -> None:
    """The record is compared with the rCRS, the sequence it is aligned to, on any tree."""
    assert _warns(tmp_path, PADDED, tree="rsrs")


def test_one_coding_variant_does_not_warn_on_the_rsrs_tree(tmp_path: Path) -> None:
    assert not _warns(tmp_path, _changed(750), tree="rsrs")


def test_each_record_of_a_file_is_judged_alone(tmp_path: Path) -> None:
    rows = _rows(tmp_path, [("padded", PADDED), ("real", _changed(750)), ("copy", RCRS)])
    assert [name for name, row in rows.items() if CODE in row["warnings"]] == ["padded", "copy"]


def test_the_meaning_names_the_region_and_what_such_a_record_often_is() -> None:
    text = QC_WARNINGS[CODE]
    assert "577-16023" in text
    assert "copy of the reference" in text


def test_an_hsd_line_with_no_coding_variant_does_not_warn(tmp_path: Path) -> None:
    """A line's list says what differs, not that each coding base was read and written
    down: FASTA only (TASKS.md A41)."""
    path = tmp_path / "s.hsd"
    path.write_text(
        "SampleId\tRange\tHaplogroup\tPolymorphisms\ns\t1-16569\t?\t73G\t263G\t16519C\n"
    )
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    rows = json.loads(CliRunner().invoke(main, args).stdout)
    assert CODE not in rows[0]["warnings"]


def test_a_gapped_record_does_not_warn(tmp_path: Path) -> None:
    """A record written with gaps was aligned by someone else, who may have dropped its
    insertion columns: that it has no inserted coding base is not known."""
    assert not _warns(tmp_path, _with(PADDED, ((310, "-"),)))
