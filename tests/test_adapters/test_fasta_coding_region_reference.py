"""A FASTA record whose coding region is the rCRS's, base for base, says so (TASKS.md A41).

Of 74 public records eveHap 2.0.0rc1 placed on the reference's lineage where Haplogrep 3
placed them outside R0, 54 hold the rCRS coding region (577-16023) verbatim beside real
control-region variants: a control-region sequence padded with the reference, a consensus
filled in from it, or the reference itself. The call is not changed; the row gains
``CODING_REGION_IS_REFERENCE``.

The records are made by hand from the rCRS (NC_012920.1, the bundled reference): a base
is changed, cut out, put in or masked at a position named beside the record. They are
classified together, once by each FASTA reader on a tree, and each test reads its own
record's row: a record is judged alone, whatever else its file holds.
"""

from __future__ import annotations

import json
from collections.abc import Callable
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


TURNED = PADDED[::-1].translate(str.maketrans("ACGTN", "TGCAN"))

#: Each record by the name its test asks for it under
RECORDS = {
    "copy": RCRS,
    "padded": PADDED,
    # 750G, which nearly every genome off the reference's lineage carries
    "750G": _with(PADDED, ((750, "G"),)),
    **{f"changed-{position}": _changed(position) for position in (576, 577, 16023, 16024)},
    # no coding position at all: 16024-16569 then 1-576
    "control-only": PADDED[16023:] + PADDED[:576],
    # a fragment's ends are not read (40 bases), so it starts and ends outside the region
    "coding-alone": RCRS[576 - 60 : 16023 + 60],
    "coding-exact": RCRS[576:16023],
    "coding-fragment": RCRS[576:9000],
    "unread-5000": _with(PADDED, ((5000, "N"),)),
    "code-5000": _with(PADDED, ((5000, "R"),)),
    # 5899.1C: a C put in after the run of five C that ends at 5899
    "5899.1C": PADDED[:5899] + "C" + PADDED[5899:],
    # the 9-bp deletion 8281-8289, as haplogroup B carries
    "8281-8289d": PADDED[:8280] + PADDED[8289:],
    # 315.1C, as in the records found: 263G, the 303-315 insertion and 16519C
    "315.1C": PADDED[:315] + "C" + PADDED[315:],
    # without the rCRS's placeholder N at 3107, as a genome is sequenced
    "no-3107": PADDED[:3106] + PADDED[3107:],
    "3107C": _with(PADDED, ((3107, "C"),)),
    "turned": TURNED,
    "starts-at-8001": PADDED[8000:] + PADDED[:8000],
    "lower-case": PADDED.lower(),
    # written with a gap at 310: aligned by someone else
    "gapped": _with(PADDED, ((310, "-"),)),
}
#: The rows of ``RECORDS`` classified with a reader on a tree, by sample
Rows = Callable[[str], dict[str, dict]]


@pytest.fixture(scope="module")
def classified(tmp_path_factory: pytest.TempPathFactory) -> Callable[[str, str], dict]:
    """The rows of ``RECORDS`` for a reader and a tree, classified when first asked for."""
    path = write_fasta(tmp_path_factory.mktemp("a41") / "records.fasta", list(RECORDS.items()))
    done: dict[tuple[str, str], dict[str, dict]] = {}

    def rows(reader: str, tree: str) -> dict[str, dict]:
        if (reader, tree) not in done:
            args = ["classify", str(path), "--tree-type", tree, "-q", "--output-format", "json"]
            with pytest.MonkeyPatch.context() as patch:
                patch.setenv(ENGINE_ENV, reader)
                result = CliRunner().invoke(main, args)
            assert result.exit_code == 0, result.output
            done[reader, tree] = {row["sample_id"]: row for row in json.loads(result.stdout)}
        return done[reader, tree]

    return rows


@pytest.fixture(params=ENGINES)
def rows(request: pytest.FixtureRequest, classified: Callable[[str, str], dict]) -> Rows:
    """Each test that asks for it runs with each of the two FASTA readers."""
    return lambda tree: classified(request.param, tree)


def _warns(rows: Rows, name: str, tree: str = "rcrs") -> bool:
    return CODE in rows(tree)[name]["warnings"]


def test_a_copy_of_the_reference_warns(rows: Rows) -> None:
    assert _warns(rows, "copy")


def test_a_copy_of_the_reference_is_still_called_the_references_haplogroup(rows: Rows) -> None:
    assert rows("rcrs")["copy"]["haplogroup"] == "H2a2a1"


def test_control_region_variants_on_the_references_coding_region_warn(rows: Rows) -> None:
    assert _warns(rows, "padded")


def test_one_coding_variant_does_not_warn(rows: Rows) -> None:
    assert RCRS[749] == "A"
    assert not _warns(rows, "750G")


@pytest.mark.parametrize("position", [577, 16023])
def test_a_change_at_either_end_of_the_coding_region_does_not_warn(
    rows: Rows, position: int
) -> None:
    assert not _warns(rows, f"changed-{position}")


@pytest.mark.parametrize("position", [576, 16024])
def test_a_change_just_outside_the_coding_region_warns(rows: Rows, position: int) -> None:
    assert _warns(rows, f"changed-{position}")


def test_a_control_region_only_record_does_not_warn(rows: Rows) -> None:
    """The record shows no coding position, so nothing is known of its coding region."""
    assert not _warns(rows, "control-only")


def test_a_fragment_that_reads_the_whole_coding_region_warns(rows: Rows) -> None:
    """60 bases past each end: a fragment's own ends are not read."""
    assert _warns(rows, "coding-alone")


def test_a_fragment_of_exactly_the_coding_region_does_not_warn(rows: Rows) -> None:
    """Its ends are not read, so not every coding position was."""
    assert not _warns(rows, "coding-exact")


def test_a_fragment_of_the_coding_region_does_not_warn(rows: Rows) -> None:
    assert not _warns(rows, "coding-fragment")


def test_an_unread_coding_base_does_not_warn(rows: Rows) -> None:
    assert not _warns(rows, "unread-5000")


def test_an_ambiguity_code_in_the_coding_region_does_not_warn(rows: Rows) -> None:
    assert not _warns(rows, "code-5000")


def test_a_coding_insertion_does_not_warn(rows: Rows) -> None:
    assert RCRS[5894:5899] == "CCCCC"
    assert not _warns(rows, "5899.1C")


def test_a_coding_deletion_does_not_warn(rows: Rows) -> None:
    assert not _warns(rows, "8281-8289d")


def test_a_control_region_insertion_beside_it_warns(rows: Rows) -> None:
    assert _warns(rows, "315.1C")


def test_a_record_without_the_references_placeholder_warns(rows: Rows) -> None:
    """The rCRS holds an N at 3107, where no genome has a base: a genome as sequenced
    is one base shorter there and differs from the reference at no position."""
    assert RCRS[3106] == "N"
    assert _warns(rows, "no-3107")


def test_a_base_written_at_the_references_placeholder_does_not_warn(rows: Rows) -> None:
    assert not _warns(rows, "3107C")


def test_a_reverse_complemented_copy_warns(rows: Rows) -> None:
    assert _warns(rows, "turned")


def test_a_copy_that_starts_in_the_coding_region_warns(rows: Rows) -> None:
    assert _warns(rows, "starts-at-8001")


def test_a_lower_case_copy_warns(rows: Rows) -> None:
    assert _warns(rows, "lower-case")


def test_a_gapped_record_does_not_warn(rows: Rows) -> None:
    """A record written with gaps was aligned by someone else, who may have dropped its
    insertion columns: that it has no inserted coding base is not known."""
    assert not _warns(rows, "gapped")


def test_it_is_the_same_on_the_rsrs_tree(rows: Rows) -> None:
    """The record is compared with the rCRS, the sequence it is aligned to, on any tree."""
    assert _warns(rows, "padded", tree="rsrs")


def test_one_coding_variant_does_not_warn_on_the_rsrs_tree(rows: Rows) -> None:
    assert not _warns(rows, "750G", tree="rsrs")


def test_a_record_alone_in_its_file_warns_as_it_does_among_others(tmp_path: Path) -> None:
    path = write_fasta(tmp_path / "one.fasta", [("padded", PADDED)])
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    (row,) = json.loads(CliRunner().invoke(main, args).stdout)
    assert CODE in row["warnings"]


def test_the_meaning_names_the_region_and_what_such_a_record_often_is() -> None:
    text = QC_WARNINGS[CODE]
    assert "577-16023" in text
    assert "copy of the reference" in text


def test_the_meaning_does_not_vouch_for_the_call() -> None:
    assert "is right" not in QC_WARNINGS[CODE]


def test_the_meaning_does_not_say_the_coding_region_is_left_out_of_the_call() -> None:
    assert "control region alone" not in QC_WARNINGS[CODE]


def test_the_meaning_names_every_haplogroup_such_a_genome_may_be() -> None:
    assert "H2a2a, H2a2a1 or one of its branches" in QC_WARNINGS[CODE]


def test_the_meaning_says_what_to_do() -> None:
    assert "written as N" in QC_WARNINGS[CODE]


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
