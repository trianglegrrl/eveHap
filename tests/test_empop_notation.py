"""EMPOP and ISFG notation through the CLI (TASKS.md B23; evehap/skill/empop-notation.md).

Each form of the notation is written on an HSD line, or built into a FASTA record, and run
through ``evehap classify`` on the bundled rCRS tree. The sample of every test is a node of
that tree, chosen so that the competing readings of the form come out differently: where the
form is the one variant of the node's branch, reading it right gives the node and reading it
as the reference gives the parent (``test_a_node_without_its_variant_is_its_parent`` shows
that for each such node). The discrimination table in TASKS.md B23 gives the readings and
the fault that was planted to see each test fail.

No expected value is eveHap's own output:

- The haplogroup is the tree's: the sample is the node's motif, replayed by ``tests/truth``
  from the tree file, so the call is that node, nothing of its motif is missing and nothing
  is left over.
- What a form means is the published rule: ISFG (Parson et al. 2014, Forensic Sci Int Genet
  13:134-142, doi:10.1016/j.fsigen.2014.07.010, section 3.2 and recommendation 8); EMPOP's
  manual (https://empop-use.readthedocs.io/en/latest/using_empop/, "Mitotype"); SWGDAM 2024
  (section 4 and the numbered examples of its supplement); SAM (Röck et al. 2011,
  doi:10.1016/j.fsigen.2010.10.006); SAM 2 (Huber, Parson and Dür 2018, Forensic Sci Int
  Genet 37:204-214, doi:10.1016/j.fsigen.2018.09.001, sections 2.1 and 3.1); Bandelt and
  Parson 2008 (Int J Legal Med 122:11-21, doi:10.1007/s00414-006-0151-5, p. 18 and Tables 1
  and 3); Haplogrep 3's own run for the HSD spellings ``d`` and ``309.1CC``.
- That two spellings are one sequence is checked by ``spelled``, which builds the sequence
  by hand, with no eveHap code.
- Positions covered are counted by hand: 16,569, less 3107 (the rCRS placeholder, SWGDAM
  4.2 "3107"), less each position a token leaves unknown.
- A variant PhyloTree does not use (van Oven and Kayser 2009: 309.1C(C), 315.1C, the AC
  indels at 515-522, 16182C, 16183C, 16193.1C(C), 16519) carries ``HOTSPOT_VARIANT``.

eveHap's score and quality are not asserted: no independent source gives them.

A form eveHap does not read as the rules mean is a strict ``xfail`` carrying the gap's number
in TASKS.md B23, on the expectations that fail today (``today``) and no others.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.empop_notation_forms import (
    CAPITAL_D,
    COVERED,
    FORMS,
    GENOME,
    HOTSPOT,
    LAYOUTS,
    LOWER_CASE,
    RANGES,
    RECORDS,
    REFUSED,
    SEPARATED,
    SKIPPED,
    TODAY,
    TWO_BASES,
    UNCLEAR,
    WHOLE,
    Form,
    Record,
    Refused,
    Unclear,
    is_plain,
    is_whole_branch,
    motif,
    record_at_stake,
    record_calls_apart,
    record_is_whole_branch,
    spelled,
)
from tests.truth.haplotype import all_haplotypes
from tests.truth.tree import load_tree
from tests.truth.writers import write_fasta


def _xfail(row: Any, expectation: str) -> tuple[pytest.MarkDecorator, ...]:
    if expectation not in TODAY.get(row.id, "").split():
        return ()
    return (pytest.mark.xfail(strict=True, reason=f"TASKS.md B23 {row.gap}"),)


def _cases(table: list[Any], expectation: str) -> list[Any]:
    return [pytest.param(row, id=row.id, marks=_xfail(row, expectation)) for row in table]


def _missing_tells(row: Any, whole_branch: bool) -> bool:
    """True if the list of missing variants, and not the call, tells readings apart on this
    row. The call does where the row is the node's whole branch (without it the sample is
    the parent's motif, of which nothing is missing) and where the call is wrong today."""
    return not whole_branch and "call" not in TODAY.get(row.id, "").split()


def _classify(path: Path, out: Path, every_row_read: bool = True) -> dict[str, dict[str, Any]]:
    result = CliRunner().invoke(main, ["classify", str(path), "--json-output", str(out), "-q"])
    assert result.exit_code == 0 or not every_row_read, result.output
    return {row["sample_id"]: row for row in json.loads(out.read_text(encoding="utf-8"))}


def _run_lines(directory: Path, lines: dict[str, str]) -> dict[str, dict[str, Any]]:
    """The CLI's row for each HSD polymorphism column of ``lines``, by the line's key."""
    keys = list(lines)
    text = "".join(f"s{i}\t{WHOLE}\t?\t{lines[key]}\n" for i, key in enumerate(keys))
    hsd = directory / "forms.hsd"
    hsd.write_text(text, encoding="utf-8")
    by_sample = _classify(hsd, directory / "forms.json")
    return {key: by_sample[f"s{i}"] for i, key in enumerate(keys)}


@pytest.fixture(scope="module")
def rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for every line the tables name, from one HSD file."""
    lines = {form.id: form.line for form in FORMS}
    lines |= {f"parent of {f.node}": motif(f.node, f.stands_for) for f in SEPARATED}
    lines |= {row.id: f"{motif(row.node)} {row.written}".strip() for row in UNCLEAR + REFUSED}
    lines |= {f"child of {u.id}": f"{motif(u.node)} {u.firm}".strip() for u in UNCLEAR}
    lines |= {f"two bases: {written}": f"{motif('H')} {written}" for written in TWO_AT_152}
    lines["D"] = f"{motif('H2a5b')} 249D"
    lines["transversion"] = f"{motif('H1')} 4763a"
    return _run_lines(tmp_path_factory.mktemp("empop"), lines)


# --- the sample is the node: the call, and the tree's motif all found and nothing over


@pytest.mark.parametrize(
    "form",
    _cases(
        [f for f in FORMS if f.stands_for and not _missing_tells(f, is_whole_branch(f))], "call"
    ),
)
def test_a_form_of_a_node_is_called_that_node(form: Form, rows: dict[str, Any]) -> None:
    assert rows[form.id]["haplogroup"] == form.node, form.source


@pytest.mark.parametrize(
    "form",
    _cases([f for f in FORMS if f.stands_for and _missing_tells(f, is_whole_branch(f))], "missing"),
)
def test_a_form_of_a_node_leaves_none_of_its_motif_missing(
    form: Form, rows: dict[str, Any]
) -> None:
    assert rows[form.id]["missing_mutations"] == [], form.source


def _says_what_is_left_over(form: Form) -> bool:
    """True if a competing reading leaves over another list: the row names what is left
    over, or the form is one of the length variants PhyloTree leaves out of every list."""
    if form.extra is None:
        return False
    return bool(form.extra) or (HOTSPOT in (form.warnings or ()) and not form.gap)


@pytest.mark.parametrize("form", _cases([f for f in FORMS if _says_what_is_left_over(f)], "extra"))
def test_a_form_of_a_node_leaves_over_what_the_source_says(
    form: Form, rows: dict[str, Any]
) -> None:
    assert rows[form.id]["extra_mutations"] == list(form.extra or ()), form.source


@pytest.mark.parametrize("form", _cases([f for f in FORMS if f.warnings is not None], "warnings"))
def test_a_form_of_a_node_warns_as_the_source_says(form: Form, rows: dict[str, Any]) -> None:
    assert rows[form.id]["warnings"] == list(form.warnings or ()), form.source


@pytest.mark.parametrize(
    "form", SEPARATED, ids=[f"{f.node} less {f.stands_for}" for f in SEPARATED]
)
def test_a_node_without_its_variant_is_its_parent(form: Form, rows: dict[str, Any]) -> None:
    """Why the node separates the readings: its branch is the form's tokens alone, so a
    reader that takes the form for the reference base calls the parent."""
    parent = load_tree("rcrs").nodes[form.node].parent
    assert rows[f"parent of {form.node}"]["haplogroup"] == parent


def _is_another_spelling(form: Form) -> bool:
    """True if the row claims that other tokens than the tree's spell the same bases."""
    claimed = set(form.stands_for.split()) | set(form.plus.split())
    return bool(claimed) and is_plain(form.written) and set(form.written.split()) != claimed


@pytest.mark.parametrize(
    "form", [pytest.param(f, id=f.id) for f in FORMS if _is_another_spelling(f)]
)
def test_a_form_spells_the_sequence_of_its_node(form: Form) -> None:
    """The check on this file's table, by hand-built sequences: the line as written is the
    bases of the node's motif with ``plus``."""
    assert spelled(form.line) == spelled(form.sequence_tokens), form.source


@pytest.mark.parametrize("node", sorted({f.node for f in FORMS} | {r.node for r in RECORDS}))
def test_the_hand_built_sequence_of_a_motif_is_the_tree_replay(node: str) -> None:
    assert spelled(motif(node)) == all_haplotypes("rcrs")[node].sequence()


# --- a position that is not one known base


# `249a` is left out: the base it names is the rCRS base, so no reading moves the call
@pytest.mark.parametrize(
    "unclear", _cases([u for u in UNCLEAR if not u.firm.endswith("d")], "call")
)
def test_an_unclear_base_leaves_the_sample_its_node(unclear: Unclear, rows: dict[str, Any]) -> None:
    assert rows[unclear.id]["haplogroup"] == unclear.node, unclear.source


# `249a` is left out: the base it names is the rCRS base, so no firm variant can show
@pytest.mark.parametrize(
    "unclear", _cases([u for u in UNCLEAR if not u.firm.endswith("d")], "firm")
)
def test_an_unclear_base_is_not_a_firm_variant(unclear: Unclear, rows: dict[str, Any]) -> None:
    row = rows[unclear.id]
    assert unclear.firm not in row["found_mutations"] + row["extra_mutations"], unclear.source


# A lower-case base is left out: the decision (R-284) does not say it is a mixed site
@pytest.mark.parametrize("unclear", _cases([u for u in UNCLEAR if u.alleles is not None], "sites"))
def test_an_unclear_base_reports_the_bases_of_its_code(
    unclear: Unclear, rows: dict[str, Any]
) -> None:
    sites = rows[unclear.id]["mixed_site_list"]
    reported = [(site["position"], "".join(site["alleles"])) for site in sites]
    expected = [(unclear.position, unclear.alleles)] if unclear.alleles else []
    assert reported == expected, unclear.source


@pytest.mark.parametrize("unclear", _cases(UNCLEAR, "covered"))
def test_an_unclear_base_is_not_a_covered_position(unclear: Unclear, rows: dict[str, Any]) -> None:
    covered = round((COVERED - 1) / GENOME, 5)
    assert rows[unclear.id]["coverage_fraction"] == covered, unclear.source


@pytest.mark.parametrize("unclear", _cases(UNCLEAR, "warnings"))
def test_an_unclear_base_warns_as_the_source_says(unclear: Unclear, rows: dict[str, Any]) -> None:
    assert rows[unclear.id]["warnings"] == list(unclear.warnings), unclear.source


@pytest.mark.parametrize("unclear", UNCLEAR, ids=[u.id for u in UNCLEAR])
def test_the_firm_variant_of_an_unclear_base_is_the_child(
    unclear: Unclear, rows: dict[str, Any]
) -> None:
    """Why the node separates the readings: with the firm variant the sample is the child."""
    assert rows[f"child of {unclear.id}"]["haplogroup"] == unclear.child


# --- a token that cannot be read


@pytest.mark.parametrize("refused", _cases(REFUSED, "warnings"))
def test_an_unreadable_form_is_refused_aloud(refused: Refused, rows: dict[str, Any]) -> None:
    assert rows[refused.id]["warnings"] == [SKIPPED], refused.source


# `A3010G` is left out: the base it ends in is the rCRS base, so the call is H either way
@pytest.mark.parametrize("refused", _cases([r for r in REFUSED if r.written != "A3010G"], "call"))
def test_an_unreadable_form_leaves_the_sample_its_node(
    refused: Refused, rows: dict[str, Any]
) -> None:
    assert rows[refused.id]["haplogroup"] == refused.node, refused.source


# Only `A3010G` can add a variant: the G it ends in is the rCRS base, listed if it is read
@pytest.mark.parametrize("refused", _cases([r for r in REFUSED if r.written == "A3010G"], "extra"))
def test_an_unreadable_form_adds_no_variant(refused: Refused, rows: dict[str, Any]) -> None:
    assert rows[refused.id]["extra_mutations"] == [], refused.source


@pytest.mark.parametrize("refused", _cases(REFUSED, "covered"))
def test_an_unreadable_form_is_not_a_covered_position(
    refused: Refused, rows: dict[str, Any]
) -> None:
    covered = round((COVERED - refused.unknown) / GENOME, 5)
    assert rows[refused.id]["coverage_fraction"] == covered, refused.source


# --- readings the owner decided on 1 Jan 2027 (TASKS.md B23, R-284 to R-286)

#: Two tokens at one position, the variant and the rCRS base, in both orders. Haplogrep
#: 3.3.2 (tree phylotree-fu-rcrs@1.3, run 2027-01-01) calls H's motif with either `H+152`
#: and lists `152T` as a private mutation; H+152 is H with `152C` and nothing else
TWO_AT_152 = ("152C 152T", "152T 152C")
#: The order whose call is wrong today: the last token wins
CALL_WRONG_TODAY = {"152C 152T"}


def _two(written: str, fails_today: bool) -> Any:
    marks = (pytest.mark.xfail(strict=True, reason="TASKS.md B23 gap 5"),) if fails_today else ()
    return pytest.param(written, id=written, marks=marks)


@pytest.mark.parametrize("written", [_two(w, w in CALL_WRONG_TODAY) for w in TWO_AT_152])
def test_two_bases_at_one_position_keep_the_variant(written: str, rows: dict[str, Any]) -> None:
    """R-286, "Keep both, as Haplogrep 3": the variant is scored in either order. Today the
    last token wins, so `152C 152T` is `H`."""
    assert rows[f"two bases: {written}"]["haplogroup"] == "H+152"


@pytest.mark.parametrize("written", [_two(w, True) for w in TWO_AT_152])
def test_two_bases_at_one_position_carry_a_warning(written: str, rows: dict[str, Any]) -> None:
    assert rows[f"two bases: {written}"]["warnings"] == [TWO_BASES]


def test_a_capital_d_is_a_deletion(rows: dict[str, Any]) -> None:
    """R-285: `249D` is a deletion, as `249d` is. H2a5b1 is H2a5b with `249d` and nothing
    else; read as IUPAC's A, G or T, or as the rCRS base, the sample is `H2a5b`."""
    assert rows["D"]["haplogroup"] == "H2a5b1"


@pytest.mark.xfail(strict=True, reason="TASKS.md B23 gap 9")
def test_a_capital_d_carries_a_warning(rows: dict[str, Any]) -> None:
    """R-285: "warn on D is okay"; `249d` stays quiet (its row in FORMS)."""
    assert rows["D"]["warnings"] == [CAPITAL_D]


def test_a_lower_case_transversion_is_firm(rows: dict[str, Any]) -> None:
    """R-284: a lower-case transversion is firm, PhyloTree's spelling. `4763a` on H1: H1am
    is H1 with `4763A` (C to A) and nothing else; read as a mixture with a deletion the
    sample is `H1`."""
    assert rows["transversion"]["haplogroup"] == "H1am"


@pytest.mark.xfail(strict=True, reason="TASKS.md B23 gap 3")
def test_a_lower_case_transversion_carries_a_warning(rows: dict[str, Any]) -> None:
    """R-284: "with a warning naming both readings"; never silent."""
    assert rows["transversion"]["warnings"] == [LOWER_CASE]


# --- the layout of the line, the range


@pytest.fixture(scope="module")
def layout_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for H1's motif in each layout of LAYOUTS, a file each."""
    directory = tmp_path_factory.mktemp("empop_layouts")
    tokens = motif("H1", "3010A").split() + ["3010A"]
    spellings = {"spaces": " ".join(tokens), "tabs": "\t".join(tokens), "two": "  ".join(tokens)}
    found = {}
    for index, (name, layout) in enumerate(LAYOUTS.items()):
        hsd = directory / f"layout{index}.hsd"
        hsd.write_text(layout.format(**spellings), encoding="utf-8")
        found[name] = _classify(hsd, directory / f"layout{index}.json")["s"]
    return found


@pytest.mark.parametrize("layout", LAYOUTS)
def test_a_layout_of_the_line_is_read(layout: str, layout_rows: dict[str, Any]) -> None:
    assert layout_rows[layout]["haplogroup"] == "H1"


@pytest.fixture(scope="module")
def range_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for each range column of RANGES, on a sample with 263G."""
    directory = tmp_path_factory.mktemp("empop_ranges")
    hsd = directory / "ranges.hsd"
    text = "".join(f"r{index}\t{rng}\t?\t263G\n" for index, (rng, _) in enumerate(RANGES))
    hsd.write_text(text, encoding="utf-8")
    by_sample = _classify(hsd, directory / "ranges.json", every_row_read=False)
    return {rng: by_sample[f"r{index}"] for index, (rng, _) in enumerate(RANGES)}


@pytest.mark.parametrize(("rng", "positions"), RANGES, ids=[rng for rng, _ in RANGES])
def test_a_range_covers_its_positions(
    rng: str, positions: int, range_rows: dict[str, dict[str, Any]]
) -> None:
    assert range_rows[rng]["coverage_fraction"] == round(positions / GENOME, 5)


# --- FASTA: the sequence of a node, with and without a length variant beside its variant


@pytest.fixture(scope="module")
def record_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for each sequence of RECORDS, from one FASTA file."""
    directory = tmp_path_factory.mktemp("empop_fasta")
    names = {record.id: f"r{index}" for index, record in enumerate(RECORDS)}
    records = [(names[record.id], spelled(record.tokens)) for record in RECORDS]
    fasta = write_fasta(directory / "records.fasta", records)
    by_sample = _classify(fasta, directory / "records.json")
    return {key: by_sample[name] for key, name in names.items()}


@pytest.mark.parametrize("record", _cases([r for r in RECORDS if record_calls_apart(r)], "call"))
def test_a_sequence_of_a_node_is_called_that_node(
    record: Record, record_rows: dict[str, Any]
) -> None:
    assert record_rows[record.id]["haplogroup"] == record.node, record.source


@pytest.mark.parametrize(
    "record",
    _cases(
        [r for r in RECORDS if record_at_stake(r) and _missing_tells(r, record_is_whole_branch(r))],
        "missing",
    ),
)
def test_a_sequence_of_a_node_leaves_none_of_its_motif_missing(
    record: Record, record_rows: dict[str, Any]
) -> None:
    assert record_rows[record.id]["missing_mutations"] == [], record.source


@pytest.mark.parametrize(
    "record", _cases([r for r in RECORDS if r.plus and r.extra is not None], "extra")
)
def test_a_sequence_of_a_node_leaves_over_what_the_source_says(
    record: Record, record_rows: dict[str, Any]
) -> None:
    assert record_rows[record.id]["extra_mutations"] == list(record.extra or ()), record.source


@pytest.mark.parametrize("record", _cases([r for r in RECORDS if r.listed], "listed"))
def test_a_sequence_lists_the_variants_of_the_published_alignment(
    record: Record, record_rows: dict[str, Any]
) -> None:
    listed = set(record_rows[record.id]["extra_mutations"])
    assert set(record.listed) <= listed, record.source


@pytest.mark.parametrize("record", [pytest.param(r, id=r.id) for r in RECORDS if r.fewest])
def test_the_competing_alignment_spells_the_same_sequence(record: Record) -> None:
    """The check on this file's table: ``fewest`` in place of ``replaces`` is the same
    bases, so a reader can come out either way and only the published one keeps the motif."""
    replaced = record.replaces.split()
    assert set(replaced) <= set(record.tokens.split()), record.replaces
    kept = [token for token in record.tokens.split() if token not in replaced]
    assert spelled(" ".join(kept + record.fewest.split())) == spelled(record.tokens)


# --- the reference in the skill

SKILL = Path(__file__).resolve().parent.parent / "evehap" / "skill"

#: The forms the reference's tables say eveHap reads, refuses or misreads
IN_THE_REFERENCE = (
    "G3010A 3010G G3010 249DEL 249del 249Del 249- A249- 249delA A249del 248d 247d 152Y "
    "T152Y 3010R 152N 152c 3010a 2156.1a 3010A/G 573.XC A3010G 2156.2A 3107N -315.1C 315+C "
    "309+CC -2156.1A 309.1CC 573.1CCC 524.1AC 302.1C 310.1C 567.1C 2150.1A 42.1C 490insT "
    "490+T 56.1A 8281-8289d 8281-8289del 8272-8280d 16024-576 16024-16569;1-576"
).split() + [
    "523DEL 524DEL",
    "523- 524-",
    "290DEL 291DEL",
    "290- 291-",
    "515d 516d",
    "289d 290d",
    "513d 514d",
    "309.1CT 310C",
    "16183d 16189C 16193.1C",
    "16183d 16189C",
    "310.1T 315.1C",
    "456T 456.1T",
    "961C 965.1C",
    "152C 152T",
    "16024-16569 1-576",
    "16024-16365 73-340",
    "16024-16365;73-340",
]


def test_the_skill_links_the_notation_reference() -> None:
    assert "(empop-notation.md)" in (SKILL / "SKILL.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("form", IN_THE_REFERENCE)
def test_the_reference_names_each_form_of_the_audit(form: str) -> None:
    reference = (SKILL / "empop-notation.md").read_text(encoding="utf-8")
    assert f"`{form}`" in reference
