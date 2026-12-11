"""The HSD range column says which positions were observed (TASKS.md A6, B13).

Inside the range a position that is not listed is reference; outside it, unobserved. A
missing range leaves only the listed polymorphisms observed, with a warning.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters import hsd
from tests.truth.cli import classify
from tests.truth.floors import placements
from tests.truth.haplotype import all_haplotypes
from tests.truth.tree import load_tree
from tests.truth.writers import hsd_tokens, write_hsd

CONTROL_REGION = "16024-16569;1-576"
CONTROL_REGION_LENGTH = (16569 - 16024 + 1) + 576
# Substitutions, a 9-bp deletion (B4) and an insertion (C4a'b'c)
NODES = ("H", "J1c2", "L3e2", "U5b1", "B4", "C4a'b'c")


def _in_control_region(token: str) -> bool:
    position = int("".join(c for c in token.split(".")[0] if c.isdigit()))
    return position >= 16024 or position <= 576


def _write(path: Path, sample_id: str, coverage_range: str, tokens) -> Path:
    path.write_text("\t".join([sample_id, coverage_range, "?", *tokens]) + "\n")
    return path


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_full_range_hsd_gives_the_node(tmp_path, tree_type):
    haps = all_haplotypes(tree_type)
    paths = [
        write_hsd(tmp_path / f"n{i}.hsd", [(f"n{i}", haps[node])]) for i, node in enumerate(NODES)
    ]
    rows = classify(paths, tree_type).rows
    assert [row.haplogroup for row in rows] == list(NODES)
    # Everything but rCRS's N at 3107 and the deleted positions
    assert all(row.coverage_fraction > 0.999 for row in rows)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_full_range_hsd_without_polymorphisms_is_rcrs(tmp_path, tree_type):
    rows = classify([_write(tmp_path / "s.hsd", "s", "1-16569", [])], tree_type).rows
    assert [(row.haplogroup, row.quality) for row in rows] == [("H2a2a1", "high")]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("node", ["J1c2", "B4", "L3e2", "U5b1"])
def test_control_region_hsd_is_not_called_below_what_it_shows(tmp_path, tree_type, node):
    tokens = [t for t in hsd_tokens(all_haplotypes(tree_type)[node]) if _in_control_region(t)]
    row = classify([_write(tmp_path / "s.hsd", "s", CONTROL_REGION, tokens)], tree_type).rows[0]
    tree = load_tree(tree_type)
    not_below = {"NA", *tree.phylogenetic_ancestors_or_self(node)}
    assert row.haplogroup in not_below
    # Regression floor, not a target (tests/truth/floors.py): on ac015b1, and again after
    # the G9/A1 fixes, J1c2, B4 and L3e2 were exact and U5b1 was U5b, on both trees;
    # a call at most 1 level up is required
    found = placements(tree_type, {"s": node}, {"s": row.haplogroup})
    assert found.called == 1, row
    assert found.mean_levels_above <= 1, row
    assert row.quality != "high"
    assert row.coverage_fraction == pytest.approx(CONTROL_REGION_LENGTH / 16569, abs=1e-4)


@pytest.mark.parametrize("missing", ["", "?"])
def test_missing_range_reads_only_the_listed_polymorphisms_and_says_so(tmp_path, missing):
    tokens = hsd_tokens(all_haplotypes("rcrs")["J1c2"])
    row = classify([_write(tmp_path / "s.hsd", "s", missing, tokens)], "rcrs").rows[0]
    assert "HSD_NO_RANGE" in row.warnings.split(";")
    assert row.coverage_fraction == pytest.approx(len(tokens) / 16569, abs=1e-4)


def test_out_of_range_insertion_is_skipped_not_the_sample(tmp_path):
    """TASKS.md B13: 16600.1A used to fail the whole sample."""
    tokens = [*hsd_tokens(all_haplotypes("rcrs")["J1c2"]), "16600.1A", "bogus"]
    run = classify([_write(tmp_path / "s.hsd", "s", "1-16569", tokens)], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert [row.haplogroup for row in run.rows] == ["J1c2"]
    assert "HSD_SKIPPED_POLYS" in run.rows[0].warnings.split(";")


@pytest.mark.parametrize(
    ("text", "first", "last", "size"),
    [
        ("1-16569", 1, 16569, 16569),
        ("16024-16569;1-576", 1, 16569, CONTROL_REGION_LENGTH),
        ("16024-16569; 1-576", 1, 16569, CONTROL_REGION_LENGTH),
        ("16024-576", 1, 16569, CONTROL_REGION_LENGTH),
        ("73", 73, 73, 1),
    ],
)
def test_parse_range(text, first, last, size):
    positions = hsd.parse_range(text)
    assert positions is not None
    assert min(positions) == first
    assert max(positions) == last
    assert len(positions) == size


@pytest.mark.parametrize(
    ("text", "size"),
    [
        ("1-16569;", 16569),
        ('"16024-576;"', CONTROL_REGION_LENGTH),
        ("16024-16569, 1-576", CONTROL_REGION_LENGTH),
        ("16024-16569;1-576;", CONTROL_REGION_LENGTH),
        ("'16024-16569 ; 1-576'", CONTROL_REGION_LENGTH),
        ("16024 - 16569 1-576", CONTROL_REGION_LENGTH),
        # Haplogrep's own evaluation data (genepi/haplogrep3 data/examples): position lists
        ('"16024-16569 ; 1-576 ; 750 ; 4769 ;"', CONTROL_REGION_LENGTH + 2),
        ('"16024-576;1119;8281-8289;8392"', CONTROL_REGION_LENGTH + 11),
    ],
)
def test_parse_range_accepts_the_spellings_haplogrep_writes(text, size):
    """Haplogrep writes ranges with a trailing ``;``; files edited by hand or exported from
    spreadsheets carry quotes, commas and spaces."""
    positions = hsd.parse_range(text)
    assert positions is not None
    assert len(positions) == size


def test_a_range_with_a_trailing_semicolon_is_classified(tmp_path):
    tokens = hsd_tokens(all_haplotypes("rcrs")["J1c2"])
    run = classify([_write(tmp_path / "s.hsd", "s", "1-16569;", tokens)], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert [row.haplogroup for row in run.rows] == ["J1c2"]


def test_an_unreadable_range_is_reported_for_its_sample(tmp_path):
    """The sample is not classified on a guessed range: its file gets an error naming the
    range, and the others are still classified; the run exits 1 (B6)."""
    tokens = hsd_tokens(all_haplotypes("rcrs")["J1c2"])
    bad = _write(tmp_path / "bad.hsd", "bad", "1-16569x", tokens)
    good = _write(tmp_path / "good.hsd", "good", "1-16569", tokens)
    run = classify([bad, good], "rcrs")
    assert [(row.sample_id, row.status) for row in run.rows] == [("bad", "error"), ("good", "ok")]
    assert "1-16569x" in run.stderr
    assert "1-16569x" in run.rows[0].error
    assert run.exit_code == 1


def test_a_line_without_a_haplogroup_column_keeps_its_first_polymorphism(tmp_path):
    """``id <TAB> range <TAB> polys``: the third column is polymorphisms, not a haplogroup."""
    tokens = hsd_tokens(all_haplotypes("rcrs")["J1c2"])
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", "1-16569", " ".join(tokens)]) + "\n")
    profile = hsd.HSDAdapter().extract_profile(str(path))
    listed = {hsd.parse_polymorphism(t)[1].position for t in tokens}
    assert listed <= {p for p, o in profile.observations.items() if o.source == "HSD"}


@pytest.mark.parametrize("text", ["", "?", "  "])
def test_parse_range_unknown(text):
    assert hsd.parse_range(text) is None


@pytest.mark.parametrize("text", ["0-100", "1-16570", "a-b", "100-"])
def test_parse_range_rejects_bad_ranges(text):
    with pytest.raises(ValueError):
        hsd.parse_range(text)


@pytest.mark.parametrize(
    "text", ["0 5", "0,5", "5 16570", "16570,16571", "1-576;0 5", "0, 5;1-576"]
)
def test_an_out_of_range_position_is_reported_as_out_of_range_not_a_lost_dash(text):
    """``0 5`` has no range to restore: 0 is outside the genome, and that is the error."""
    with pytest.raises(ValueError, match=f"is outside 1-{hsd.MTDNA_LENGTH}"):
        hsd.parse_range(text)


@pytest.mark.parametrize(
    "text",
    [
        "16024 16569",
        "16024,16569",
        "16024, 16569",
        "16024 ,16569",
        "16024,\t16569",
        "16024,,16569",
        "16024, ,16569",
        "16024,16569,",
        ",16024,16569",
        # One ";"-separated segment of two positions, beside others (lead decision)
        "1-576;16024 16569",
        "1-576;16024,16569",
        "16024,16569;1-576",
        "1-576; 16024 , 16569 ;",
    ],
)
def test_parse_range_rejects_two_positions_joined_by_a_space_or_comma(text):
    """A field of exactly two positions joined by a space or comma is a range that lost its
    ``-`` as likely as two positions; read as two positions it classified the sample on 2
    of 16,569 (TOO_FEW_SITES, exit 0). Haplogrep writes two positions as ``a;b``."""
    with pytest.raises(ValueError, match="write 16024-16569 for a range or 16024;16569 for two"):
        hsd.parse_range(text)


@pytest.mark.parametrize(
    ("text", "size"),
    [
        ("16024;16569", 2),
        ("16024 ; 16569;", 2),
        ("73,263,315", 3),
        ("73 263 315", 3),
        ("16024-16569,73", 547),
        ("16024-16569,73,263", 548),
        ("73 , 16024-16569", 547),
        ("16024-16569;1-576;750;4769", CONTROL_REGION_LENGTH + 2),
        ("1-576;750,4769,8392", 579),
        ("1-576;16024-16569,750", 576 + 546 + 1),
        ("16024,;16569", 2),
    ],
)
def test_parse_range_reads_position_lists_and_positions_beside_a_range(text, size):
    """Only a ``;``-separated segment of exactly two positions can be a lost ``-``: three
    or more positions, or positions beside a range within the segment, are a list (as
    before 8f0853a); a ``;`` between two positions makes them two segments."""
    positions = hsd.parse_range(text)
    assert positions is not None
    assert len(positions) == size


def test_a_range_written_without_its_dash_is_reported_for_its_sample(tmp_path):
    path = tmp_path / "s1.hsd"
    path.write_text("s1\t16024 16569\t?\t16129A\t16223T\n")
    run = classify([path], "rcrs")
    assert [(row.sample_id, row.status) for row in run.rows] == [("s1", "error")]
    assert "16024 16569" in run.stderr


@pytest.mark.parametrize(
    ("text", "first", "second"),
    [("1-576;73,263", "73", "263"), ("16024-16569;1-576;750 4769", "750", "4769")],
)
def test_a_segment_of_two_positions_is_refused_beside_other_segments(text, first, second):
    """``1-576;16024 16569`` read the control region plus two positions (lead decision:
    the lost-dash refusal applies per ``;``-separated segment)."""
    with pytest.raises(ValueError, match=f"write {first}-{second} for a range or {first};{second}"):
        hsd.parse_range(text)
