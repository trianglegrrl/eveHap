"""An HSD line whose insertion or deletion the tree writes another way carries
``HSD_UNALIGNED_INDEL`` and is not re-aligned (TASKS.md B23, R-306: "Warn only in 2.0.0";
``docs/design/hsd-notation.md``, "An indel the tree writes another way").

No expected value is eveHap's own output:

- The lines and the tree's spelling of each are the published alignments of the gap 7 rows
  of ``tests/empop_notation_forms.py`` (Bandelt and Parson 2008, Table 1; Huber et al. 2018,
  3.1; SWGDAM example 32; ISFG 3.2 rule 2), each on the motif of its node of the tree.
- That two spellings are the same bases is checked by ``spelled``, by no eveHap code.
- Which of the tree's tokens is a hotspot is Haplogrep 3's list (van Oven and Kayser 2009:
  315.1C, 523d 524d, 16183C).
- A line written as the tree writes it is a node's own motif, replayed from the tree file.
"""

from __future__ import annotations

import itertools
import os
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.hsd_guidance import page_link
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.empop_notation_forms import FORMS, Form, motif, spelled
from tests.hsd_lines import Ran, run_lines
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import hsd_tokens

UNALIGNED = "HSD_UNALIGNED_INDEL"
HOTSPOT = "HOTSPOT_VARIANT"
TWO_BASES = "HSD_TWO_BASES"
LINK = page_link("unaligned-indels")
NOT_REALIGNED = "eveHap does not re-align an HSD line to the tree's spelling, so"
#: The call is at risk only then: most warned lines keep their call (HG01842 of the 1000
#: Genomes file is F1a1a written either way)
IF_IN_THESE_BASES = (
    "if the sample's haplogroup has a mutation in these bases, the call may be shallower"
)

#: The gap 7 rows that are warned of: what the sentence names as read, what the tree writes
#: for the same bases (the published alignment), what follows, and the row's codes
WARNED = {
    "M37+152+151:151d 152.1C": (
        "151d 152.1C",
        "151T 152C",
        f"nothing matches the tree's 151T 152C; {IF_IN_THESE_BASES}",
        [UNALIGNED],
    ),
    "M30a:513d 514d": (
        "513d 514d",
        "513A 523d 524d",
        f"nothing matches the tree's 513A; {IF_IN_THESE_BASES}",
        [UNALIGNED],
    ),
    "J2a1a1a:310.1T": (
        "310.1T",
        "311T 315.1C",
        f"nothing matches the tree's 311T; {IF_IN_THESE_BASES}",
        [UNALIGNED],
    ),
    "H1+16189:16183d 16189C 16193.1C": (
        "16183d 16193.1C",
        "16183C",
        "the row does not leave out 16183C as a hotspot",
        [HOTSPOT, UNALIGNED],
    ),
}
#: The gap 7 row that is not: the tree writes R8b2's `456T 456.1T` itself, and the line
#: written Huber's way is read the same, so nothing of the tree is unmatched
NOT_WARNED = "H5'36:456.1T"
GAP_7 = {form.id: form for form in FORMS if form.gap == "gap 7"}


def _sentence(key: str) -> str:
    read, tree, effect, _ = WARNED[key]
    return (
        f"{read} is read where the tree writes the same bases as {tree}. "
        f"{NOT_REALIGNED} {effect}. See {LINK}"
    )


def _said_of(ran: Ran, sample: str) -> list[str]:
    start = f"sample '{sample}': "
    return [line[len(start) :] for line in ran.warnings_said() if line.startswith(start)]


def _reversed(line: str) -> str:
    return " ".join(reversed(line.split()))


@pytest.fixture(scope="module")
def gap(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    """Each gap 7 line, the same tokens in the opposite order, and the line as the tree
    writes it, in that order for each row: samples s0, s1, s2, then s3, ..."""
    lines = {}
    for key, form in GAP_7.items():
        lines[key] = form.line
        lines[f"{key} reversed"] = _reversed(form.line)
        lines[f"{key} as the tree"] = form.sequence_tokens
    return run_lines(tmp_path_factory.mktemp("unaligned"), lines)


def _sample(key: str, offset: int = 0) -> str:
    return f"s{3 * list(GAP_7).index(key) + offset}"


def test_the_table_names_the_five_gap_7_rows() -> None:
    assert sorted(GAP_7) == sorted([*WARNED, NOT_WARNED])


@pytest.mark.parametrize("key", WARNED)
def test_the_line_and_the_trees_spelling_are_the_same_bases(key: str) -> None:
    """The check on the table, by hand-built sequences."""
    read, tree, _, _ = WARNED[key]
    form: Form = GAP_7[key]
    kept = [token for token in form.line.split() if token not in read.split()]
    assert spelled(" ".join([*kept, *tree.split()])) == spelled(form.line)


@pytest.mark.parametrize("key", WARNED)
def test_the_trees_spelling_is_the_published_one(key: str) -> None:
    read, tree, _, _ = WARNED[key]
    form: Form = GAP_7[key]
    kept = [token for token in form.line.split() if token not in read.split()]
    assert sorted([*kept, *tree.split()]) == sorted(form.sequence_tokens.split())


@pytest.mark.parametrize("key", WARNED)
def test_a_line_the_tree_writes_another_way_carries_the_code(key: str, gap: Ran) -> None:
    assert gap.rows[key]["warnings"] == WARNED[key][3]


@pytest.mark.parametrize("key", WARNED)
def test_the_sentence_names_what_was_read_and_what_the_tree_writes(key: str, gap: Ran) -> None:
    assert _said_of(gap, _sample(key)) == [_sentence(key)]


@pytest.mark.parametrize("key", WARNED)
def test_the_tokens_in_another_order_say_the_same(key: str, gap: Ran) -> None:
    assert _said_of(gap, _sample(key, 1)) == [_sentence(key)]


@pytest.mark.parametrize("key", WARNED)
def test_the_tokens_in_another_order_carry_the_same_codes(key: str, gap: Ran) -> None:
    assert gap.rows[f"{key} reversed"]["warnings"] == WARNED[key][3]


@pytest.mark.parametrize("key", GAP_7)
def test_a_line_written_as_the_tree_writes_it_carries_no_code(key: str, gap: Ran) -> None:
    assert UNALIGNED not in gap.rows[f"{key} as the tree"]["warnings"]


@pytest.mark.parametrize("key", GAP_7)
def test_a_line_written_as_the_tree_writes_it_says_nothing(key: str, gap: Ran) -> None:
    assert _said_of(gap, _sample(key, 2)) == []


def test_an_insertion_the_tree_itself_writes_there_carries_no_code(gap: Ran) -> None:
    """R8b2 is written `456T 456.1T` in the tree: nothing of the tree is unmatched."""
    assert gap.rows[NOT_WARNED]["warnings"] == []


def test_that_line_is_the_row_of_the_other_spelling(gap: Ran) -> None:
    """Why no warning is true of it: written Huber's way (`455.1T 456T`) the row is the
    same, so the line loses nothing by its spelling."""
    row, other = gap.rows[NOT_WARNED], gap.rows[f"{NOT_WARNED} as the tree"]
    assert {**other, "sample_id": row["sample_id"]} == row


def test_the_sentence_is_said_once_a_sample(gap: Ran) -> None:
    assert len(gap.warnings_said()) == 2 * len(WARNED)


def test_the_call_is_not_moved_by_the_warning(gap: Ran) -> None:
    """Warn only (R-306): M30a written `513d 514d` is still called its parent, M30."""
    assert gap.rows["M30a:513d 514d"]["haplogroup"] == "M30"


# --- lines that are not warned of


def _with_an_indel(tree: str, step: int) -> dict[str, str]:
    """The motif of every ``step``-th node of ``tree`` whose motif has an insertion or a
    deletion, as the tree writes it."""
    lines = {}
    for name, haplotype in sorted(all_haplotypes(tree).items()):
        if haplotype.deletions or haplotype.insertions:
            lines[name] = " ".join(hsd_tokens(haplotype))
    return {name: lines[name] for name in sorted(lines)[::step]}


@pytest.fixture(scope="module")
def motifs(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    return run_lines(tmp_path_factory.mktemp("motifs"), _with_an_indel("rcrs", 7))


@pytest.fixture(scope="module")
def rsrs_motifs(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    """The rsrs tree writes `965.XC` and `8278.XC`, an insertion of a length it does not
    say, where the default tree writes `960.1C` and `8276.1C`: A5b and R11 are in the slice."""
    lines = _with_an_indel("rsrs", 7) | {
        name: " ".join(hsd_tokens(all_haplotypes("rsrs")[name])) for name in ("A5b", "R11")
    }
    return run_lines(tmp_path_factory.mktemp("rsrs_motifs"), lines, "--tree-type", "rsrs")


def test_no_motif_of_the_rsrs_tree_carries_the_code(rsrs_motifs: Ran) -> None:
    warned = [name for name, row in rsrs_motifs.rows.items() if UNALIGNED in row["warnings"]]
    assert warned == []


def test_the_rsrs_slice_holds_an_insertion_of_no_stated_length(rsrs_motifs: Ran) -> None:
    assert "965.1C" in _with_an_indel("rsrs", 1)["A5b"].split()


def test_the_slice_of_motifs_with_an_indel_is_not_small() -> None:
    assert len(_with_an_indel("rcrs", 7)) > 100


def test_no_motif_of_the_tree_carries_the_code(motifs: Ran) -> None:
    assert [name for name, row in motifs.rows.items() if UNALIGNED in row["warnings"]] == []


def test_no_motif_of_the_tree_says_the_sentence(motifs: Ran) -> None:
    assert motifs.stderr.count("is read where the tree writes") == 0


@pytest.fixture(scope="module")
def others(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    m30a = GAP_7["M30a:513d 514d"].line
    lines = {
        "plain": motif("H"),
        # an indel moved 3' along the rCRS is read as the tree's already
        "5' of the tree": f"{motif('H2a5b1', '249d')} 248d",
        # a private indel no spelling of the tree equals
        "private": f"{motif('H')} 44.1C",
        # the tree's spelling too: two tokens at 513, which is not one sequence
        "both spellings": f"{m30a} 513A",
        # `522.1C` is the bases of `523d 524.1AC`: half of the hotspot `523d 524d` with a
        # hotspot insertion, which nobody writes
        "half a hotspot": f"{motif('F1e1')} 522.1C",
        # the reader stores `524d` alone as `525d`; the hotspot is `523d 524d`, not its half
        "stored another way": f"{motif('U6a7a1b')} 524d",
        # with M7b1a1a2's `16189C` this is the bases of `16193.1C 16193.2C` without it:
        # a spelling that gives up a mutation of the tree the line has
        "gives up a mutation": f"{motif('M7b1a1a2')} 16187.1C 16187.2T",
        # the reader stops the insertion before the listed `16189C`; the tree's hotspot
        # for an eleventh C is `16193.1C` (ISFG 3.2 rule 2)
        "a hotspot's": f"{motif('H')} 16188.1C 16189C",
        # a range with a space in it is refused aloud and its span, 516-519, is not
        # observed: the window of `513d 514d` is then not one known sequence
        "a refused range beside it": f"{m30a} 516- 519d",
        # the refused halves are not read as two deletions, so nothing is looked at
        "a refused range alone": f"{motif('H')} 8281- 8289d",
    }
    return run_lines(tmp_path_factory.mktemp("others"), lines)


SILENT = [
    "plain",
    "5' of the tree",
    "private",
    "half a hotspot",
    "stored another way",
    "gives up a mutation",
    "a refused range beside it",
    "a refused range alone",
]


@pytest.mark.parametrize("key", SILENT)
def test_a_line_with_nothing_the_tree_writes_another_way_has_no_code(key: str, others: Ran) -> None:
    assert UNALIGNED not in others.rows[key]["warnings"]


@pytest.mark.parametrize("key", ["a refused range beside it", "a refused range alone"])
def test_a_line_with_a_refused_range_says_no_sentence_of_the_tree(key: str, others: Ran) -> None:
    sample = list(others.rows).index(key)
    said = [line for line in _said_of(others, f"s{sample}") if NOT_REALIGNED in line]
    assert said == []


def test_the_refused_range_is_what_silences_the_line(others: Ran) -> None:
    """The same line without the refused tokens is warned of (WARNED), so the silence is
    the span's, not the line's."""
    assert "HSD_SKIPPED_POLYS" in others.rows["a refused range beside it"]["warnings"]


def test_an_insertion_stopped_before_a_listed_base_is_the_hotspots(others: Ran) -> None:
    sample = list(others.rows).index("a hotspot's")
    said = _said_of(others, f"s{sample}")
    assert said == [
        "16188.1C is read where the tree writes the same bases as 16193.1C. "
        f"{NOT_REALIGNED} the row does not leave out 16193.1C as a hotspot. See {LINK}"
    ]


def test_the_insertion_and_the_hotspot_are_the_same_bases() -> None:
    assert spelled(f"{motif('H')} 16188.1C 16189C") == spelled(f"{motif('H')} 16189C 16193.1C")


def test_a_line_with_both_spellings_carries_the_two_tokens_code_alone(others: Ran) -> None:
    assert others.rows["both spellings"]["warnings"] == [TWO_BASES]


def test_a_window_that_is_not_all_in_the_range_is_not_judged(tmp_path: Path) -> None:
    """525 is outside the range: the bases beside the deletion are not all known."""
    hsd = tmp_path / "lines.hsd"
    line = GAP_7["M30a:513d 514d"].line.replace(" ", "\t")
    hsd.write_text(f"s0\t1-524;526-16569\t?\t{line}\n", encoding="utf-8")
    out = tmp_path / "out.tsv"
    result = CliRunner().invoke(main, ["classify", str(hsd), "--output", str(out), "-q"])
    assert (result.exit_code, UNALIGNED in out.read_text(encoding="utf-8")) == (0, False)


# --- nothing to name, and lines that are silent though a call is lost

#: An insertion and a deletion that cancel: each line is H's own sequence
CANCELLING = ["312.1C 313d", "523d 524d 523.1A 523.2C", "315d 315.1C"]


def _position(token: str) -> int:
    return int("".join(itertools.takewhile(str.isdigit, token)))


def _pairs(count: int) -> str:
    """``count`` cancelling pairs 20 positions apart, from 4800: the base at each position
    inserted before it and the position deleted. The motif's own tokens there are left
    out, so that no position is written twice."""
    rcrs = rcrs_sequence()
    positions = range(4800, 4800 + 20 * count, 20)
    taken = set(positions) | {p - 1 for p in positions}
    kept = [token for token in motif("H").split() if _position(token) not in taken]
    pairs = [f"{p - 1}.1{rcrs[p - 1]} {p}d" for p in positions]
    return " ".join([*kept, *pairs])


def nothing_u5() -> str:
    """U5a1a2b*'s `299.1C` written as an insertion at the other end of the C run, with the
    two substitutions that make the same bases."""
    return f"{motif('U5a1a2b*', '299.1C')} 300C 303A 308.1C"


@pytest.fixture(scope="module")
def nothing(tmp_path_factory: pytest.TempPathFactory) -> Ran:
    lines = {tokens: f"{motif('H')} {tokens}" for tokens in CANCELLING}
    lines["60 pairs"] = _pairs(60)
    lines["500 pairs"] = _pairs(500)
    # B4d3's `16185T 16193d` written another way: the tree's spelling gives up `16186T`
    lines["B4d3"] = f"{motif('B4d3', '16185T 16193d')} 16185d 16186T"
    # V27's `569T` with the hotspot `573.1C`, written as one insertion: the tree writes
    # the insertion after 573 without a length, which is not offered as a spelling
    lines["V27"] = f"{motif('V27', '569T')} 568.1T"
    lines["U5a1a2b*"] = nothing_u5()
    return run_lines(tmp_path_factory.mktemp("nothing"), lines)


@pytest.mark.parametrize("tokens", CANCELLING)
def test_a_cancelling_pair_is_the_sequence_without_it(tokens: str) -> None:
    assert spelled(f"{motif('H')} {tokens}") == spelled(motif("H"))


@pytest.mark.parametrize("tokens", CANCELLING)
def test_a_cancelling_pair_carries_no_code(tokens: str, nothing: Ran) -> None:
    assert UNALIGNED not in nothing.rows[tokens]["warnings"]


def test_no_sentence_names_nothing(nothing: Ran) -> None:
    """Where the tree writes nothing, there is no spelling to name: no sentence with an
    empty TREE."""
    assert [line for line in nothing.warnings_said() if NOT_REALIGNED in line] == []


@pytest.mark.parametrize("key", ["60 pairs", "500 pairs"])
def test_many_cancelling_pairs_are_still_a_row(key: str, nothing: Ran) -> None:
    """A row the reader classifies is never made an error row by the warning: a window
    wider than ``WIDEST`` positions is not judged."""
    assert nothing.rows[key]["status"] == "ok"


@pytest.mark.parametrize("key", ["60 pairs", "500 pairs"])
def test_many_cancelling_pairs_are_the_call_of_the_sequence(key: str, nothing: Ran) -> None:
    assert nothing.rows[key]["haplogroup"] == "H"


def test_the_silent_b4d3_line_is_the_same_bases_as_its_motif() -> None:
    written = f"{motif('B4d3', '16185T 16193d')} 16185d 16186T"
    assert spelled(written) == spelled(motif("B4d3"))


def test_a_spelling_that_gives_up_a_mutation_is_not_named(nothing: Ran) -> None:
    """What ``docs/notation.md`` says of the warning's silence: B4d3 written another way
    carries no HSD_UNALIGNED_INDEL. It is B4d3 as a complete sequence, by the depth rule
    (TASKS.md A42); before B23 was put on that rule it was backed off to B4d1'2'3."""
    row = nothing.rows["B4d3"]
    assert (row["haplogroup"], UNALIGNED in row["warnings"]) == ("B4d3", False)


def test_the_silent_u5a1a2b_line_is_the_same_bases_as_its_motif() -> None:
    assert spelled(nothing_u5()) == spelled(motif("U5a1a2b*"))


def test_a_line_can_lose_its_call_with_no_code(nothing: Ran) -> None:
    """The page's example of a call lost in silence: the tree has an insertion of a C in
    this run itself (`309.1C`, a hotspot), so the line is not looked at."""
    row = nothing.rows["U5a1a2b*"]
    assert (row["haplogroup"], UNALIGNED in row["warnings"]) == ("U5a1a2b", False)


def test_the_silent_v27_line_is_the_same_bases_as_its_motif() -> None:
    assert spelled(f"{motif('V27', '569T')} 568.1T") == spelled(f"{motif('V27')} 573.1C")


def test_an_insertion_the_tree_writes_with_no_length_is_silent(nothing: Ran) -> None:
    row = nothing.rows["V27"]
    assert (row["haplogroup"], row["warnings"]) == ("V", [])


# --- the option, the trees, the workers, the output


@pytest.mark.parametrize("notation", ["phylotree", "empop"])
def test_the_code_is_carried_under_a_notation(notation: str, tmp_path: Path) -> None:
    """Not a matter of convention. `513DEL 514DEL` is a deletion in both notations."""
    line = GAP_7["M30a:513d 514d"].line.replace("513d 514d", "513DEL 514DEL")
    ran = run_lines(tmp_path, {"M30a": line}, "--notation", notation)
    assert UNALIGNED in ran.rows["M30a"]["warnings"]


def _line_on(tree: str) -> str:
    """M30a's motif on ``tree`` with Bandelt's `513d 514d` for its `513A 523d 524d`."""
    tokens = list(hsd_tokens(all_haplotypes(tree)["M30a"]))
    assert "513A" in tokens
    kept = [token for token in tokens if token not in ("513A", "523d", "524d")]
    return " ".join([*kept, "513d", "514d"])


#: rcrs17 is PhyloTree 17 against the rCRS, as the default tree is: the same motif
@pytest.mark.parametrize(
    ("tree", "motif_of"), [("rcrs", "rcrs"), ("rsrs", "rsrs"), ("rcrs17", "rcrs")]
)
def test_the_sentence_is_said_on_each_bundled_tree(
    tree: str, motif_of: str, tmp_path: Path
) -> None:
    ran = run_lines(tmp_path, {"M30a": _line_on(motif_of)}, "--tree-type", tree)
    assert _said_of(ran, "s0") == [_sentence("M30a:513d 514d")]


MITOLEAF = Path(os.environ.get("EVEHAP_DATA_DIR", "/tmp/r3job/net/data"))


@pytest.mark.skipif(
    not (MITOLEAF / "mitoleaf_tree.json").exists(), reason="no downloaded mitoLeaf tree"
)
def test_the_sentence_is_said_on_mitoleaf(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv("EVEHAP_DATA_DIR", str(MITOLEAF))
    ran = run_lines(tmp_path, {"M30a": _line_on("rcrs")}, "--tree-type", "mitoleaf")
    assert _said_of(ran, "s0") == [_sentence("M30a:513d 514d")]


def test_the_bytes_are_the_same_for_one_worker_and_two(tmp_path: Path) -> None:
    lines: dict[str, str] = {}
    for index in range(3):
        lines |= {f"{key} {index}": form.line for key, form in GAP_7.items()}
    runs = []
    for workers in ("1", "2"):  # in one directory: the rows name the file
        ran = run_lines(tmp_path, lines, "--workers", workers)
        runs.append((ran.tsv, ran.json, ran.stderr))
    assert runs[0] == runs[1]


def test_the_tsv_header_is_the_one_of_a_file_that_is_not_warned(gap: Ran, motifs: Ran) -> None:
    assert gap.tsv.splitlines()[0] == motifs.tsv.splitlines()[0]


def test_the_json_keys_are_those_of_a_row_that_is_not_warned(gap: Ran) -> None:
    warned, plain = gap.rows["M30a:513d 514d"], gap.rows["M30a:513d 514d as the tree"]
    assert list(warned) == list(plain)


def test_the_sentence_is_on_stderr_and_not_in_the_rows(gap: Ran) -> None:
    assert "is read where the tree writes" not in gap.tsv + gap.json


def test_the_warning_does_not_change_the_exit_code(gap: Ran) -> None:
    assert gap.code == 0
