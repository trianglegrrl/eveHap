"""A weights file someone gives is checked whole before it scores a tree (TASKS.md H12,
``docs/design/tree-own-weights.md``): its size, its text, every line's mutation and weight,
and how it fits the tree. The bundled files, Haplogrep's own, pass the check and read as the
lenient reader reads them.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import pytest

from evehap import tree_weights
from evehap.core.phylotree import Phylotree
from evehap.core.roots import rcrs_sequence
from evehap.core.weights import load_mutation_weights
from evehap.resources import TREE_TYPES
from evehap.tree_weights import WeightsRefused, checked_weights, fit_to_tree

MADE = Path(__file__).resolve().parent / "fixtures" / "own_weights"


def _file(tmp_path: Path, text: str | bytes) -> str:
    path = tmp_path / "weights.txt"
    path.write_bytes(text if isinstance(text, bytes) else text.encode())
    return str(path)


def _made_tree() -> Phylotree:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(MADE / "tree.xml"), None, rcrs_sequence())


@pytest.mark.parametrize("tree_type", sorted(TREE_TYPES))
def test_a_bundled_file_passes_and_reads_as_the_lenient_reader_reads_it(tree_type: str) -> None:
    path = str(TREE_TYPES[tree_type]["weights"])
    assert checked_weights(path).weights == load_mutation_weights(path)


def test_the_first_weight_column_is_the_weight(tmp_path: Path) -> None:
    assert checked_weights(_file(tmp_path, "73G\t2.5\t9.0\t9.0\n")).weights == {"73G": 2.5}


def test_blank_and_comment_lines_are_not_mutations(tmp_path: Path) -> None:
    assert checked_weights(_file(tmp_path, "# made by hand\n\n73G\t2.5\n")).written == ("73G",)


def test_a_back_mutation_gives_its_forward_mutation_its_weight(tmp_path: Path) -> None:
    assert checked_weights(_file(tmp_path, "152C!\t1.0\n")).weights["152C"] == 1.0


@pytest.mark.parametrize(
    "mutation", ["73G", "8281d", "573.XC", "455.1T", "152C!", "523", "8289.1CCCCCTCTA", "3107Y"]
)
def test_a_mutation_spelled_as_haplogrep_spells_one_is_read(tmp_path: Path, mutation: str) -> None:
    assert checked_weights(_file(tmp_path, f"{mutation}\t5.0\n")).written == (mutation,)


@pytest.mark.parametrize(
    ("line", "said"),
    [
        ("73G", "no weight"),
        ("73G 5.0", "not a mutation"),
        ("73G\tfive", "not a number"),
        ("73G\t", "no weight"),
        ("73G\tnan", "from 1 to 10"),
        ("73G\tinf", "from 1 to 10"),
        ("73G\t0", "from 1 to 10"),
        ("73G\t-3", "from 1 to 10"),
        ("73G\t0.99", "from 1 to 10"),
        ("73G\t10.01", "from 1 to 10"),
        ("G73\t5.0", "not a mutation"),
        ("0G\t5.0", "not a mutation"),
        ("455.0T\t5.0", "not a mutation"),
        ("16570G\t5.0", "not a mutation"),
        ("73G;rm -rf\t5.0", "not a mutation"),
        ("\t5.0", "not a mutation"),
    ],
)
def test_a_bad_line_is_refused_by_its_number(tmp_path: Path, line: str, said: str) -> None:
    with pytest.raises(WeightsRefused, match=f"line 2: .*{said}"):
        checked_weights(_file(tmp_path, f"263G\t5.0\n{line}\n"))


def test_a_weight_of_exactly_1_and_of_exactly_10_are_read(tmp_path: Path) -> None:
    read = checked_weights(_file(tmp_path, "73G\t1\n263G\t10\n")).weights
    assert read == {"73G": 1.0, "263G": 10.0}


def test_a_mutation_with_two_weights_is_refused(tmp_path: Path) -> None:
    with pytest.raises(WeightsRefused, match="line 3: 73G has another weight on line 1"):
        checked_weights(_file(tmp_path, "73G\t5.0\n263G\t5.0\n73G\t6.0\n"))


def test_a_mutation_with_the_same_weight_twice_is_read_once(tmp_path: Path) -> None:
    assert checked_weights(_file(tmp_path, "73G\t5.0\n73G\t5.0\n")).written == ("73G",)


@pytest.mark.parametrize("text", ["", "\n\n", "# only a comment\n"])
def test_a_file_without_a_mutation_is_refused(tmp_path: Path, text: str) -> None:
    with pytest.raises(WeightsRefused, match="no mutation"):
        checked_weights(_file(tmp_path, text))


def test_a_file_that_is_not_utf8_text_is_refused(tmp_path: Path) -> None:
    with pytest.raises(WeightsRefused, match="not UTF-8 text"):
        checked_weights(_file(tmp_path, b"73G\t5.0\n\xff\xfe\n"))


def test_a_file_over_the_size_limit_is_refused_unread(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(tree_weights, "MAX_WEIGHTS_BYTES", 8)
    with pytest.raises(WeightsRefused, match="more than 8 bytes"):
        checked_weights(_file(tmp_path, "73G\t5.0\n263G\t5.0\n"))


def test_the_size_limit_is_16_mib() -> None:
    assert tree_weights.MAX_WEIGHTS_BYTES == 16 * 1024 * 1024


def test_a_directory_is_refused(tmp_path: Path) -> None:
    with pytest.raises(WeightsRefused, match="not a file"):
        checked_weights(str(tmp_path))


def test_a_missing_file_is_refused(tmp_path: Path) -> None:
    with pytest.raises(WeightsRefused, match="no such file"):
        checked_weights(str(tmp_path / "absent.txt"))


def test_the_made_tree_s_own_file_leaves_no_mutation_without_a_weight() -> None:
    fit = fit_to_tree(checked_weights(str(MADE / "weights.txt")), _made_tree())
    assert fit.no_weight == ()


def test_the_made_tree_s_own_file_has_no_line_the_tree_lacks() -> None:
    fit = fit_to_tree(checked_weights(str(MADE / "weights.txt")), _made_tree())
    assert fit.unknown == ()


def test_a_mutation_of_the_tree_without_a_line_is_counted(tmp_path: Path) -> None:
    text = (MADE / "weights.txt").read_text().replace("10873C\t10.0\n", "")
    fit = fit_to_tree(checked_weights(_file(tmp_path, text)), _made_tree())
    assert fit.no_weight == ("10873C",)


def test_a_line_that_names_no_mutation_of_the_tree_is_counted(tmp_path: Path) -> None:
    text = (MADE / "weights.txt").read_text() + "3A\t2.0\n"
    fit = fit_to_tree(checked_weights(_file(tmp_path, text)), _made_tree())
    assert fit.unknown == ("3A",)


def test_the_tree_s_mutations_are_counted(tmp_path: Path) -> None:
    # tree.xml writes 27 polys: 8 on P, 3 on P1, 4 on P2, 12 on Q
    fit = fit_to_tree(checked_weights(str(MADE / "weights.txt")), _made_tree())
    assert fit.mutations == 27


def test_a_file_that_names_no_mutation_of_the_tree_fits_nothing(tmp_path: Path) -> None:
    fit = fit_to_tree(checked_weights(_file(tmp_path, "3A\t2.0\n5C\t3.0\n")), _made_tree())
    assert fit.named == 0
