"""--top-n sets how many alternative haplogroups a JSON row lists (TASKS.md H5).

The alternatives are the best-scoring nodes other than the call, best first. TSV and text
output list none, so --top-n with them is refused rather than ignored (M6).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap import Classifier, Phylotree
from evehap.adapters.hsd import HSDAdapter
from evehap.cli import main
from evehap.core.reported import DEFAULT_TOP_N
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

DATA = Path(__file__).parents[1] / "evehap" / "data"
TREE = DATA / "phylotree" / "tree-rcrs.xml"
WEIGHTS = DATA / "phylotree" / "weights-rcrs.txt"


@pytest.fixture
def hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "T2b"))])


def _alternatives(hsd: Path, *options: str) -> list:
    args = ["classify", str(hsd), "-q", "--output-format", "json", *options]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    (row,) = json.loads(result.stdout)
    alternatives: list = row["alternative_haplogroups"]
    return alternatives


@pytest.mark.parametrize("count", [1, 2, 10])
def test_top_n_is_the_number_of_alternatives_listed(hsd: Path, count: int) -> None:
    assert len(_alternatives(hsd, "--top-n", str(count))) == count


def test_without_top_n_four_alternatives_are_listed(hsd: Path) -> None:
    assert len(_alternatives(hsd)) == DEFAULT_TOP_N


def test_the_default_is_four() -> None:
    assert DEFAULT_TOP_N == 4


def test_a_longer_list_begins_with_the_shorter_one(hsd: Path) -> None:
    assert _alternatives(hsd, "--top-n", "10")[:2] == _alternatives(hsd, "--top-n", "2")


def test_the_call_is_not_among_its_alternatives(hsd: Path) -> None:
    result = CliRunner().invoke(
        main, ["classify", str(hsd), "-q", "--output-format", "json", "--top-n", "10"]
    )
    assert result.exit_code == 0, result.output
    (row,) = json.loads(result.stdout)
    assert row["haplogroup"] not in [name for name, _ in row["alternative_haplogroups"]]


@pytest.mark.parametrize("output_format", ["tsv", "text"])
def test_top_n_without_json_output_exits_2(hsd: Path, output_format: str) -> None:
    args = ["classify", str(hsd), "-q", "--output-format", output_format, "--top-n", "3"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 2


def test_top_n_without_json_output_says_to_ask_for_json(hsd: Path) -> None:
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q", "--top-n", "3"])
    assert "--output-format json" in result.stderr


def test_the_classifier_lists_top_n_alternatives(hsd: Path) -> None:
    phylotree = Phylotree.load(str(TREE), str(WEIGHTS))
    classifier = Classifier(phylotree, weights_path=str(WEIGHTS), top_n=7)
    result = classifier.classify(HSDAdapter().extract_profile(str(hsd)))
    assert len(result.alternative_haplogroups) == 7


def test_the_classifier_refuses_top_n_below_1() -> None:
    phylotree = Phylotree.load(str(TREE), str(WEIGHTS))
    with pytest.raises(ValueError, match="top_n must be at least 1, got 0"):
        Classifier(phylotree, top_n=0)
