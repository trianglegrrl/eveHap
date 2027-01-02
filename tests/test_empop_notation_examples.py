"""SWGDAM's 36 nomenclature examples, as sequences and as HSD lines (TASKS.md B23, gap 6).

Each example's published phylogenetic alignment is built into a sequence by hand
(``spelled``, no eveHap code) on three backgrounds, and written as an HSD line; both go
through ``evehap classify``. Three expectations, one test each, so that none can turn green
alone:

- the sequence's row lists the published variants: ``found_mutations`` and
  ``extra_mutations`` together are the background's tokens and the example's (SWGDAM's
  supplement; the tree's motif), less the length variants Haplogrep's tree file names under
  ``hotspots`` (the bundled ``tree-rcrs.yaml``, Haplogrep 3's own), which no row lists;
- the line's row lists them too;
- the sequence and the line, one sample, get one call. This one compares eveHap with
  itself, which is why the two above stand beside it: the call cannot be made equal by
  reading both wrongly.

What fails today is a strict ``xfail`` (``TODAY``), TASKS.md B23 gap 6.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

import evehap
from evehap.cli import main
from tests.empop_notation_examples import BACKGROUNDS, EXAMPLES, TODAY, plain, published
from tests.empop_notation_forms import WHOLE, spelled
from tests.truth.writers import write_fasta

DATA = Path(evehap.__file__).parent / "data"
CASES = [f"{background}:{example}" for background in BACKGROUNDS for example in EXAMPLES]


def _case(case: str, expectation: str) -> Any:
    fails = expectation in TODAY.get(case, "").split()
    marks = (pytest.mark.xfail(strict=True, reason="TASKS.md B23 gap 6"),) if fails else ()
    return pytest.param(case, id=case, marks=marks)


def _published(case: str) -> list[str]:
    background, example = case.split(":")
    return published(background, int(example))


def _hotspots() -> set[str]:
    """The polys Haplogrep 3 leaves out of every sample, from its own tree file."""
    text = (DATA / "phylotree" / "tree-rcrs.yaml").read_text(encoding="utf-8")
    found = re.search(r"^hotspots:\n((?:\s+- .+\n)+)", text, re.M)
    assert found is not None
    return {line.split("- ", 1)[1].strip().strip("\"'") for line in found[1].splitlines()}


def _listed(case: str) -> list[str]:
    """The published variants in the spelling of eveHap's lists (the bases of an insertion
    on one token), less the hotspots."""
    inserted: dict[int, dict[int, str]] = {}
    tokens = []
    for token in _published(case):
        if "." in token:
            position, rest = token.split(".")
            inserted.setdefault(int(position), {})[int(rest[:-1])] = rest[-1]
        else:
            tokens.append(token)
    for anchor, copies in inserted.items():
        tokens.append(f"{anchor}.1" + "".join(copies[index] for index in sorted(copies)))
    return sorted(set(tokens) - _hotspots())


def _rows(path: Path) -> dict[str, dict[str, Any]]:
    out = path.with_suffix(path.suffix + ".json")
    result = CliRunner().invoke(main, ["classify", str(path), "--json-output", str(out), "-q"])
    assert result.exit_code == 0, result.output
    rows = json.loads(out.read_text(encoding="utf-8"))
    return {row["sample_id"]: row for row in rows}


@pytest.fixture(scope="module")
def fasta_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    directory = tmp_path_factory.mktemp("empop_examples_fasta")
    records = [(case, spelled(" ".join(_published(case)))) for case in CASES]
    return _rows(write_fasta(directory / "examples.fasta", records))


@pytest.fixture(scope="module")
def hsd_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    path = tmp_path_factory.mktemp("empop_examples_hsd") / "examples.hsd"
    lines = [f"{case}\t{WHOLE}\t?\t" + "\t".join(_published(case)) for case in CASES]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return _rows(path)


def _variants(row: dict[str, Any]) -> list[str]:
    return sorted(row["found_mutations"] + row["extra_mutations"])


@pytest.mark.parametrize("case", [_case(case, "fasta") for case in CASES])
def test_the_sequence_lists_the_published_variants(
    case: str, fasta_rows: dict[str, dict[str, Any]]
) -> None:
    assert _variants(fasta_rows[case]) == _listed(case)


@pytest.mark.parametrize("case", [_case(case, "hsd") for case in CASES])
def test_the_line_lists_the_published_variants(
    case: str, hsd_rows: dict[str, dict[str, Any]]
) -> None:
    assert _variants(hsd_rows[case]) == _listed(case)


#: Left out of the call test: on the bare rCRS the variants of these two examples have no
#: weight in the tree, so the call is the same under every planted fault and proves nothing
CALL_CANNOT_TELL = {"rCRS:19", "rCRS:33"}


@pytest.mark.parametrize(
    "case", [_case(case, "call") for case in CASES if case not in CALL_CANNOT_TELL]
)
def test_the_sequence_and_the_line_get_one_call(
    case: str, fasta_rows: dict[str, dict[str, Any]], hsd_rows: dict[str, dict[str, Any]]
) -> None:
    assert fasta_rows[case]["haplogroup"] == hsd_rows[case]["haplogroup"]


@pytest.mark.parametrize("example", sorted(EXAMPLES))
def test_the_alignment_spells_the_sample_the_supplement_prints(example: int) -> None:
    """The check on the table: the alignment, built into the rCRS by hand, has the printed
    bases of the sample from the printed first position."""
    first, sample, alignment = EXAMPLES[example]
    built = spelled(" ".join(plain(alignment)))
    assert built[first - 1 : first - 1 + len(sample)] == sample
