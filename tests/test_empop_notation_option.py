"""``--notation phylotree|empop`` for HSD input (TASKS.md B23, step 10; owner, R-292).

Each row is a token on the motif of a node of the
bundled rCRS tree whose own branch is the token's firm reading, so the two conventions give
different output:

- ``phylotree``: the PhyloTree and Haplogrep reading. Expected calls are Haplogrep 3.3.2's own
  (tree phylotree-fu-rcrs@1.3, each line run on 2027-01-01): it reads a token whatever its
  case, and ``d`` and ``D`` as a deletion.
- ``empop``: the ISFG and EMPOP reading (Parson et al. 2014, section 3.2; EMPOP's manual,
  "Mitotype"): lower case is a mixture that includes a deletion, ``D`` is A, G or T, ``d``
  that mixture or a deletion. None is one known base, so the position is not covered and the
  sample stays the node of its motif.

The rules with no option (R-284 to R-286) are tested in ``tests/test_empop_notation.py``. The
controls below pass today: they show, with no option, that the node and the node of the firm
reading are what the rows say.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.empop_notation_forms import COVERED, GENOME, TWO_BASES, WHOLE, motif, spelled
from tests.truth.writers import write_fasta

MODES = ("phylotree", "empop")


@dataclass(frozen=True)
class Token:
    """``written`` on the motif of ``node``. ``firm`` is the token read as one known state
    and ``firm_node`` the node of the motif with it; ``phylotree`` is Haplogrep 3.3.2's call
    of the line and ``phylotree_unknown`` the positions that reading leaves uncovered.
    ``empop_unknown`` is the positions EMPOP's reading leaves uncovered: one, but none for
    an inserted base, whose anchor stays observed."""

    node: str
    written: str
    firm: str
    firm_node: str
    phylotree: str
    phylotree_unknown: int = 0
    empop_unknown: int = 1

    @property
    def id(self) -> str:
        return f"{self.node}:{self.written}"


TOKENS = [
    # a lower-case transversion (C to A): H1am is H1 with 4763A and nothing else
    Token("H1", "4763a", "4763A", "H1am", "H1am"),
    # a lower-case transition: H1 is H with 3010A, H+152 is H with 152C
    Token("H", "3010a", "3010A", "H1", "H1"),
    Token("H", "152c", "152C", "H+152", "H+152"),
    # a lower-case inserted base: H40a is H40 with 5752.1A
    # the insertion is unknown; its anchor stays observed, as for `5752.1N` today
    Token("H40", "5752.1a", "5752.1A", "H40a", "H40a", empop_unknown=0),
    # the rCRS base in lower case: Haplogrep reads the base (H2a5b, 249 covered)
    Token("H2a5b", "249a", "", "H2a5b", "H2a5b"),
    # `D` and `d`: H2a5b1 is H2a5b with 249d
    Token("H2a5b", "249D", "249d", "H2a5b1", "H2a5b1"),
    Token("H2a5b", "249d", "249d", "H2a5b1", "H2a5b1"),
    # R-293: a base and a deletion at one position. Kept both by default and under
    # `phylotree` (Haplogrep 3.3.2: `H+152` in either order); under `empop` the pair is the
    # mixture it spells, unclear and unscored, as `152c` is
    Token("H", "152C 152d", "152C", "H+152", "H+152"),
    Token("H", "152d 152C", "152C", "H+152", "H+152"),
]
BY_ID = {token.id: token for token in TOKENS}


def _classify(path: Path, out: Path, *options: str) -> tuple[list[dict[str, Any]], str]:
    result = CliRunner().invoke(main, ["classify", str(path), "--json-output", str(out), *options])
    assert result.exit_code == 0, result.output
    return json.loads(out.read_text(encoding="utf-8")), result.output


def _hsd(directory: Path, lines: dict[str, str]) -> Path:
    path = directory / "tokens.hsd"
    path.write_text(
        "".join(f"{key}\t{WHOLE}\t?\t{line}\n" for key, line in lines.items()), encoding="utf-8"
    )
    return path


@pytest.fixture(scope="module")
def token_file(tmp_path_factory: pytest.TempPathFactory) -> Path:
    directory = tmp_path_factory.mktemp("empop_option")
    return _hsd(directory, {t.id: f"{motif(t.node)} {t.written}" for t in TOKENS})


@pytest.fixture(scope="module")
def controls(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """With no option and no token in question: each node's motif, and the motif with the
    firm reading."""
    directory = tmp_path_factory.mktemp("empop_option_controls")
    lines = {f"node {t.id}": motif(t.node) for t in TOKENS}
    lines |= {f"firm {t.id}": f"{motif(t.node)} {t.firm}".strip() for t in TOKENS}
    rows, _ = _classify(_hsd(directory, lines), directory / "controls.json", "-q")
    return {row["sample_id"]: row for row in rows}


@pytest.fixture(scope="module")
def by_mode(token_file: Path) -> dict[str, dict[str, dict[str, Any]]]:
    """The CLI's rows for the token file under each value of ``--notation``."""
    found = {}
    for mode in MODES:
        rows, _ = _classify(token_file, token_file.with_suffix(f".{mode}.json"), "--notation", mode)
        found[mode] = {row["sample_id"]: row for row in rows}
    return found


TOKEN_IDS = [token.id for token in TOKENS]


@pytest.mark.parametrize("token_id", TOKEN_IDS)
def test_the_motif_alone_is_its_node(token_id: str, controls: dict[str, Any]) -> None:
    assert controls[f"node {token_id}"]["haplogroup"] == BY_ID[token_id].node


@pytest.mark.parametrize("token_id", [t.id for t in TOKENS if t.firm])
def test_the_firm_reading_is_the_firm_node(token_id: str, controls: dict[str, Any]) -> None:
    assert controls[f"firm {token_id}"]["haplogroup"] == BY_ID[token_id].firm_node


@pytest.mark.parametrize("token_id", TOKEN_IDS)
def test_phylotree_notation_calls_as_haplogrep_does(token_id: str, by_mode: dict[str, Any]) -> None:
    assert by_mode["phylotree"][token_id]["haplogroup"] == BY_ID[token_id].phylotree


@pytest.mark.parametrize("token_id", TOKEN_IDS)
def test_phylotree_notation_covers_the_position(token_id: str, by_mode: dict[str, Any]) -> None:
    covered = round((COVERED - BY_ID[token_id].phylotree_unknown) / GENOME, 5)
    assert by_mode["phylotree"][token_id]["coverage_fraction"] == covered


#: The lines with two tokens at one position: a contradiction in either convention
PAIRS = [token.id for token in TOKENS if " " in token.written]


@pytest.mark.parametrize("token_id", [t for t in TOKEN_IDS if t not in PAIRS])
def test_phylotree_notation_gives_no_warning(token_id: str, by_mode: dict[str, Any]) -> None:
    """R-292: "no convention warning"."""
    assert by_mode["phylotree"][token_id]["warnings"] == []


@pytest.mark.parametrize("token_id", PAIRS)
def test_phylotree_notation_warns_of_two_tokens(token_id: str, by_mode: dict[str, Any]) -> None:
    """R-293: kept both "by default and under `--notation phylotree`", with the warning of
    two bases at one position; the pair is not a matter of convention there."""
    assert by_mode["phylotree"][token_id]["warnings"] == [TWO_BASES]


@pytest.mark.parametrize("token_id", TOKEN_IDS)
def test_empop_notation_leaves_the_sample_its_node(token_id: str, by_mode: dict[str, Any]) -> None:
    assert by_mode["empop"][token_id]["haplogroup"] == BY_ID[token_id].node


@pytest.mark.parametrize("token_id", TOKEN_IDS)
def test_empop_notation_does_not_cover_the_position(token_id: str, by_mode: dict[str, Any]) -> None:
    covered = round((COVERED - BY_ID[token_id].empop_unknown) / GENOME, 5)
    assert by_mode["empop"][token_id]["coverage_fraction"] == covered


@pytest.mark.parametrize("token_id", [t.id for t in TOKENS if t.firm])
def test_empop_notation_scores_no_firm_variant(token_id: str, by_mode: dict[str, Any]) -> None:
    row = by_mode["empop"][token_id]
    assert BY_ID[token_id].firm not in row["found_mutations"] + row["extra_mutations"]


def test_empop_notation_reports_a_capital_d_as_a_g_or_t(by_mode: dict[str, Any]) -> None:
    """IUPAC's D (ISFG 3.2): a mixed site, as ``3010R`` is today."""
    sites = by_mode["empop"]["H2a5b:249D"]["mixed_site_list"]
    assert [(site["position"], "".join(site["alleles"])) for site in sites] == [(249, "AGT")]


@pytest.mark.parametrize("mode", MODES)
def test_the_options_column_names_the_notation(mode: str, by_mode: dict[str, Any]) -> None:
    row = by_mode[mode]["H1:4763a"]
    assert f"notation={mode}" in row["provenance"]["options"].split(";")


def test_the_warning_with_no_option_names_the_option(token_file: Path) -> None:
    """R-292: "Each warning now names the option that settles the reading"."""
    _, said = _classify(token_file, token_file.with_suffix(".said.json"))
    clause = "--notation phylotree or --notation empop reads the whole file one way."
    assert said.count(clause) == 2  # the lower-case sentence and the capital D's, once each


@pytest.fixture(scope="module")
def refused(tmp_path_factory: pytest.TempPathFactory) -> tuple[Any, Path]:
    """The run of ``--notation empop`` on a FASTA file, and where its rows would be."""
    directory = tmp_path_factory.mktemp("empop_refused")
    fasta = write_fasta(directory / "one.fasta", [("s", spelled(motif("H1")))])
    out = directory / "one.json"
    result = CliRunner().invoke(
        main, ["classify", str(fasta), "--json-output", str(out), "--notation", "empop"]
    )
    return result, out


def _said(refused: tuple[Any, Path]) -> str:
    """The usage error as one line, without click's box."""
    return " ".join(refused[0].output.replace("\u2502", " ").split())


def test_the_option_is_refused_for_an_input_that_is_not_hsd(refused: tuple[Any, Path]) -> None:
    """A usage error, as ``--include-filtered`` is refused for an input that is not a VCF."""
    assert refused[0].exit_code == 2


def test_the_refusal_says_what_the_option_is_for(refused: tuple[Any, Path]) -> None:
    assert "--notation says how an HSD file's polymorphisms are read;" in _said(refused)


def test_the_refusal_says_what_the_file_is_and_what_to_do(refused: tuple[Any, Path]) -> None:
    assert (
        "one.fasta is fasta, which is not written in either notation, so it would do "
        "nothing; leave --notation out"
    ) in _said(refused)


def test_a_refused_run_writes_no_row(refused: tuple[Any, Path]) -> None:
    assert not refused[1].exists()


def test_a_notation_that_is_neither_is_refused_by_the_command(token_file: Path) -> None:
    result = CliRunner().invoke(main, ["classify", str(token_file), "--notation", "isfg"])
    assert result.exit_code == 2


def test_no_option_is_not_recorded_in_the_options_column(token_file: Path) -> None:
    rows, _ = _classify(token_file, token_file.with_suffix(".none.json"), "-q")
    assert "notation" not in rows[0]["provenance"]["options"]
