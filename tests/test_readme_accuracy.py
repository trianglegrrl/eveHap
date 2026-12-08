"""The README's "Expected accuracy" figures are the committed results' (TASKS.md D6): the
simulation tables are tests/truth/simulation/results/table.txt's, and each real-data row
is its validation/results JSON file's summary."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
README = (ROOT / "README.md").read_text()
SIMULATION = README[README.index("### Simulation\n") : README.index("### Real data\n")]
REAL_DATA = README[README.index("### Real data\n") : README.index("\n## Thresholds")]
TABLE = ROOT / "tests" / "truth" / "simulation" / "results" / "table.txt"
RESULTS = ROOT / "validation" / "results"

#: README simulation row -> table.txt summary rows it adds up, in the order the README
#: gives them (the two "The same, with --damage-filter" rows are told apart by order)
SIMULATION_ROWS = [
    ("0.1x", ["d 0.1x"]),
    ("0.5x", ["d 0.5x"]),
    ("1x", ["d   1x"]),
    ("2x", ["d   2x"]),
    ("5x", ["d   5x"]),
    ("No errors, no damage", ["d clean"]),
    ("0.5% sequencing error", ["d e05"]),
    ("2% sequencing error", ["d e2"]),
    ("Damage 10% at the first base, no filter", ["d dmg10"]),
    ("The same, with `--damage-filter`", ["d dmg10df"]),
    ("Damage 30% at the first base, no filter", ["d dmg30"]),
    ("The same, with `--damage-filter`", ["d dmg30df"]),
    (
        "FASTA, VCF, HSD, or BAM at 30x, complete and exact",
        ["a fasta", "a vcf", "a hsd", "a bam30"],
    ),
    ("One to three sites changed (5,600 samples)", ["b (perturbed)"]),
    ("50% of positions shown, at random", ["c n50"]),
    ("10% of positions shown", ["c n10"]),
    ("2% of positions shown", ["c n2"]),
    ("Coding region only", ["c coding"]),
    ("Consumer array positions only", ["c array"]),
    ("HVS-I and HVS-II", ["c hvs12"]),
    ("HVS-I only", ["c hvs1"]),
]


def _table_counts() -> dict[str, dict[str, int]]:
    """table.txt's summary rows: n, exact, ancestor, NA and wrong counts by row name."""
    counts = {}
    for line in TABLE.read_text().splitlines():
        match = re.match(r"^([a-z].*?)\s+((?:\d+\s+){7}\d+)$", line)
        if match:
            n, exact, ancestor, no_call, wrong = map(int, match.group(2).split()[:5])
            counts[match.group(1)] = {
                "n": n,
                "exact": exact,
                "ancestor": ancestor,
                "na": no_call,
                "wrong": wrong,
            }
    return counts


def _simulation_rows() -> list[tuple[str, list[str]]]:
    """The simulation tables' rows: first cell, then Exact, Less specific, Wrong, NA."""
    rows = []
    for line in SIMULATION.splitlines():
        cells = [cell.strip() for cell in line.strip("|").split("|")]
        if line.startswith("| ") and len(cells) == 5 and cells[1].endswith("%"):
            rows.append((cells[0], cells[1:]))
    return rows


def _agrees(shown: str, count: int, n: int) -> bool:
    """Whether ``shown`` ("68.5%", "0.26%", "100%") is count / n to its decimals."""
    decimals = len(shown.rstrip("%").partition(".")[2])
    tolerance = 0.5 * 10.0**-decimals + 1e-9
    return abs(float(shown.rstrip("%")) - 100 * count / n) <= tolerance


def test_the_simulation_tables_have_the_rows_named_here() -> None:
    assert [name for name, _ in _simulation_rows()] == [name for name, _ in SIMULATION_ROWS]


@pytest.mark.parametrize("index", range(len(SIMULATION_ROWS)))
def test_a_simulation_row_is_table_txts(index: int) -> None:
    name, sources = SIMULATION_ROWS[index]
    _, shown = _simulation_rows()[index]
    table = _table_counts()
    total = {key: sum(table[source][key] for source in sources) for key in table[sources[0]]}
    for cell, key in zip(shown, ("exact", "ancestor", "wrong", "na"), strict=True):
        assert _agrees(cell, total[key], total["n"]), (name, key, cell, total)


#: The real-data table's outcome columns, and the summary outcome each is
OUTCOMES = ("exact", "ancestor", "descendant", "other", "no_call")
CELL = re.compile(r"^(\d+) \((\d+\.\d)%, (\d+\.\d)–(\d+\.\d)\)$")


def _real_data_rows() -> list[list[str]]:
    """The real-data table's rows, cells stripped; the header and rule left out."""
    rows = []
    for line in REAL_DATA.splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if line.startswith("| ") and cells[-1].startswith("`") and cells[-1].endswith(".json`"):
            rows.append(cells)
    return rows


def test_the_real_data_table_covers_every_data_set() -> None:
    files = {row[-1].strip("`").split("/")[0] for row in _real_data_rows()}
    assert files == {"1kg-phase3", "1kg-nygc", "hgdp", "aadr"}


@pytest.mark.parametrize("row", _real_data_rows(), ids=lambda row: row[-1].strip("`"))
def test_a_real_data_row_is_its_results_file(row: list[str]) -> None:
    summary = json.loads((RESULTS / row[-1].strip("`")).read_text())["summary"]
    assert int(row[-7]) == summary["n"]
    for cell, outcome in zip(row[-6:-1], OUTCOMES, strict=True):
        match = CELL.match(cell)
        assert match, cell
        result = summary["outcomes"][outcome]
        low, high = (100 * bound for bound in result["wilson_95"])
        count, rate, *interval = match.groups()
        assert int(count) == result["count"], (outcome, cell)
        assert float(rate) == round(100 * result["rate"], 1), (outcome, cell)
        assert [float(x) for x in interval] == [round(low, 1), round(high, 1)], (outcome, cell)
