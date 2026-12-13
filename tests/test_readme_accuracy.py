"""The "Expected accuracy" figures (docs/accuracy.md, moved from the README in TASKS.md D7)
are the committed results' (TASKS.md D6): the simulation tables are
tests/truth/simulation/results/table.txt's, and each real-data row is its validation/results
JSON file's summary. The README's short table gives figures from docs/accuracy.md."""

from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
ACCURACY = (ROOT / "docs" / "accuracy.md").read_text()
SIMULATION = ACCURACY[ACCURACY.index("## Simulation\n") : ACCURACY.index("## Real data\n")]
REAL_DATA = ACCURACY[ACCURACY.index("## Real data\n") :]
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
    ("No errors, no damage, at 10x and 20x", ["deep clean"]),
    ("Damage 30% at the first base, at 10x and 20x, no filter", ["deep dmg30"]),
    ("The same, with `--damage-filter`", ["deep dmg30df"]),
    ("Long-tail damage, at 10x and 20x, no filter", ["deep dmgtail"]),
    ("The same, with `--damage-filter`", ["deep dmgtaildf"]),
    ("15% of the reads from a sister haplogroup, at 20x, no filter", ["deep mix15"]),
    ("The same, with `--damage-filter`", ["deep mix15df"]),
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


#: Warnings that say a row rests on little data
THIN = {"LOW_DEPTH", "LOW_COVERAGE"}


def _aadr_by_kind() -> dict[str, list[dict]]:
    """bam.rcrs.json's rows (default options) by the library kind expected.tsv gives."""
    aadr = RESULTS / "aadr"
    lines = (aadr / "expected.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    kinds = {
        row[header.index("SampleID")]: row[header.index("LibraryKind")]
        for row in (line.split("\t") for line in lines[1:])
    }
    by_kind: dict[str, list[dict]] = {}
    for row in json.loads((aadr / "bam.rcrs.json").read_text())["samples"]:
        by_kind.setdefault(kinds[row["sample_id"]], []).append(row)
    return by_kind


def _exact(rows: list[dict]) -> str:
    """``k of n``: exact calls among the rows whose AADR name the tree holds."""
    scored = [row for row in rows if row["outcome"] != "expected_not_in_tree"]
    return f"{sum(row['outcome'] == 'exact' for row in scored)} of {len(scored)}"


def test_the_aadr_library_figures_are_the_results_files() -> None:
    """The AADR bullet's per-library figures, recomputed from bam.rcrs.json and
    expected.tsv (TASKS.md D6 review)."""
    by_kind = _aadr_by_kind()
    order = ("ss", "ds.half", "ds.minus")
    thin = {k: sum(bool(THIN & set(r["warnings"])) for r in by_kind[k]) for k in order}
    rich = {k: [r for r in by_kind[k] if not THIN & set(r["warnings"])] for k in order}
    text = " ".join(REAL_DATA.split())
    for kind in order:
        assert f"{_exact(by_kind[kind])} {kind}" in text, kind
        assert f"{thin[kind]} of {len(by_kind[kind])} {kind}" in text, kind
        assert f"{_exact(rich[kind])} {kind}" in text, kind
    low_depth = sum("LOW_DEPTH" in r["warnings"] for rows in by_kind.values() for r in rows)
    assert f"{low_depth} of the 100 warn `LOW_DEPTH`" in text
    assert "Every ss individual has a UDG-treated library (AADR's `ss.USER`)" in text
    assert all("ss.USER" in library for library in _aadr_column("LibraryType", "ss"))


def _aadr_column(column: str, kind: str) -> list[str]:
    """expected.tsv's ``column`` for the individuals of library ``kind``."""
    lines = (RESULTS / "aadr" / "expected.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:]]
    return [row[header.index(column)] for row in rows if row[header.index("LibraryKind")] == kind]


def test_the_aadr_bullet_counts_the_individuals_with_mixed_libraries() -> None:
    """An individual is grouped by any ss library, else any minus, else any half
    (aadr_select.py ``kind``), so some groups hold individuals with other libraries too."""
    text = " ".join(REAL_DATA.split())
    minus = _aadr_column("LibraryType", "ds.minus")
    ss = _aadr_column("LibraryType", "ss")
    assert f"{sum('half' in t for t in minus)} of the {len(minus)} ds.minus" in text
    assert f"{sum('ds.' in t for t in ss)} of the {len(ss)} ss" in text
    assert "individuals listed with an ss library, else with a ds.minus one, else ds.half" in text


#: A results file the README leaves out of its table, and the words it says why with
LEFT_OUT = {"1kg-phase3/vcf.rsrs.json": "The VCF on the rsrs tree is left out"}
#: Results directories that hold no calls: timings (TASKS.md R1)
NOT_ACCURACY = {"benchmark"}


def test_the_real_data_table_has_a_row_for_every_results_file() -> None:
    files = {row[-1].strip("`") for row in _real_data_rows()}
    committed = {
        str(path.relative_to(RESULTS))
        for path in RESULTS.glob("*/*.json")
        if path.parent.name not in NOT_ACCURACY
    }
    assert files == committed - set(LEFT_OUT)
    for name, reason in LEFT_OUT.items():
        assert name in REAL_DATA, name
        assert reason in REAL_DATA, name


@pytest.mark.parametrize("row", _real_data_rows(), ids=lambda row: row[-1].strip("`"))
def test_a_real_data_rows_tree_is_the_tree_its_file_was_run_with(row: list[str]) -> None:
    provenance = json.loads((RESULTS / row[-1].strip("`")).read_text())["provenance"]
    assert Path(provenance["tree"]["path"]).name == f"tree-{row[2]}.xml"


def _haplogrep3(path: Path) -> dict[str, str]:
    """A Haplogrep 3 output's call by sample."""
    lines = [line.replace('"', "").split("\t") for line in path.read_text().splitlines()]
    column = lines[0].index("Haplogroup")
    return {line[0]: line[column] for line in lines[1:]}


def test_the_key_real_data_counts_in_the_text_are_the_results_files() -> None:
    text = " ".join(REAL_DATA.split())
    phase3 = RESULTS / "1kg-phase3"
    differ = [
        line.split("\t")[0] for line in (phase3 / "vcf-vs-fasta.tsv").read_text().splitlines()[1:]
    ]
    assert (
        f"differ for {differ.count('rcrs')} of 2534 people on rcrs ({differ.count('rsrs')} on rsrs)"
        in text
    )
    assert f"agree for {2534 - differ.count('rsrs')}" in text
    vcf, fasta = (_haplogrep3(phase3 / f"haplogrep3.{kind}.rsrs.txt") for kind in ("vcf", "fasta"))
    mrca = sum(call == "mtMRCA" for call in vcf.values())
    same = sum(fasta.get(sample) == call for sample, call in vcf.items())
    assert (
        f"calls `mtMRCA` for {mrca} of 2534 people and agrees with its own FASTA call for {same}"
        in text
    )
    vcf, fasta = (_haplogrep3(phase3 / f"haplogrep3.{kind}.rcrs.txt") for kind in ("vcf", "fasta"))
    assert f"Haplogrep 3's differ for {sum(fasta[s] != c for s, c in vcf.items())}" in text
    for data_set, name in (
        ("1kg-nygc", "bam.rcrs.vs-haplogrep3-fasta.json"),
        ("hgdp", "bam.rcrs.vs-haplogrep3-vcf.json"),
    ):
        samples = json.loads((RESULTS / data_set / name).read_text())["samples"]
        mixed = sum("HETEROPLASMY" in row["warnings"] for row in samples)
        assert f"{mixed} of {len(samples)} rows warn `HETEROPLASMY`" in text, data_set


def _relations(tree: str) -> dict[str, int]:
    """How eveHap's VCF call stands to its FASTA call for each person in
    vcf-vs-fasta.tsv on ``tree``, by the bundled tree's nesting (rooted at its top
    node): counts of ``less``, ``more`` and ``other``."""
    root = ET.parse(ROOT / "evehap" / "data" / "phylotree" / f"tree-{tree}.xml").getroot()
    # eveHap strips a name's surrounding spaces ("G2a1+16189T! " in tree-rsrs.xml)
    parent = {
        child.get("name", "").strip(): node.get("name", "").strip()
        for node in root.iter("haplogroup")
        for child in node.findall("haplogroup")
    }

    def ancestors(name: str | None) -> list[str | None]:
        found: list[str | None] = []
        while name in parent:
            name = parent[name]
            found.append(name)
        return found

    counts = {"less": 0, "more": 0, "other": 0}
    lines = (RESULTS / "1kg-phase3" / "vcf-vs-fasta.tsv").read_text().splitlines()[1:]
    for row_tree, _, fasta, vcf, *_ in (line.split("\t") for line in lines):
        if row_tree == tree:
            kind = (
                "less"
                if vcf in ancestors(fasta)
                else "more" if fasta in ancestors(vcf) else "other"
            )
            counts[kind] += 1
    return counts


def test_the_vcf_and_fasta_differences_are_described_as_the_tree_has_them() -> None:
    """1kg-phase3/README.md said all 7 were less specific; one is more specific."""
    rcrs, rsrs = _relations("rcrs"), _relations("rsrs")
    assert f"{rcrs['less']} of the {sum(rcrs.values())} VCF calls on rcrs are less specific" in (
        " ".join(REAL_DATA.split())
    )
    phase3 = " ".join((RESULTS / "1kg-phase3" / "README.md").read_text().split())
    assert (
        f"Of the {sum(rcrs.values())} on rcrs, {rcrs['less']} VCF calls are less specific" in phase3
    )
    assert f"and {rcrs['more']} is more specific" in phase3
    assert f"On rsrs, {rsrs['less']} are less specific and {rsrs['more']} more specific" in phase3


def test_no_vcf_and_fasta_difference_on_rsrs_is_another_lineage() -> None:
    """G2a1+16189T! lies on G2a1c2's path once its name is read as eveHap reads it."""
    assert _relations("rsrs")["other"] == 0


def test_the_hgdp_readme_counts_heteroplasmy_as_the_results_file() -> None:
    samples = json.loads((RESULTS / "hgdp" / "bam.rcrs.vs-haplogrep3-vcf.json").read_text())[
        "samples"
    ]
    mixed = sum("HETEROPLASMY" in row["warnings"] for row in samples)
    hgdp = " ".join((RESULTS / "hgdp" / "README.md").read_text().split())
    assert f"{mixed} of {len(samples)} rows warn `HETEROPLASMY`" in hgdp


README = (ROOT / "README.md").read_text()
#: The README's short table: each row's first cell, and the row of docs/accuracy.md it
#: takes its figures from (a simulation row's name, or a real-data row's results file)
README_ROWS = {
    "Simulated BAM, 1x": "1x",
    "Simulated BAM, 5x": "5x",
    "Simulated, HVS-I only": "HVS-I only",
    "1000 Genomes FASTA, 2,534 people": "1kg-phase3/fasta.rcrs.json",
    "HGDP BAM, 828 people": "hgdp/bam.rcrs.vs-haplogrep3-vcf.json",
    "AADR, 97 ancient people": "aadr/bam.rcrs.json",
}


def _readme_rows() -> dict[str, list[str]]:
    """The README's "How much to trust it" table: first cell -> Same call, Ancestor of it,
    Wrong or other lineage."""
    start = README.index("## How much to trust it\n")
    section = README[start : README.index("\n## ", start + 1)]
    rows = {}
    for line in section.splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if line.startswith("| ") and cells[-1].endswith("%"):
            rows[cells[0]] = cells[2:]
    return rows


def _accuracy_figures(source: str) -> tuple[list[str], int | None]:
    """docs/accuracy.md's exact, ancestor and wrong-or-other-lineage shares for a row, and
    its n for a real-data row."""
    if source.endswith(".json"):
        (row,) = [r for r in _real_data_rows() if r[-1].strip("`") == source]
        cells = [CELL.match(row[i]) for i in (-6, -5, -3)]
        return [f"{cell.group(2)}%" for cell in cells if cell], int(row[-7])
    shown = dict(_simulation_rows())[source]
    return [shown[0], shown[1], shown[2]], None


def test_the_readme_table_has_the_rows_named_here() -> None:
    assert list(_readme_rows()) == list(README_ROWS)


@pytest.mark.parametrize("name", README_ROWS)
def test_a_readme_row_gives_the_figures_of_docs_accuracy(name: str) -> None:
    shares, n = _accuracy_figures(README_ROWS[name])
    assert _readme_rows()[name] == shares
    if n is not None:
        assert f"{n:,} " in name


def _readme_compared_with() -> dict[str, str]:
    """The README trust table's "Compared with" cell for each row."""
    start = README.index("## How much to trust it\n")
    section = README[start : README.index("\n## ", start + 1)]
    cells = [
        [c.strip() for c in line.strip().strip("|").split("|")] for line in section.splitlines()
    ]
    return {row[0]: row[1] for row in cells if len(row) == 5 and row[-1].endswith("%")}


@pytest.mark.parametrize("name", README_ROWS)
def test_a_readme_row_names_what_docs_accuracy_compared_with(name: str) -> None:
    """A simulated row is compared with the truth; a real-data row with its docs/accuracy.md
    row's "Compared with" cell up to the first comma (Haplogrep 3, AADR's listed haplogroup)."""
    source = README_ROWS[name]
    if source.endswith(".json"):
        (row,) = [r for r in _real_data_rows() if r[-1].strip("`") == source]
        assert row[3].split(",")[0] == _readme_compared_with()[name]
    else:
        assert _readme_compared_with()[name] == "the truth"
