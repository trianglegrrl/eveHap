"""Count simulated calls by cell and by table row, and read and write the committed results."""

from __future__ import annotations

import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

from evehap.core.weights import low_depth_weights_path
from evehap.resources import TREE_TYPES as BUNDLED_TREE_TYPES
from tests.truth.simulation.grid import ALL_CELLS, groups
from tests.truth.simulation.run import SimRow
from tests.truth.tree import TREE_TYPES

RESULTS_DIR = Path(__file__).resolve().parent / "results"
TABLE_PATH = RESULTS_DIR / "table.txt"
CALLS_PATH = RESULTS_DIR / "calls.tsv.gz"
#: Counted per cell and per row: outcomes, wrong calls labelled high, calls labelled high
#: and exact calls labelled high
FIELDS = ("exact", "ancestor", "NA", "wrong", "error", "wrong_high", "high", "exact_high")
_CALL_COLUMNS = ("tree", "cell", "node", "call", "quality", "outcome")


def count(rows: Iterable[SimRow]) -> Counter:
    counts: Counter = Counter()
    for row in rows:
        counts[row.outcome] += 1
        if row.quality == "high":
            counts["high"] += 1
            if row.outcome in ("wrong", "exact"):
                counts[f"{row.outcome}_high"] += 1
    return counts


def by_cell(rows: Iterable[SimRow]) -> dict[str, Counter]:
    """Counts per cell, both trees together."""
    split: dict[str, list[SimRow]] = defaultdict(list)
    for row in rows:
        split[row.cell].append(row)
    return {cell: count(cell_rows) for cell, cell_rows in split.items()}


def by_cell_and_tree(rows: Iterable[SimRow]) -> dict[tuple[str, str], Counter]:
    split: dict[tuple[str, str], list[SimRow]] = defaultdict(list)
    for row in rows:
        split[(row.cell, row.tree)].append(row)
    return {key: count(key_rows) for key, key_rows in split.items()}


def by_group(rows: Iterable[SimRow]) -> dict[str, Counter]:
    """Counts per row of the results table (``grid.groups``)."""
    split: dict[str, list[SimRow]] = defaultdict(list)
    for row in rows:
        for name in groups(row.cell):
            split[name].append(row)
    return {name: count(group_rows) for name, group_rows in split.items()}


def _group_order(names: Iterable[str]) -> list[str]:
    rest = sorted(n for n in names if n not in ("ALL", "BAM all"))
    return [n for n in ("ALL", "BAM all") if n in names] + rest


def render(rows: Sequence[SimRow], provenance: Mapping[str, str]) -> str:
    """The results file: provenance, the table by row, then by cell and tree."""
    lines = [f"# {key}: {value}" for key, value in provenance.items()]
    lines.append("")
    lines.append(
        f"{'row':16s} {'n':>6s} {'exact':>6s} {'anc':>6s} {'NA':>5s} {'wrong':>5s} {'w-hi':>4s} {'high':>6s} {'err':>3s}"
    )
    table = by_group(rows)
    for name in _group_order(table):
        c = table[name]
        n = sum(c[f] for f in ("exact", "ancestor", "NA", "wrong", "error"))
        lines.append(
            f"{name:16s} {n:6d} {c['exact']:6d} {c['ancestor']:6d} {c['NA']:5d} {c['wrong']:5d} "
            f"{c['wrong_high']:4d} {c['high']:6d} {c['error']:3d}"
        )
    lines.append("")
    lines.append(
        f"{'cell':20s} {'tree':5s} {'exact':>5s} {'anc':>4s} {'NA':>4s} {'wrong':>5s} {'w-hi':>4s} {'err':>3s}"
    )
    cells = by_cell_and_tree(rows)
    order = {cell: i for i, cell in enumerate(ALL_CELLS)}
    for cell, tree in sorted(cells, key=lambda k: (order.get(k[0], len(order)), k[0], k[1])):
        c = cells[(cell, tree)]
        lines.append(
            f"{cell:20s} {tree:5s} {c['exact']:5d} {c['ancestor']:4d} {c['NA']:4d} {c['wrong']:5d} "
            f"{c['wrong_high']:4d} {c['error']:3d}"
        )
    return "\n".join(lines) + "\n"


def write_calls(rows: Iterable[SimRow], path: Path) -> None:
    """Every call, sorted, as gzipped TSV (``mtime=0`` so the same calls give the same bytes)."""
    ordered = sorted(rows, key=lambda r: (r.tree, r.cell, r.node))
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as packed:
        text = "\t".join(_CALL_COLUMNS) + "\n"
        text += "".join("\t".join(getattr(r, c) for c in _CALL_COLUMNS) + "\n" for r in ordered)
        packed.write(text.encode())


def read_calls(path: Path = CALLS_PATH) -> list[SimRow]:
    with gzip.open(path, "rt", newline="") as handle:
        return [SimRow(**row) for row in csv.DictReader(handle, delimiter="\t")]


def data_checksums() -> dict[str, str]:
    """``sha256 <file>`` -> digest of each bundled tree and weights file the run read: for
    each tree its file, its own weights file and, where reads below the depth floor are
    scored with another (the ``rsrs`` tree, TASKS.md A44), that one too."""
    out = {}
    for tree in TREE_TYPES:
        weights = str(BUNDLED_TREE_TYPES[tree]["weights"])
        paths = [str(BUNDLED_TREE_TYPES[tree]["tree"]), weights, low_depth_weights_path(weights)]
        for path in filter(None, paths):
            out[f"sha256 {Path(path).name}"] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    return out


def read_provenance(path: Path = TABLE_PATH) -> dict[str, str]:
    """The ``# key: value`` header of a results table."""
    out = {}
    for line in path.read_text().splitlines():
        if not line.startswith("# "):
            break
        key, _, value = line[2:].partition(": ")
        out[key] = value
    return out
