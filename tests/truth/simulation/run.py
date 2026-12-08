"""Classify simulated samples through ``evehap classify`` and score each call.

One CLI run per batch of samples (one tree, read with or without ``--damage-filter``), so the
tree is loaded once per batch. The TSV is
read by column name, and only ``input``, ``haplogroup``, ``quality`` and ``status``, so the
simulation runs unchanged on older eveHap versions (it was run on 9469cc7 to show the fast tier
fails there).
"""

from __future__ import annotations

import csv
import io
import tempfile
from collections.abc import Callable, Iterable, Iterator, Sequence
from dataclasses import asdict, dataclass
from multiprocessing import Pool
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from tests.truth.outcome import score_call
from tests.truth.simulation.grid import bam_cell
from tests.truth.simulation.inputs import sample_id, write_input

#: Nodes per CLI run in the full tier: large enough to amortise loading the tree
BATCH_SIZE = 50


@dataclass(frozen=True)
class SimRow:
    """One simulated sample: where it came from, what eveHap called, how that scores."""

    tree: str
    cell: str
    node: str
    call: str
    quality: str
    outcome: str


@dataclass(frozen=True)
class Batch:
    """Samples classified in one CLI run: (cell, node) pairs of one tree whose cells agree
    on ``--damage-filter``."""

    tree: str
    samples: tuple[tuple[str, str], ...]

    @property
    def damage_filter(self) -> bool:
        flags = {needs_damage_filter(cell) for cell, _ in self.samples}
        if len(flags) > 1:
            raise ValueError("a batch mixes cells read with and without --damage-filter")
        return flags.pop() if flags else False


def needs_damage_filter(cell: str) -> bool:
    return cell.startswith("d_") and bam_cell(cell).damage_filter


def _cli_rows(inputs: Sequence[Path], tree_type: str, damage_filter: bool) -> dict[str, dict]:
    args = ["classify", *map(str, inputs), "--tree-type", tree_type, "-q", "--output-format", "tsv"]
    if damage_filter:
        args.append("--damage-filter")
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    lines = [line for line in result.stdout.splitlines() if line]
    return {
        Path(r["input"]).name: r
        for r in csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t")
    }


def run_batch(batch: Batch, directory: Path) -> list[SimRow]:
    """Write the batch's inputs into ``directory``, classify them in one CLI run, score them."""
    written = {}
    for i, (cell, node) in enumerate(batch.samples):
        path, hap = write_input(directory, sample_id(i), batch.tree, cell, node)
        written[path.name] = (cell, node, hap)
    rows = _cli_rows([directory / name for name in written], batch.tree, batch.damage_filter)
    out = []
    for name, (cell, node, hap) in written.items():
        row = rows.get(name)
        if row is None or row.get("status", "ok") == "error":
            call, quality, outcome = "ERROR", "", "error"
        else:
            call, quality = row["haplogroup"], row["quality"]
            outcome = score_call(batch.tree, node, call, hap).value
        out.append(SimRow(batch.tree, cell, node, call, quality, outcome))
    return out


def _run_in_tempdir(batch: Batch) -> list[SimRow]:
    with tempfile.TemporaryDirectory(prefix="evehap-sim-") as directory:
        return run_batch(batch, Path(directory))


def batches(
    trees: Iterable[str],
    cells: Sequence[str],
    nodes_of: Callable[[str], Sequence[str]],
    size: int = BATCH_SIZE,
) -> list[Batch]:
    """Every (tree, cell, node) in batches of at most ``size`` samples, cell by cell, the
    ``--damage-filter`` cells apart; ``nodes_of(tree)`` names a tree's nodes."""
    out = []
    for tree in trees:
        for flag in (False, True):
            samples = [
                (cell, node)
                for cell in cells
                if needs_damage_filter(cell) == flag
                for node in nodes_of(tree)
            ]
            for start in range(0, len(samples), size):
                out.append(Batch(tree, tuple(samples[start : start + size])))
    return out


def simulate(work: Sequence[Batch], workers: int = 1) -> Iterator[SimRow]:
    """Rows of every batch, in order, on ``workers`` processes."""
    if workers <= 1:
        for batch in work:
            yield from _run_in_tempdir(batch)
        return
    with Pool(workers) as pool:
        for rows in pool.imap(_run_in_tempdir, work):
            yield from rows


def row_dict(row: SimRow) -> dict:
    return asdict(row)
