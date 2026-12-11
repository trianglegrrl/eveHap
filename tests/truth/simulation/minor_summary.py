"""How often the minor-allele summary (TASKS.md H3) finds a second haplotype: the deep cells
(``grid.DEEP_CELLS``) and two cells outside the committed grid, ``far15`` and ``far15df``:
15% of the reads from a distant lineage (``far_node``), 50-base reads at 20x, read without
and with ``--damage-filter``.

    PYTHONPATH=. python -m tests.truth.simulation.minor_summary --workers 16

prints, per cell, the samples, how many ``minor_verdict`` calls ``second_haplotype``, and
where the minor haplogroup of those sits against the minor source: ``exact``, an ancestor on
the source's own side (``source_side``), an ancestor of both (``shared``), the sample's own
side (``sample_side``), or ``other``. 24 minutes on 16 workers of popmix-fast.
"""

from __future__ import annotations

import argparse
import json
import random
import sys
import tempfile
import warnings
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from tests.truth import bam_writer
from tests.truth.haplotype import all_haplotypes
from tests.truth.outcome import _spellings
from tests.truth.simulation.grid import DEEP_CELLS
from tests.truth.simulation.inputs import sample_id, write_input
from tests.truth.simulation.run import Batch, batches, needs_damage_filter
from tests.truth.simulation.samples import SEED, lineage, sample_nodes, sister
from tests.truth.tree import TREE_TYPES

FAR_CELLS = ("far15", "far15df")
#: Most ancestors a distant lineage shares with the sample (the root and the levels below)
MAX_SHARED_ANCESTORS = 3
FAR_FRACTION, FAR_DEPTH, FAR_READ_LENGTH = 0.15, 20.0, 50
BATCH = 50


def far_node(tree: str, node: str) -> str:
    """A resolved node sharing at most MAX_SHARED_ANCESTORS ancestors with ``node``; seeded."""
    rng = random.Random(f"{SEED}|{tree}|far|{node}")
    own = lineage(tree, node)
    names = sorted(n for n, h in all_haplotypes(tree).items() if h.is_resolved and n not in own)
    while True:
        other = rng.choice(names)
        if len(own & lineage(tree, other)) <= MAX_SHARED_ANCESTORS:
            return other


def minor_source(tree: str, cell: str, node: str) -> str | None:
    if cell.startswith("far"):
        return far_node(tree, node)
    if cell.startswith("d_mix15"):
        return sister(tree, node)
    return None


def _write(directory: Path, index: int, tree: str, cell: str, node: str) -> Path:
    if not cell.startswith("far"):
        return write_input(directory, sample_id(index), tree, cell, node)[0]
    haps = all_haplotypes(tree)
    path = directory / f"{sample_id(index)}.bam"
    seed = random.Random(f"{SEED}|{tree}|farseed|{node}").randrange(1 << 30)
    minor = haps[far_node(tree, node)]
    bam_writer.write_mixed_bam(
        path, haps[node], minor, FAR_FRACTION, FAR_DEPTH, FAR_READ_LENGTH, seed
    )
    return path


def _filtered(cell: str) -> bool:
    return cell.endswith("df") if cell.startswith("far") else needs_damage_filter(cell)


def run_batch(batch: Batch) -> list[dict]:
    """Classify a batch; one dict per sample with its cell, node, call and summary."""
    with tempfile.TemporaryDirectory(prefix="evehap-minor-") as name:
        directory = Path(name)
        written = {
            _write(directory, i, batch.tree, cell, node).name: (cell, node)
            for i, (cell, node) in enumerate(batch.samples)
        }
        args = ["classify", *(str(directory / n) for n in written), "--tree-type", batch.tree]
        args += ["-q", "--output-format", "json"]
        if _filtered(batch.samples[0][0]):
            args.append("--damage-filter")
        rows = json.loads(CliRunner().invoke(main, args, catch_exceptions=False).stdout)
    out = []
    for row in rows:
        cell, node = written[Path(row["input"]).name]
        keys = ("haplogroup", "minor_haplogroup", "minor_verdict")
        out.append({"tree": batch.tree, "cell": cell, "node": node, **{k: row[k] for k in keys}})
    return out


def side(row: dict) -> str:
    """Where a minor haplogroup sits against the minor source."""
    tree, call = row["tree"], row["minor_haplogroup"]
    source = minor_source(tree, row["cell"], row["node"])
    if source is None:
        return "no_source"
    if call in _spellings(tree, source):
        return "exact"
    theirs, mine = lineage(tree, source), lineage(tree, row["node"])
    if call in theirs:
        return "shared" if call in mine else "source_side"
    return "sample_side" if call in mine else "other"


def far_batches(nodes: int) -> list[Batch]:
    out = []
    for tree in TREE_TYPES:
        for cell in FAR_CELLS:
            samples = [(cell, n) for n in sample_nodes(tree, nodes)]
            out += [Batch(tree, tuple(samples[s : s + BATCH])) for s in range(0, nodes, BATCH)]
    return out


def table(rows: list[dict]) -> str:
    by_cell: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_cell[row["cell"]].append(row)
    lines = [f"{'cell':20s} {'n':>5s} {'second':>6s}  minor haplogroup of those"]
    for cell in sorted(by_cell):
        flagged = [r for r in by_cell[cell] if r["minor_verdict"] == "second_haplotype"]
        sides = dict(sorted(Counter(side(r) for r in flagged).items()))
        lines.append(f"{cell:20s} {len(by_cell[cell]):5d} {len(flagged):6d}  {sides}")
    return "\n".join(lines)


def main_(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--nodes", type=int, default=400, help="nodes per tree")
    args = parser.parse_args(argv)
    warnings.simplefilter("ignore")
    work = batches(TREE_TYPES, DEEP_CELLS, lambda tree: sample_nodes(tree, args.nodes))
    work += far_batches(args.nodes)
    with Pool(max(args.workers, 1)) as pool:
        rows = [row for result in pool.imap(run_batch, work) for row in result]
    print(table(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main_())
