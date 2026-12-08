"""The full tier: every cell, 400 nodes per tree (70,400 samples), written as results.

    PYTHONPATH=. python -m tests.truth.simulation --workers 12 --commit $(git rev-parse HEAD)

writes ``tests/truth/simulation/results/table.txt`` and ``calls.tsv.gz`` (or ``--out DIR``).
59.5 minutes on 12 workers of a shared 44-core VM (popmix-fast).
"""

from __future__ import annotations

import argparse
import datetime
import platform
import subprocess
import sys
import time
import warnings
from pathlib import Path

from tests.truth.simulation.grid import ALL_CELLS
from tests.truth.simulation.run import batches, simulate
from tests.truth.simulation.samples import NODES_PER_TREE, SEED, sample_nodes
from tests.truth.simulation.tally import RESULTS_DIR, data_checksums, render, write_calls
from tests.truth.tree import TREE_TYPES


def _commit() -> str:
    try:
        found = subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        )
    except (OSError, subprocess.CalledProcessError):
        return "unknown (not a git checkout; pass --commit)"
    return found.stdout.strip()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m tests.truth.simulation", description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--nodes", type=int, default=NODES_PER_TREE, help="nodes per tree")
    parser.add_argument("--cells", default="all", help="comma-separated cells, or all")
    parser.add_argument("--out", type=Path, default=RESULTS_DIR)
    parser.add_argument("--commit", default=None, help="the eveHap commit being measured")
    args = parser.parse_args(argv)
    warnings.simplefilter("ignore")
    import evehap

    cells = ALL_CELLS if args.cells == "all" else tuple(args.cells.split(","))
    work = batches(TREE_TYPES, cells, lambda tree: sample_nodes(tree, args.nodes))
    started = time.time()
    rows = list(simulate(work, args.workers))
    provenance = {
        "eveHap commit": args.commit or _commit(),
        "eveHap version": evehap.__version__,
        "run (UTC)": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M"),
        "host": f"{platform.system()} {platform.machine()}, Python {platform.python_version()}",
        "command": "python -m tests.truth.simulation " + " ".join(argv or sys.argv[1:]),
        "seed": str(SEED),
        "samples": f"{len(rows)} ({len(cells)} cells x {len(TREE_TYPES)} trees x {args.nodes} nodes)",
        "minutes": f"{(time.time() - started) / 60:.1f} on {args.workers} workers",
        "outcomes": "tests/truth/outcome.py; w-hi = wrong calls labelled high",
        **data_checksums(),
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "table.txt").write_text(render(rows, provenance))
    write_calls(rows, args.out / "calls.tsv.gz")
    return 0


if __name__ == "__main__":
    sys.exit(main())
