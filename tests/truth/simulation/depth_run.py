"""The truth simulation with every candidate depth rule recorded beside eveHap's call.

    PYTHONPATH=. python -m tests.truth.simulation.depth_run --workers 40 \
        --commit $(git rev-parse HEAD) --out DIR

Measurement only: eveHap's own calls are unchanged (``depth_candidate``, mode ``record``),
and each sample is scored once. Rules: ``tests.truth.simulation.depth_rules``. It needs no
network and no file outside the checkout (a ``git archive`` of the commit will do).
Writes, under ``--out``:

- ``calls.tsv.gz``: one row per sample and candidate (``COLUMNS``): the truth node, cell
  and tree; whether the sample is complete input, with the coverage and depth that was
  decided from; eveHap's own call; the candidate's call as it would be applied (its own
  on complete input, eveHap's on any other) with its quality, outcome and, for an
  ancestor, steps above the truth (``depth_outcome``); and ``raw_*``, the same for the
  candidate's own walk whether or not the sample is complete.
- ``report.txt``: ``depth_report``: the control, how each cell falls, every candidate's
  outcomes by tree and by complete or other input, and the rows each moves against
  ``current``.
- ``evehap/calls.tsv.gz`` and ``evehap/table.txt``: eveHap's own calls, as
  ``python -m tests.truth.simulation`` writes them. The same calls give the same bytes, so
  a plain run of the same commit and cells has a ``calls.tsv.gz`` of the same sha256.

The run fails (exit 1) if ``current`` is not eveHap's own call on every sample, if no
sample was recorded (the patch did not reach the workers), or if ``--baseline``, a
``calls.tsv.gz`` of the plain simulation, differs from eveHap's own calls on any row.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import platform
import sys
import tempfile
import time
import warnings
from collections.abc import Sequence
from multiprocessing import Pool
from pathlib import Path

from tests.truth.simulation import depth_candidate, depth_report
from tests.truth.simulation.depth_candidate import Call, Trace
from tests.truth.simulation.depth_outcome import detail
from tests.truth.simulation.depth_rules import (
    MIN_COMPLETE_COVERAGE,
    MIN_COMPLETE_READ_DEPTH,
    RULES,
)
from tests.truth.simulation.grid import ALL_CELLS
from tests.truth.simulation.inputs import sample_id
from tests.truth.simulation.run import Batch, SimRow, batches, run_batch
from tests.truth.simulation.samples import NODES_PER_TREE, SEED, sample_haplotype, sample_nodes
from tests.truth.simulation.tally import data_checksums, read_calls, render, write_calls
from tests.truth.tree import TREE_TYPES

#: Where eveHap's own calls are written, under ``--out``
OWN_DIRECTORY = "evehap"
COLUMNS = (
    "tree",
    "cell",
    "node",
    "complete",
    "coverage",
    "depth",
    "evehap",
    "evehap_quality",
    "evehap_outcome",
    "candidate",
    "call",
    "quality",
    "outcome",
    "steps",
    "raw_call",
    "raw_quality",
    "raw_outcome",
    "raw_steps",
)


def run_job(batch: Batch) -> list[dict]:
    """A batch's rows (``COLUMNS``), with the recording patch installed in this process."""
    depth_candidate.install("record")
    depth_candidate.take_traces()
    with tempfile.TemporaryDirectory(prefix="evehap-depth-") as directory:
        sim_rows = run_batch(batch, Path(directory))
    traces = depth_candidate.take_traces()
    out: list[dict] = []
    for i, sim in enumerate(sim_rows):
        out += sample_rows(sim, traces.get(sample_id(i)))
    return out


def sample_rows(sim: SimRow, trace: Trace | None) -> list[dict]:
    """One sample's row per candidate. A sample with no trace was given no call before any
    node was placed (no data, too few sites, an error): every candidate has eveHap's row."""
    hap, _ = sample_haplotype(sim.tree, sim.cell, sim.node)
    own = Call(sim.call, sim.quality)
    complete = trace is not None and trace.complete
    rows = []
    for name in RULES:
        raw = trace.calls[name] if trace is not None else own
        applied = raw if complete else own
        outcome, steps = detail(sim.tree, sim.node, applied.call, hap)
        raw_outcome, raw_steps = detail(sim.tree, sim.node, raw.call, hap)
        rows.append(
            {
                "tree": sim.tree,
                "cell": sim.cell,
                "node": sim.node,
                "complete": "yes" if complete else "no",
                "coverage": f"{trace.coverage:.5f}" if trace is not None else "",
                "depth": _depth(trace),
                "evehap": sim.call,
                "evehap_quality": sim.quality,
                "evehap_outcome": sim.outcome,
                "candidate": name,
                "call": applied.call,
                "quality": applied.quality,
                "outcome": outcome,
                "steps": str(steps),
                "raw_call": raw.call,
                "raw_quality": raw.quality,
                "raw_outcome": raw_outcome,
                "raw_steps": str(raw_steps),
            }
        )
    return rows


def _depth(trace: Trace | None) -> str:
    return "" if trace is None or trace.depth is None else f"{trace.depth:.2f}"


def run_jobs(work: Sequence[Batch], workers: int) -> list[dict]:
    """Every batch's rows, in order, on ``workers`` processes; with one, in this process,
    which is left unpatched."""
    rows: list[dict] = []
    if workers <= 1:
        try:
            for batch in work:
                rows += run_job(batch)
        finally:
            depth_candidate.uninstall()
        return rows
    with Pool(workers) as pool:
        for found in pool.imap(run_job, work, chunksize=1):
            rows += found
    return rows


def write_rows(rows: Sequence[dict], path: Path) -> None:
    """Rows as gzipped TSV (``mtime=0``: the same rows give the same bytes), sorted by
    tree, cell and node, the candidates in ``RULES``' order."""
    order = {name: i for i, name in enumerate(RULES)}
    ordered = sorted(rows, key=lambda r: (r["tree"], r["cell"], r["node"], order[r["candidate"]]))
    text = "\t".join(COLUMNS) + "\n"
    text += "".join("\t".join(row[c] for c in COLUMNS) + "\n" for row in ordered)
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as packed:
        packed.write(text.encode())


def read_rows(path: Path) -> list[dict]:
    """A ``calls.tsv.gz`` written by ``write_rows``."""
    with gzip.open(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def evehap_rows(rows: Sequence[dict]) -> list[SimRow]:
    """eveHap's own call of each sample, as the plain simulation's rows."""
    return [
        SimRow(
            r["tree"], r["cell"], r["node"], r["evehap"], r["evehap_quality"], r["evehap_outcome"]
        )
        for r in rows
        if r["candidate"] == "current"
    ]


def differing(own: Sequence[SimRow], baseline: Sequence[SimRow]) -> tuple[int, int]:
    """(samples compared, samples whose row is not the baseline's or is in only one):
    eveHap's own rows against a plain simulation's, on every field."""
    mine = {(r.tree, r.cell, r.node): r for r in own}
    theirs = {(r.tree, r.cell, r.node): r for r in baseline}
    keys = set(mine) | set(theirs)
    return len(keys), sum(1 for key in keys if mine.get(key) != theirs.get(key))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m tests.truth.simulation.depth_run", description=__doc__
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--nodes", type=int, default=NODES_PER_TREE, help="nodes per tree")
    parser.add_argument("--step", type=int, default=1, help="every STEP-th of those nodes")
    parser.add_argument("--cells", default="all", help="comma-separated cells, or all")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--commit", default="unknown (pass --commit)")
    parser.add_argument(
        "--baseline", type=Path, help="calls.tsv.gz of the plain simulation, to compare"
    )
    args = parser.parse_args(argv)
    warnings.simplefilter("ignore")
    import evehap

    cells = ALL_CELLS if args.cells == "all" else tuple(args.cells.split(","))
    work = batches(TREE_TYPES, cells, lambda tree: sample_nodes(tree, args.nodes)[:: args.step])
    started = time.time()
    rows = run_jobs(work, args.workers)
    seconds = time.time() - started
    own = evehap_rows(rows)
    per_tree = len(own) // (len(cells) * len(TREE_TYPES)) if cells else 0
    samples = f"{len(own)} ({len(cells)} cells x {len(TREE_TYPES)} trees x {per_tree} nodes)"
    provenance = {
        "eveHap commit": args.commit,
        "eveHap version": evehap.__version__,
        "run (UTC)": datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%d %H:%M"),
        "host": f"{platform.system()} {platform.machine()}, Python {platform.python_version()}",
        "command": "python -m tests.truth.simulation.depth_run " + " ".join(argv or sys.argv[1:]),
        "seed": str(SEED),
        "samples": samples,
        "seconds": f"{seconds:.0f} on {args.workers} workers",
        "complete input": f"coverage >= {MIN_COMPLETE_COVERAGE}; reads also mean depth >= "
        f"{MIN_COMPLETE_READ_DEPTH:g} (depth_rules.is_complete)",
        **data_checksums(),
    }
    compared = differing(own, read_calls(args.baseline)) if args.baseline else None
    if compared is not None:
        provenance["baseline"] = (
            f"{args.baseline}: {compared[0]} samples compared with the plain simulation, "
            f"{compared[1]} differ"
        )
    args.out.mkdir(parents=True, exist_ok=True)
    write_rows(rows, args.out / "calls.tsv.gz")
    (args.out / "report.txt").write_text(depth_report.render(rows, provenance))
    plain = dict(provenance, outcomes="tests/truth/outcome.py; w-hi = wrong calls labelled high")
    (args.out / OWN_DIRECTORY).mkdir(exist_ok=True)
    (args.out / OWN_DIRECTORY / "table.txt").write_text(render(own, plain))
    write_calls(own, args.out / OWN_DIRECTORY / "calls.tsv.gz")
    checked, off = depth_report.control(rows)
    recorded = sum(1 for r in rows if r["candidate"] == "current" and r["coverage"])
    print(
        f"{len(own)} samples in {seconds:.0f} s on {args.workers} workers; {recorded} "
        f"recorded; control: {checked} samples, {off} differ from eveHap's own call"
        + (f"; baseline: {compared[0]} compared, {compared[1]} differ" if compared else "")
    )
    failed = off or not recorded or (compared is not None and compared[1])
    if failed:
        print("FAILED: see the control and baseline counts above", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
