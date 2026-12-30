"""The candidate depth rules on real sequences, against Haplogrep 3's calls.

    PYTHONPATH=. python -m tests.truth.simulation.depth_hg3 --fasta records.fasta \
        --haplogrep3 validation/results/1kg-phase3/haplogrep3.fasta.rcrs.txt \
        --tree-type rcrs --workers 2

Measurement only. Each record is classified once by ``evehap classify`` with the recording
patch (``depth_candidate``), and every candidate's call, applied to complete input only
(``depth_rules.is_complete``), is placed against Haplogrep 3's for the same record
(``validation.scoring``: exact, ancestor, descendant, other, no call). **This is
concordance with Haplogrep 3, not accuracy**: Haplogrep 3 reports its best-scoring node
whatever the sample shows against it. The Haplogrep 3 file is its own output
(``SampleID``, ``Haplogroup``), as ``validation/results/1kg-phase3`` holds it; give it the
FASTA Haplogrep 3 read. ``--out`` writes every record's calls: it holds sample ids, so
keep it out of the repository.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import sys
import tempfile
import time
import warnings
from collections import Counter
from collections.abc import Mapping, Sequence
from multiprocessing import Pool
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import TREE_TYPES
from evehap.cli import main as evehap_main
from tests.truth.simulation import depth_candidate
from tests.truth.simulation.depth_rules import RULES
from validation.run_validation import load_tree
from validation.scoring import Outcome, score_call, scoring_root

#: eveHap's own call, as the CLI printed it, beside the candidates
OWN = "evehap"
CLASSES = tuple(
    o.value
    for o in (
        Outcome.EXACT,
        Outcome.ANCESTOR,
        Outcome.DESCENDANT,
        Outcome.OTHER,
        Outcome.NO_CALL,
        Outcome.EXPECTED_NOT_IN_TREE,
        Outcome.EXPECTED_BLANK,
    )
)
Calls = Mapping[str, Mapping[str, str]]


def read_haplogrep(path: Path) -> dict[str, str]:
    """Sample id -> Haplogrep 3's haplogroup.

    Raises:
        ValueError: If a sample is listed twice
    """
    expected: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample = row["SampleID"].strip().strip('"')
            if sample in expected:
                raise ValueError(f"{path}: sample {sample!r} is listed more than once")
            expected[sample] = row["Haplogroup"].strip().strip('"')
    return expected


def fasta_records(path: Path) -> list[str]:
    """The records of a FASTA file (gzipped if named ``.gz``), each as its own text."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        text = handle.read()
    return [">" + record for record in text.split(">")[1:]]


def _classify_share(job: tuple[str, str]) -> dict[str, dict[str, str]]:
    """One share of records (FASTA text) on a tree: record id -> eveHap's call (``OWN``),
    ``complete`` and each candidate's applied call. A record eveHap could not classify
    has no call under any."""
    text, tree_type = job
    depth_candidate.install("record")
    depth_candidate.take_traces()
    with tempfile.TemporaryDirectory(prefix="evehap-depth-") as directory:
        share = Path(directory) / "share.fa"
        share.write_text(text)
        args = ["classify", str(share), "--tree-type", tree_type, "-q", "--output-format", "tsv"]
        printed = CliRunner().invoke(evehap_main, args, catch_exceptions=False).stdout
    traces = depth_candidate.take_traces()
    lines = [line for line in printed.splitlines() if line]
    out = {}
    for row in csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t"):
        own = row["haplogroup"] if row.get("status", "ok") == "ok" else "NA"
        trace = traces.get(row["sample_id"])
        complete = trace is not None and trace.complete
        calls = {name: trace.calls[name].call if trace and complete else own for name in RULES}
        if trace is not None:
            calls["raw_current"] = trace.calls["current"].call
        out[row["sample_id"]] = {OWN: own, "complete": "yes" if complete else "no", **calls}
    return out


def classify(fasta: Path, tree_type: str, workers: int = 1) -> dict[str, dict[str, str]]:
    """Every record of ``fasta``: its id -> eveHap's call, ``complete`` and each
    candidate's applied call. With one worker, in this process, left unpatched."""
    records = fasta_records(fasta)
    shares = max(1, min(workers, len(records)))
    jobs = [("".join(records[i::shares]), tree_type) for i in range(shares)]
    found: dict[str, dict[str, str]] = {}
    if shares == 1:
        try:
            found.update(_classify_share(jobs[0]))
        finally:
            depth_candidate.uninstall()
        return found
    with Pool(shares) as pool:
        for part in pool.imap(_classify_share, jobs, chunksize=1):
            found.update(part)
    return found


def outcomes(calls: Calls, expected: Mapping[str, str], tree_type: str) -> dict[str, dict]:
    """Name (``OWN`` or a candidate) -> sample -> where its call lies against Haplogrep
    3's (``validation.scoring.Outcome`` values), for the samples Haplogrep 3 lists."""
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = load_tree(Path(str(config["tree"])), Path(str(config["weights"])), None)
    root = scoring_root(tree)
    found: dict[str, dict] = {}
    for sample, row in calls.items():
        if sample not in expected:
            continue
        for name, call in row.items():
            if name == OWN or name in RULES:
                found.setdefault(name, {})[sample] = score_call(
                    tree, expected[sample], call, root
                ).value
    return found


def relations(calls: Calls, expected: Mapping[str, str], tree_type: str) -> dict[str, Counter]:
    """Name -> count of each relation to Haplogrep 3's call."""
    return {
        name: Counter(by_sample.values())
        for name, by_sample in outcomes(calls, expected, tree_type).items()
    }


def render(calls: Calls, expected: Mapping[str, str], tree_type: str) -> str:
    """The table: per candidate, its relation to Haplogrep 3's calls, and against
    ``current`` the ancestor rows that became exact and the exact rows that left."""
    found = outcomes(calls, expected, tree_type)
    base = found.get("current", {})
    complete = sum(1 for row in calls.values() if row["complete"] == "yes")
    control = sum(1 for row in calls.values() if row.get("raw_current", row[OWN]) != row[OWN])
    lines = [
        f"tree {tree_type}: {len(calls)} records, {complete} complete; "
        f"{sum(1 for s in calls if s in expected)} with a Haplogrep 3 call; control: "
        f"{control} where current's walk is not eveHap's own call",
        "Relation of each call to Haplogrep 3's (concordance, not accuracy). anc>exact: "
        "current's ancestor rows now exact; exact>: current's exact rows now something else.",
        f"{'':8s} {'exact':>6s} {'anc':>6s} {'desc':>6s} {'other':>6s} {'NA':>5s} "
        f"{'no-exp':>6s} {'anc>exact':>9s} {'exact>':>6s} {'moved':>6s}",
    ]
    for name in (OWN, *RULES):
        mine = found.get(name, {})
        c = Counter(mine.values())
        recovered = sum(1 for s, o in mine.items() if base.get(s) == "ancestor" and o == "exact")
        lost = sum(1 for s, o in mine.items() if base.get(s) == "exact" and o != "exact")
        moved = sum(1 for row in calls.values() if row[name] != row["current"])
        lines.append(
            f"{name:8s} {c['exact']:6d} {c['ancestor']:6d} {c['descendant']:6d} {c['other']:6d} "
            f"{c['no_call']:5d} {c['expected_not_in_tree'] + c['expected_blank']:6d} "
            f"{recovered:9d} {lost:6d} {moved:6d}"
        )
    return "\n".join(lines) + "\n"


def write_calls(calls: Calls, expected: Mapping[str, str], path: Path) -> None:
    """Every record's calls as TSV: sample, Haplogrep 3's call, ``complete``, eveHap's own
    call and each candidate's."""
    names = (OWN, *RULES)
    lines = ["\t".join(("sample_id", "haplogrep3", "complete", *names))]
    for sample in sorted(calls):
        row = calls[sample]
        lines.append(
            "\t".join((sample, expected.get(sample, ""), row["complete"], *(row[n] for n in names)))
        )
    path.write_text("\n".join(lines) + "\n")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m tests.truth.simulation.depth_hg3", description=__doc__
    )
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--haplogrep3", type=Path, required=True, help="Haplogrep 3's output")
    parser.add_argument("--tree-type", choices=sorted(TREE_TYPES), required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, help="TSV of every record's calls (sample ids)")
    args = parser.parse_args(argv)
    warnings.simplefilter("ignore")
    started = time.time()
    expected = read_haplogrep(args.haplogrep3)
    calls = classify(args.fasta, args.tree_type, args.workers)
    sys.stdout.write(render(calls, expected, args.tree_type))
    if args.out is not None:
        write_calls(calls, expected, args.out)
    print(f"{time.time() - started:.0f} s on {args.workers} workers")
    return 0


if __name__ == "__main__":
    sys.exit(main())
