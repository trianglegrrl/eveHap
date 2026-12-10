"""Run the installed ``evehap classify`` on inputs and score it against expected haplogroups.

Usage:
    python -m validation.run_validation INPUT... --expected FILE --expected-source TEXT \\
        -o results.json [--tree-type rcrs|rsrs] [--tree FILE] [--workers N] \\
        [-- OPTIONS FOR evehap classify]

The ``evehap`` command beside this Python is run, as a user runs it. Inputs are shared
among workers, one ``classify`` per share. Each row is scored on the tree the CLI used
(``validation/scoring.py``). The expected file is a table with a header (tab-separated by
default; Haplogrep 3's output reads as it is). Agreement with another classifier's calls on
the same tree is concordance, not accuracy: say which the expected file is in
``--expected-source``.

The JSON written records the eveHap version, the source commit, the sha256 of the tree,
the weights and the expected file, the arguments, and every command run.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from evehap import __version__
from evehap.adapters.bam import _sample_id as file_sample_id
from evehap.cli import ROOT_CHOICES
from evehap.core.phylotree import Phylotree
from evehap.resources import TREE_TYPES
from validation.scoring import Outcome, score_call, scoring_root, summarise

#: ``evehap classify`` options the harness sets itself
RESERVED_OPTIONS = frozenset(
    {"--tree", "--tree-type", "--root", "-o", "--output", "--output-format"}
)
#: ``evehap classify`` exit codes after which its output is read: all rows written
ROWS_WRITTEN = (0, 1)
REPOSITORY = Path(__file__).resolve().parent.parent


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m validation.run_validation",
        description="Score evehap classify against expected haplogroups on its tree.",
        epilog="Options after -- are passed to evehap classify.",
    )
    parser.add_argument("inputs", nargs="+", type=Path, help="files for evehap classify")
    parser.add_argument("--expected", required=True, type=Path, help="expected haplogroups")
    parser.add_argument(
        "--expected-source",
        required=True,
        help="where the expected haplogroups come from (e.g. 'Haplogrep 3.2.2, concordance')",
    )
    parser.add_argument("--sample-column", default="SampleID")
    parser.add_argument("--haplogroup-column", default="Haplogroup")
    parser.add_argument("--delimiter", default="\t", help="expected file's delimiter (tab)")
    parser.add_argument("-o", "--output", required=True, type=Path, help="results JSON")
    parser.add_argument("--tree-type", choices=sorted(TREE_TYPES), default="rcrs")
    parser.add_argument("--tree", type=Path, help="a tree file instead of the bundled one")
    parser.add_argument(
        "--root", choices=sorted(ROOT_CHOICES), help="the --tree file's root (classify --root)"
    )
    parser.add_argument("--workers", type=int, default=1, help="classify processes (1)")
    parser.add_argument(
        "--source-commit", help="eveHap commit, required when the source is not a git checkout"
    )
    return parser


def load_tree(tree_path: Path, weights_path: Path, root: str | None) -> Phylotree:
    """The tree classify reads: from the ``--root`` given, else with its root inferred."""
    root_sequence = ROOT_CHOICES[root]() if root else None
    return Phylotree.load(str(tree_path), str(weights_path), root_sequence)


def _option_of(arg: str) -> str:
    """The option an argument gives: ``--name`` of ``--name=value``, ``-o`` of ``-ovalue``."""
    if arg.startswith("--"):
        return arg.split("=", 1)[0]
    if arg.startswith("-") and len(arg) > 2:
        return arg[:2]
    return arg


def _parse(argv: list[str]) -> tuple[argparse.Namespace, list[str]]:
    """The harness's arguments, and those after ``--`` for ``evehap classify``."""
    parser = _parser()
    split = argv.index("--") if "--" in argv else len(argv)
    args = parser.parse_args(argv[:split])
    extra = argv[split + 1 :]
    reserved = sorted({_option_of(a) for a in extra} & RESERVED_OPTIONS)
    if reserved:
        parser.error(f"the harness sets {', '.join(reserved)}; give it before --")
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    if args.root and not args.tree:
        parser.error("--root states the root of a --tree file; give --tree")
    return args, extra


def read_expected(path: Path, sample_column: str, haplogroup_column: str, delimiter: str) -> dict:
    """Sample id to expected haplogroup; a sample listed twice is refused."""
    expected: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter=delimiter):
            sample = row[sample_column].strip()
            if sample in expected:
                raise SystemExit(f"{path}: sample {sample!r} is listed more than once")
            expected[sample] = row[haplogroup_column].strip()
    return expected


#: Directories where an untracked file changes what runs
SOURCE_DIRECTORIES = ("evehap", "validation")


def source_commit(given: str | None, repository: Path = REPOSITORY) -> dict[str, Any]:
    """The commit given, else the checkout's HEAD and whether it has uncommitted changes: a
    changed tracked file anywhere, or an untracked file under SOURCE_DIRECTORIES."""
    if given:
        return {"source_commit": given, "uncommitted_changes": None}

    def git(*command: str) -> str:
        return subprocess.run(
            ["git", *command], cwd=repository, capture_output=True, text=True, check=True
        ).stdout.strip()

    try:
        head = git("rev-parse", "HEAD")
        changed = git("status", "--porcelain", "--untracked-files=no")
        untracked = git("ls-files", "--others", "--exclude-standard", "--", *SOURCE_DIRECTORIES)
    except (OSError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"not a git checkout ({error}); give --source-commit") from error
    return {"source_commit": head, "uncommitted_changes": bool(changed or untracked)}


def _classify(command: list[str], output: Path) -> list[dict]:
    """Rows of one ``evehap classify`` run; any exit other than 0 or 1 stops the harness."""
    full = [*command, "--output-format", "json", "-q", "-o", str(output)]
    result = subprocess.run(full, capture_output=True, text=True)
    if result.returncode not in ROWS_WRITTEN or not output.is_file():
        # an uncaught exception also exits 1, and writes no rows
        raise SystemExit(f"evehap classify exited {result.returncode}: {result.stderr.strip()}")
    rows: list[dict] = json.loads(output.read_text(encoding="utf-8"))
    return rows


def cli_command() -> str:
    """The ``evehap`` command beside this Python, which the harness runs."""
    return str(Path(sys.executable).with_name("evehap"))


def cli_identity(command: str) -> dict[str, str]:
    """The version and package directory ``evehap version`` reports for the CLI."""
    result = subprocess.run([command, "version"], capture_output=True, text=True)
    lines = result.stdout.splitlines()
    version = next((x.split(" v", 1)[1] for x in lines if x.startswith("eveHap v")), "")
    package = next((x.split(": ", 1)[1] for x in lines if x.startswith("Package directory")), "")
    if result.returncode != 0 or not version or not package:
        raise SystemExit(f"{command} version did not report itself: {result.stderr.strip()}")
    return {"version": version, "package": str(Path(package).resolve())}


def _same_evehap(command: str) -> dict[str, str]:
    """The CLI's identity; the run is refused when it is not the eveHap this harness imports
    (and so scores against, and hashes the data files of)."""
    import evehap

    mine = {"version": __version__, "package": str(Path(evehap.__file__).resolve().parent)}
    theirs = cli_identity(command)
    if theirs != mine:
        raise SystemExit(f"{command} runs another eveHap ({theirs}) than the harness's ({mine})")
    return theirs


def _reference(extra: list[str], tree_type: str) -> Path:
    """The reference ``evehap classify`` reads: ``--reference`` after ``--``, else the tree
    type's bundled one."""
    for i, arg in enumerate(extra):
        if arg == "--reference" and i + 1 < len(extra):
            return Path(extra[i + 1])
        if arg.startswith("--reference="):
            return Path(arg.split("=", 1)[1])
    return Path(TREE_TYPES[tree_type]["reference"])


def _commands(args: argparse.Namespace, extra: list[str]) -> list[list[str]]:
    """One ``evehap classify`` per share of the inputs (without the output options)."""
    evehap = cli_command()
    tree = ["--tree", str(args.tree)] if args.tree else []
    tree += ["--root", args.root] if args.root else []
    shares = [args.inputs[i :: args.workers] for i in range(args.workers)]
    return [
        [evehap, "classify", *map(str, share), "--tree-type", args.tree_type, *tree, *extra]
        for share in shares
        if share
    ]


KEPT_FIELDS = ("input", "sample_id", "haplogroup", "quality", "warnings", "status", "error")


def without_rows(expected: dict[str, str], rows: list[dict], file_errors: list[dict]) -> list[dict]:
    """A row for each expected sample that has none: the error of the input file named for
    it (a BAM or CRAM that failed as a whole) if there is one, else status ``no_row``."""
    by_name = {file_sample_id(Path(e["input"])): e for e in file_errors}
    called = {row["sample_id"] for row in rows}
    return [
        {
            **dict.fromkeys(KEPT_FIELDS),
            "sample_id": sample,
            "input": by_name[sample]["input"] if sample in by_name else None,
            "status": "error" if sample in by_name else "no_row",
            "error": by_name[sample]["error"] if sample in by_name else None,
        }
        for sample in sorted(set(expected) - called)
    ]


def scored(
    rows: list[dict], expected: dict[str, str], tree: Phylotree, root: str | None
) -> list[dict]:
    """The rows that have an expected haplogroup, each with its outcome; a row that is not
    ``ok`` is no call."""
    keep = KEPT_FIELDS
    return [
        {
            **{k: row.get(k) for k in keep},
            "expected": expected[row["sample_id"]],
            "outcome": score_call(
                tree,
                expected[row["sample_id"]],
                row["haplogroup"] if row["status"] == "ok" else None,
                root,
            ).value,
        }
        for row in rows
        if row["sample_id"] in expected
    ]


def run(argv: list[str], args: argparse.Namespace, extra: list[str]) -> dict[str, Any]:
    """The results of the run ``argv`` describes, parsed as ``args`` and ``extra``."""
    tree_path = args.tree or Path(TREE_TYPES[args.tree_type]["tree"])
    weights_path = Path(TREE_TYPES[args.tree_type]["weights"])
    tree = load_tree(tree_path, weights_path, args.root)
    root = scoring_root(tree)
    expected = read_expected(
        args.expected, args.sample_column, args.haplogroup_column, args.delimiter
    )
    commands = _commands(args, extra)
    cli = _same_evehap(cli_command())
    reference = _reference(extra, args.tree_type)
    provenance = {
        "evehap_version": __version__,
        "evehap_package": cli["package"],
        **source_commit(args.source_commit),
        "tree": {"path": str(tree_path), "sha256": file_sha256(tree_path)},
        "weights": {"path": str(weights_path), "sha256": file_sha256(weights_path)},
        "reference": {"path": str(reference), "sha256": file_sha256(reference)},
        # The node ancestry is read from (None: the file's root)
        "scoring_root": root,
        "expected": {
            "path": str(args.expected),
            "sha256": file_sha256(args.expected),
            "source": args.expected_source,
        },
        "arguments": argv,
        "commands": commands,
        "python": platform.python_version(),
        "started": datetime.now(UTC).isoformat(timespec="seconds"),
    }
    with tempfile.TemporaryDirectory() as workdir:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            outputs = [Path(workdir) / f"part-{i}.json" for i in range(len(commands))]
            parts = pool.map(_classify, commands, outputs)
            rows = [row for part in parts for row in part]
    file_errors = [
        {"input": r["input"], "error": r["error"]} for r in rows if not r.get("sample_id")
    ]
    rows = [r for r in rows if r.get("sample_id")]
    twice = sorted(k for k, n in Counter(r["sample_id"] for r in rows).items() if n > 1)
    if twice:
        raise SystemExit(f"samples in more than one row: {', '.join(twice[:10])}")
    missing = without_rows(expected, rows, file_errors)
    samples = scored([*rows, *missing], expected, tree, root)
    called = {row["sample_id"] for row in rows}
    return {
        "provenance": provenance,
        "summary": summarise(Outcome(s["outcome"]) for s in samples),
        "expected_without_row": sorted(set(expected) - called),
        "rows_without_expected": sorted(called - set(expected)),
        "file_errors": file_errors,
        "samples": samples,
    }


def main(argv: list[str] | None = None) -> int:
    """Write the results JSON; 0 when it is written."""
    argv = sys.argv[1:] if argv is None else argv
    args, extra = _parse(argv)
    results = run(argv, args, extra)
    args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
