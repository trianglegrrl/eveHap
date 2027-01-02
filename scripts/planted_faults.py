"""Plant each fault of a list in a copy of the tree, run tests on it, and say which faults
no test fails under (AGENTS.md: a test has to fail when the code is wrong).

A fault is a reading the code must not have, written as text to replace in one or more
files. The list is JSON: ``{"tests": [paths], "faults": [{"id", "what", "edits": [{"file",
"old", "new"}]}]}``. Nothing is changed in the tree itself: each of ``--jobs`` slots works
in its own copy under ``--work``, with the copy first on ``PYTHONPATH``. The copy holds the
built extension module as the tree does, so build once, in the tree, before running.

A fault whose text is not found is an error, not a pass: the list has gone stale.

Usage, from the repository root (jobs times workers is about the number of cores):
    python scripts/planted_faults.py --work /tmp/faults --jobs 20 --workers 2 \\
        --out /tmp/faults/results.json
    python scripts/planted_faults.py --work /tmp/faults --only N2a N2b
"""

from __future__ import annotations

import argparse
import json
import os
import queue
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
FAULTS = ROOT / "tests" / "planted_faults.json"
#: Not copied: other environments, build output and what a run leaves behind
LEFT_OUT = shutil.ignore_patterns(
    ".git", ".venv", "target", "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache", ".omc"
)
#: A line of pytest's short summary for a test that did not pass
NOT_PASSED = re.compile(r"^(?:FAILED|ERROR) (tests/\S+::.*?)(?: - .*)?$")
BASELINE = "no fault"


class StaleFault(ValueError):
    """A fault's text is not in the file it names."""


def planted(tree: Path, edits: list[dict[str, str]]) -> dict[Path, str]:
    """The text of each file of ``tree`` that ``edits`` change, with them made, in order.

    Raises:
        StaleFault: If an edit's ``old`` text is not in its file as it then stands
    """
    texts: dict[Path, str] = {}
    for edit in edits:
        path = tree / edit["file"]
        text = texts[path] if path in texts else path.read_text(encoding="utf-8")
        if edit["old"] not in text:
            raise StaleFault(f"{edit['file']}: text not found: {edit['old'][:80]!r}")
        texts[path] = text.replace(edit["old"], edit["new"])
    return texts


def not_passed(output: str) -> list[str]:
    """The ids of the tests pytest's short summary in ``output`` names as failed or in error."""
    found = (NOT_PASSED.match(line) for line in output.splitlines())
    return [match.group(1) for match in found if match is not None]


def run_tests(copy: Path, python: str, tests: list[str], workers: int) -> tuple[list[str], str]:
    """The tests that do not pass on ``copy``, and the last line pytest printed."""
    command = [python, "-m", "pytest", *tests, "-q", "-p", "no:cacheprovider", "-p", "no:randomly"]
    command += ["-n", str(workers), "--dist", "loadfile", "--tb=no", "-rfE"]
    command += ["-m", "not integration and not simulation"]
    environment = {**os.environ, "PYTHONPATH": str(copy), "PYTHONDONTWRITEBYTECODE": "1"}
    done = subprocess.run(
        command, cwd=copy, env=environment, capture_output=True, text=True, check=False
    )
    lines = done.stdout.strip().splitlines()
    return not_passed(done.stdout), lines[-1] if lines else done.stderr.strip()[-300:]


def run_fault(
    fault: dict[str, Any], copy: Path, python: str, tests: list[str], workers: int
) -> dict[str, Any]:
    """What happened with ``fault`` planted in ``copy``, which is left as it was."""
    result: dict[str, Any] = {"what": fault["what"], "failed": [], "tail": "", "error": None}
    try:
        texts = planted(copy, fault["edits"])
    except StaleFault as stale:
        return {**result, "error": str(stale)}
    before = {path: path.read_text(encoding="utf-8") for path in texts}
    try:
        for path, text in texts.items():
            path.write_text(text, encoding="utf-8")
        failed, tail = run_tests(copy, python, tests, workers)
    finally:
        for path, text in before.items():
            path.write_text(text, encoding="utf-8")
    return {**result, "failed": failed, "tail": tail}


def summary(results: dict[str, dict[str, Any]]) -> str:
    """One line: how many faults, under how many a test fails, and the rest by id."""
    faults = {fid: result for fid, result in results.items() if fid != BASELINE}
    stale = sorted(fid for fid, result in faults.items() if result["error"])
    killed = [fid for fid, result in faults.items() if result["failed"]]
    alive = sorted(set(faults) - set(killed) - set(stale))
    line = f"{len(faults)} faults, a test fails under {len(killed)}; not killed: "
    line += ", ".join(alive) or "none"
    return line + (f"; text not found (errors): {', '.join(stale)}" if stale else "")


def _slots(tree: Path, work: Path, jobs: int) -> queue.Queue[Path]:
    """``jobs`` fresh copies of ``tree`` under ``work``, each for one fault at a time."""
    slots: queue.Queue[Path] = queue.Queue()
    for number in range(jobs):
        copy = work / f"slot{number}"
        if copy.exists():
            shutil.rmtree(copy)
        shutil.copytree(tree, copy, ignore=LEFT_OUT, symlinks=True)
        slots.put(copy)
    return slots


def run_all(
    faults: list[dict[str, Any]],
    slots: queue.Queue[Path],
    python: str,
    tests: list[str],
    workers: int,
) -> dict[str, dict[str, Any]]:
    """Every fault's result by id, each run in a slot that is free; progress on stderr."""

    def one(fault: dict[str, Any]) -> tuple[str, dict[str, Any]]:
        copy = slots.get()
        try:
            result = run_fault(fault, copy, python, tests, workers)
        finally:
            slots.put(copy)
        said = result["error"] or f"{len(result['failed'])} not passed; {result['tail']}"
        print(f"{fault['id']} {fault['what']} -> {said}", file=sys.stderr, flush=True)
        return fault["id"], result

    with ThreadPoolExecutor(max_workers=slots.qsize()) as pool:
        return dict(pool.map(one, faults))


def _arguments(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--tree", type=Path, default=ROOT, help="the built tree to copy")
    parser.add_argument("--faults", type=Path, default=None, help="the list (tests/ of --tree)")
    parser.add_argument("--work", type=Path, required=True, help="a directory for the copies")
    parser.add_argument("--jobs", type=int, default=1, help="faults run at once")
    parser.add_argument("--workers", type=int, default=2, help="pytest workers for each")
    parser.add_argument("--python", default=sys.executable, help="the interpreter with eveHap's")
    parser.add_argument("--out", type=Path, default=None, help="where the results go, as JSON")
    parser.add_argument("--only", nargs="*", default=None, help="run these fault ids alone")
    parser.add_argument("--tests", nargs="*", default=None, help="test paths, for the list's")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Run the faults; 0 if a test fails under each and none is stale, else 1."""
    args = _arguments(argv)
    tree = args.tree.resolve()
    listed = json.loads((args.faults or tree / FAULTS.relative_to(ROOT)).read_text("utf-8"))
    tests = args.tests or listed["tests"]
    faults = [f for f in listed["faults"] if args.only is None or f["id"] in args.only]
    args.work.mkdir(parents=True, exist_ok=True)
    slots = _slots(tree, args.work.resolve(), max(1, min(args.jobs, len(faults) or 1)))
    first = slots.get()
    failed, tail = run_tests(first, args.python, tests, args.workers)
    slots.put(first)
    results: dict[str, dict[str, Any]] = {
        BASELINE: {"what": BASELINE, "failed": failed, "tail": tail, "error": None}
    }
    if failed:
        print(f"the tests do not pass with no fault planted: {tail}", file=sys.stderr)
    else:
        results |= run_all(faults, slots, args.python, tests, args.workers)
    if args.out is not None:
        args.out.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    line = summary(results)
    print(line)
    return 0 if not failed and line.endswith("not killed: none") else 1


if __name__ == "__main__":
    sys.exit(main())
