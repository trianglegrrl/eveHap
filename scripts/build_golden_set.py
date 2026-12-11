"""Build the golden set of TASKS.md M4: a small subset of the 1000 Genomes phase 3 chrMT
FASTA, with Haplogrep 3's calls for it on both bundled trees.

The subset is chosen from the committed validation results of C3
(``validation/results/1kg-phase3``), so the choice depends only on files in the repository:

1. Breadth: per macro-haplogroup of Haplogrep 3's rcrs call (``L0``-``L6``, ``HV``, ``JT``,
   else the first letter), ``2 + n // 100`` samples of the ``n`` it has.
2. Back-off: per tree, the first BACK_OFF_PER_TREE samples whose eveHap call is an ancestor of
   Haplogrep 3's and carries ``BACKED_OFF``.
3. Every other kind of disagreement: per tree, one sample for each (outcome, Haplogrep 3's call,
   eveHap's call).

"First" is by the sha256 of the sample id, so the choice does not follow the file's order. The
records are written as both tools read them in C3 (see the validation README): gaps removed,
upper case, LF line ends, in the source file's order, gzip-compressed with no time stamp.

The script does not download anything. Download the source file from SOURCE_URL first, then
give its path; its sha256 is checked against SOURCE_SHA256 before anything is written::

    curl -O https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/MT/\
chrMT_sequences_2534.20160505.fasta.gz
    python scripts/build_golden_set.py chrMT_sequences_2534.20160505.fasta.gz
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from collections import defaultdict
from collections.abc import Iterator
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "validation" / "results" / "1kg-phase3"
OUT = ROOT / "tests" / "fixtures" / "golden"

SOURCE_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/MT/"
    "chrMT_sequences_2534.20160505.fasta.gz"
)
SOURCE_SHA256 = "43751e522a83b79de11347669d35a6f9ea52abdb8da17dfc66e4e3614dad3f39"
TREES = ("rcrs", "rsrs")
FASTA_NAME = "1kg_phase3_chrMT_golden.fasta.gz"
BACK_OFF_PER_TREE = 10
MACRO = re.compile(r"L\d|HV|JT|[A-Z]")


def _key(sample_id: str) -> str:
    return hashlib.sha256(sample_id.encode()).hexdigest()


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _haplogrep_lines(tree: str) -> tuple[str, dict[str, str]]:
    """The header and each sample's line of Haplogrep 3's committed output."""
    lines = (RESULTS / f"haplogrep3.fasta.{tree}.txt").read_text(encoding="utf-8").splitlines()
    by_sample = {line.split("\t")[0].strip('"'): line for line in lines[1:]}
    return lines[0], by_sample


def _haplogrep_call(line: str) -> str:
    return line.split("\t")[1].strip('"').strip()


def _rows(tree: str) -> list[dict]:
    rows: list[dict] = json.loads((RESULTS / f"fasta.{tree}.json").read_text(encoding="utf-8"))[
        "samples"
    ]
    return rows


def _breadth() -> dict[str, str]:
    _, lines = _haplogrep_lines("rcrs")
    groups: dict[str, list[str]] = defaultdict(list)
    for sample, line in lines.items():
        match = MACRO.match(_haplogrep_call(line))
        if match is None:
            raise SystemExit(f"no macro-haplogroup for {sample}: {line}")
        groups[match.group(0)].append(sample)
    chosen = {}
    for macro, samples in sorted(groups.items()):
        for sample in sorted(samples, key=_key)[: 2 + len(samples) // 100]:
            chosen[sample] = f"breadth {macro}"
    return chosen


def _disagreements(tree: str) -> dict[str, str]:
    backed_off, patterns = [], defaultdict(list)
    for row in _rows(tree):
        if row["outcome"] == "exact":
            continue
        if row["outcome"] == "ancestor" and "BACKED_OFF" in row["warnings"]:
            backed_off.append(row["sample_id"])
        else:
            pattern = (row["outcome"], row["expected"].strip(), row["haplogroup"])
            patterns[pattern].append(row["sample_id"])
    chosen = dict.fromkeys(sorted(backed_off, key=_key)[:BACK_OFF_PER_TREE], f"{tree} back-off")
    for (outcome, _, _), samples in sorted(patterns.items()):
        chosen.setdefault(min(samples, key=_key), f"{tree} {outcome}")
    return chosen


def choose() -> dict[str, str]:
    """Sample id -> why it was chosen (the first reason, in the order of the module doc)."""
    chosen = _breadth()
    for tree in TREES:
        for sample, reason in _disagreements(tree).items():
            chosen.setdefault(sample, reason)
    return chosen


def _records(source: Path) -> Iterator[tuple[str, str]]:
    """(id, sequence) of each record, as C3 read them: gaps removed, upper case."""
    name: str | None = None
    parts: list[str] = []
    with gzip.open(source, "rt", encoding="ascii", newline="") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].strip(), []
            else:
                parts.append(line.replace("-", "").upper())
    if name is not None:
        yield name, "".join(parts)


def _write_fasta(source: Path, chosen: dict[str, str], path: Path) -> list[str]:
    text, order = [], []
    for name, sequence in _records(source):
        if name in chosen:
            order.append(name)
            text.append(f">{name}\n")
            text += [sequence[i : i + 60] + "\n" for i in range(0, len(sequence), 60)]
    missing = sorted(set(chosen) - set(order))
    if missing:
        raise SystemExit(f"not in the source FASTA: {missing}")
    path.write_bytes(gzip.compress("".join(text).encode("ascii"), compresslevel=9, mtime=0))
    return order


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("source", type=Path, help="chrMT_sequences_2534.20160505.fasta.gz")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args(argv)
    if _sha256(args.source) != SOURCE_SHA256:
        raise SystemExit(f"{args.source} is not the file of sha256 {SOURCE_SHA256}")
    chosen = choose()
    args.out.mkdir(parents=True, exist_ok=True)
    order = _write_fasta(args.source, chosen, args.out / FASTA_NAME)
    for tree in TREES:
        header, lines = _haplogrep_lines(tree)
        body = "".join(f"{lines[s]}\n" for s in order)
        (args.out / f"haplogrep3.{tree}.txt").write_text(f"{header}\n{body}", encoding="utf-8")
    selection = "".join(f"{s}\t{chosen[s]}\n" for s in order)
    (args.out / "selection.tsv").write_text(f"sample_id\treason\n{selection}", encoding="utf-8")
    manifest = [
        ("source_url", SOURCE_URL),
        ("source_sha256", SOURCE_SHA256),
        ("records", str(len(order))),
        (FASTA_NAME + "_sha256", _sha256(args.out / FASTA_NAME)),
    ]
    (args.out / "MANIFEST.tsv").write_text(
        "".join(f"{k}\t{v}\n" for k, v in manifest), encoding="utf-8"
    )
    print(f"{len(order)} records written to {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
