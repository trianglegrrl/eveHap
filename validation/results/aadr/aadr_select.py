"""Rank AADR individuals with a published mtDNA haplogroup and an indexed BAM at ENA.

python3 -I validation/results/aadr/aadr_select.py ANNO OUT_DIR MAX_PER_PROJECT SEED

Run it from an eveHap checkout: it imports ``validation.aadr_withdrawn`` from the repository
three directories up.

Reads the AADR .anno and ENA's portal API (metadata only; each project's report is kept in
OUT_DIR/ena/). An individual is a candidate when exactly one ENA run matches its Individual ID
(by sample title or alias) and that run has a submitted BAM with its .bai. A BAM whose file name
marks it mitochondrial (MT, chrM, rCRS) is preferred within a run. OUT_DIR/ranked.tsv lists the
candidates in the order to try: round-robin over library types (ds.half, ds.minus, ss, other),
at most MAX_PER_PROJECT per project, seeded shuffle; then smaller BAMs first within each type.

ANNO must be a release from v66.p1 on, and an individual v66.p1 withdrew is never a candidate
(TASKS.md M8, ``validation/aadr_withdrawn.py``).
"""

import csv
import random
import re
import sys
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

USAGE = "usage: python3 -I validation/results/aadr/aadr_select.py ANNO OUT_DIR MAX_PER_PROJECT SEED"

# run as ``python3 -I``: the repository root is not on the path
try:
    REPOSITORY = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(REPOSITORY))
    from validation.aadr_withdrawn import check_release, is_withdrawn, withdrawn_hashes
except (ImportError, IndexError) as error:
    print(
        f"aadr_select.py needs the eveHap repository ({error}). Run it from a checkout, as "
        "validation/results/aadr/aadr_select.py.",
        file=sys.stderr,
    )
    sys.exit(2)

FIELDS = "run_accession,sample_accession,sample_alias,sample_title,submitted_ftp,submitted_bytes,submitted_md5"
API = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields={}&format=tsv"
MT_NAME = re.compile(r"(MT|chrM|rCRS)", re.IGNORECASE)
COL = {
    "genetic_id": 0,
    "individual": 2,
    "publication": 6,
    "repository": 8,
    "mt_coverage": 37,
    "haplogroup": 38,
    "library_type": 44,
}
HEADER = [
    "individual",
    "genetic_id",
    "project",
    "library_type",
    "kind",
    "mt_coverage",
    "haplogroup",
    "publication",
    "run",
    "bam_url",
    "bam_bytes",
    "bam_md5",
    "bai_url",
    "mt_named",
]


def ena_report(project: str, cache: Path) -> list[dict]:
    path = cache / f"{project}.tsv"
    if not path.exists():
        for attempt in range(4):
            try:
                with urllib.request.urlopen(API.format(project, FIELDS), timeout=120) as reply:
                    path.write_bytes(reply.read())
                break
            except OSError:
                time.sleep(30 * (attempt + 1))
        else:
            return []
    return list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))


def bam_of(run: dict) -> tuple | None:
    """(bam url, bytes, md5, bai url, mt-named) of a run's best indexed BAM, or None."""
    files = list(
        zip(
            run["submitted_ftp"].split(";"),
            run["submitted_bytes"].split(";"),
            run["submitted_md5"].split(";"),
            strict=False,
        )
    )
    names = {f for f, _, _ in files}
    bams = [(f, int(b or 0), m) for f, b, m in files if f.endswith(".bam") and f + ".bai" in names]
    if not bams:
        return None
    bams.sort(key=lambda x: (not MT_NAME.search(x[0].rsplit("/", 1)[-1]), x[1]))
    f, size, md5 = bams[0]
    return (
        "https://" + f,
        size,
        md5,
        "https://" + f + ".bai",
        bool(MT_NAME.search(f.rsplit("/", 1)[-1])),
    )


def annotation_rows(anno: Path, hashes: frozenset[str] = withdrawn_hashes()) -> list[list[str]]:
    """The rows of ANNO, after its header, less every individual v66.p1 withdrew."""
    check_release(anno)
    with open(anno, encoding="utf-8", errors="replace") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))[1:]
    return [
        r
        for r in rows
        if not any(is_withdrawn(r[COL[c]].strip(), hashes) for c in ("genetic_id", "individual"))
    ]


def kind(library_type: str) -> str:
    if "ss" in library_type:
        return "ss"
    if "minus" in library_type:
        return "ds.minus"
    if "half" in library_type:
        return "ds.half"
    return "other"


def main() -> None:
    if len(sys.argv) != 5 or not (sys.argv[3].isdigit() and sys.argv[4].isdigit()):
        print(USAGE, file=sys.stderr)
        sys.exit(2)
    anno, out, per_project, seed = (
        sys.argv[1],
        Path(sys.argv[2]),
        int(sys.argv[3]),
        int(sys.argv[4]),
    )
    cache = out / "ena"
    cache.mkdir(parents=True, exist_ok=True)
    rows = annotation_rows(Path(anno))
    wanted = defaultdict(list)
    for r in rows:
        hg, repo = r[COL["haplogroup"]].strip(), r[COL["repository"]].strip()
        if hg and hg != ".." and not hg.startswith("n/a") and repo.startswith("ENA:PRJ"):
            wanted[repo.split()[0][4:]].append(r)
    projects = sorted(wanted)
    with ThreadPoolExecutor(max_workers=4) as pool:
        reports = dict(
            zip(projects, pool.map(lambda p: ena_report(p, cache), projects), strict=True)
        )
    print(
        len(projects), "projects;", sum(1 for v in reports.values() if v), "with runs", flush=True
    )
    candidates: list[list] = []
    seen: defaultdict[str, int] = defaultdict(int)
    for project in projects:
        runs_by_name = defaultdict(list)
        for run in reports[project]:
            for name in {run["sample_title"], run["sample_alias"]}:
                runs_by_name[name].append(run)
        for r in wanted[project]:
            runs = runs_by_name.get(r[COL["individual"]], [])
            if len(runs) != 1 or (found := bam_of(runs[0])) is None:
                continue
            url, size, md5, bai, mt_named = found
            seen[r[COL["individual"]]] += 1
            candidates.append(
                [
                    r[COL["individual"]],
                    r[COL["genetic_id"]],
                    project,
                    r[COL["library_type"]],
                    kind(r[COL["library_type"]]),
                    r[COL["mt_coverage"]],
                    r[COL["haplogroup"]],
                    r[COL["publication"]],
                    runs[0]["run_accession"],
                    url,
                    size,
                    md5,
                    bai,
                    mt_named,
                ]
            )
    candidates = [c for c in candidates if seen[c[0]] == 1]
    rng = random.Random(seed)
    rng.shuffle(candidates)
    queues = defaultdict(list)
    for c in sorted(candidates, key=lambda c: c[10], reverse=True):  # pop() takes the smallest
        queues[c[4]].append(c)
    ranked: list[list] = []
    per: defaultdict[str, int] = defaultdict(int)
    while any(queues.values()):
        for k in sorted(queues):
            while queues[k]:
                c = queues[k].pop()
                if per[c[2]] < per_project:
                    per[c[2]] += 1
                    ranked.append(c)
                    break
        if all(per[c[2]] >= per_project for q in queues.values() for c in q):
            break
    with open(out / "ranked.tsv", "w") as handle:
        csv.writer(handle, delimiter="\t").writerows([HEADER, *ranked])
    print(len(candidates), "candidates;", len(ranked), "ranked")


if __name__ == "__main__":
    main()
