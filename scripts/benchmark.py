"""Time eveHap on real workloads, the same way every time (TASKS.md R1, R4).

    PYTHONPATH=. python scripts/benchmark.py --out bench/ \\
        --vcf ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz \\
        --vcf-option=--include-filtered \\
        --bams work/1kg-nygc/bams --bam-count 100 \\
        --fasta tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz \\
        --sim-nodes 20 --workers 1,4,20

Each workload runs as users run it, through the ``evehap`` command, one process per
worker:

- ``startup``: one process on the bundled rCRS, the cost every process pays.
- ``vcf``: the VCF's samples split into one VCF per worker, a process on each.
- ``bam-pipeline``: one process per BAM, ``workers`` at once, as Nextflow and Snakemake run.
- ``bam-batch``: the BAMs split into one list per worker, a process on each.
- ``fasta``: the FASTA's records split into one file per worker, a process on each.
- ``sim``: the truth simulation (``python -m tests.truth.simulation``) on ``--sim-nodes``.

``--vcf-option`` (repeatable) is passed to ``evehap classify`` for the VCF. The 1000 Genomes
chrMT VCF needs ``--include-filtered``: its every record has FILTER ``fa``, and without the
option evehap calls no sample (TASKS.md R4).

For each it records the wall clock, the CPU seconds of every process, the samples with no
call, and whether the calls match those of the 1-worker run (every column from
``sample_id`` to ``tied_nodes`` but ``input``). A workload in which no sample was called
stops the benchmark: the time of a run that classified nothing means nothing. With ``--profile`` (the default) it also profiles one process of each
workload on 1 worker. A run with a timer on each phase (no profiler, which doubles the
time) splits it into import, startup (``load_run``: tree, weights, reference), the first
sample (whose scoring builds the tree's derived tables), reading (``classify_inputs``
less scoring), the later samples' scoring and writing (``_write_results``). A run under
cProfile lists the 30 functions with the most time of their own.

Writes ``timings.tsv``, ``phases.tsv``, ``profile-<workload>.txt`` and ``run.json`` to
``--out``.
"""

from __future__ import annotations

import argparse
import cProfile
import csv
import datetime
import gzip
import io
import json
import os
import platform
import pstats
import resource
import subprocess
import sys
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any

#: Columns compared between runs: the call, not where it came from or provenance
FIRST_CALL_COLUMN, LAST_CALL_COLUMN = "sample_id", "tied_nodes"
#: The column that holds the call, and what it holds when there is none
CALL_COLUMN, NO_CALL = "haplogroup", "NA"
TOP_FUNCTIONS = 30


@dataclass(frozen=True)
class Job:
    """One workload at one worker count: the commands to run, ``workers`` at once."""

    workload: str
    workers: int
    commands: tuple[tuple[str, ...], ...]
    samples: int


@dataclass(frozen=True)
class Timing:
    workload: str
    workers: int
    processes: int
    samples: int
    wall_s: float
    cpu_s: float
    calls_match: str
    #: Samples with no call; None for the simulation, whose runner scores its own calls
    no_calls: int | None = None


def evehap_command(
    inputs: Sequence[str], output: Path, options: Sequence[str] = ()
) -> tuple[str, ...]:
    """The command one worker runs: ``evehap classify`` from this interpreter, with the
    workload's ``options``."""
    return (
        sys.executable,
        "-c",
        "import sys; from evehap.cli import main; sys.exit(main())",
        "classify",
        "-q",
        "-o",
        str(output),
        *options,
        *inputs,
    )


def chunks(items: Sequence[str], n: int) -> list[list[str]]:
    """``items`` dealt into ``n`` lists of near-equal length, in order; no empty list."""
    n = max(1, min(n, len(items)))
    size, extra = divmod(len(items), n)
    out, start = [], 0
    for i in range(n):
        end = start + size + (1 if i < extra else 0)
        out.append(list(items[start:end]))
        start = end
    return out


def split_vcf(vcf: Path, n: int, into: Path) -> list[Path]:
    """The VCF as ``n`` bgzipped VCFs, each holding a share of the samples, every record."""
    import pysam

    with pysam.VariantFile(str(vcf)) as source:
        samples = list(source.header.samples)
    paths = []
    for i, share in enumerate(chunks(samples, n)):
        path = into / f"part{i:02d}.vcf.gz"
        with pysam.VariantFile(str(vcf)) as source:
            source.subset_samples(share)
            with pysam.VariantFile(str(path), "wz", header=source.header) as out:
                for record in source:
                    out.write(record)
        paths.append(path)
    return paths


def fasta_records(fasta: Path) -> list[str]:
    """Each record of a FASTA, plain or gzipped, as its text."""
    opener: Callable[..., io.TextIOBase] = gzip.open if fasta.suffix == ".gz" else open
    with opener(fasta, "rt") as handle:
        text = handle.read()
    return [">" + record for record in text.split(">")[1:]]


def split_fasta(fasta: Path, n: int, into: Path) -> list[Path]:
    """The FASTA as ``n`` files, each holding a share of the records, in order."""
    paths = []
    for i, share in enumerate(chunks(fasta_records(fasta), n)):
        path = into / f"part{i:02d}.fasta"
        path.write_text("".join(share))
        paths.append(path)
    return paths


def rcrs_fasta(into: Path) -> Path:
    """The bundled rCRS as a one-record FASTA: a run that is all startup."""
    from evehap.core.roots import rcrs_sequence  # noqa: PLC0415

    path = into / "rcrs.fasta"
    path.write_text(">rCRS\n" + rcrs_sequence() + "\n")
    return path


def run_all(commands: Sequence[Sequence[str]], workers: int) -> tuple[float, float]:
    """Run ``commands``, ``workers`` at once; the wall clock and the children's CPU seconds.
    A command that fails stops the benchmark: a timing of a failed run means nothing."""

    def one(command: Sequence[str]) -> None:
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode != 0:
            raise SystemExit(f"failed ({done.returncode}): {' '.join(command)}\n{done.stderr}")

    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.perf_counter()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one, commands))
    wall = time.perf_counter() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = (after.ru_utime - before.ru_utime) + (after.ru_stime - before.ru_stime)
    return wall, cpu


def calls(outputs: Sequence[Path]) -> dict[str, tuple[str, ...]]:
    """Each sample's call across ``outputs`` (TSV): its columns from ``sample_id`` to
    ``tied_nodes``, ``input`` left out."""
    found: dict[str, tuple[str, ...]] = {}
    for output in outputs:
        with open(output, newline="") as handle:
            rows = csv.reader(handle, delimiter="\t")
            header = next(rows)
            first = header.index(FIRST_CALL_COLUMN)
            last = header.index(LAST_CALL_COLUMN)
            for row in rows:
                if row[first] in found:
                    raise SystemExit(f"sample {row[first]} twice in {output}")
                found[row[first]] = tuple(row[first : last + 1])
    return found


def no_calls(outputs: Sequence[Path]) -> int:
    """The samples across ``outputs`` (TSV) that have no call."""
    uncalled = 0
    for output in outputs:
        with open(output, newline="") as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            uncalled += sum(1 for row in rows if row[CALL_COLUMN] == NO_CALL)
    return uncalled


def refuse_if_none_called(workload: str, samples: int, uncalled: int) -> None:
    """Stop the benchmark if ``workload`` called none of its samples (TASKS.md R4)."""
    if samples and uncalled == samples:
        raise SystemExit(
            f"{workload}: none of {samples} samples was called, so its time measures no "
            "classification. Check the options evehap needs for this input "
            "(a VCF whose records are all filtered needs --vcf-option=--include-filtered)."
        )


def options_for(args: argparse.Namespace, workload: str) -> tuple[str, ...]:
    """The ``evehap classify`` options ``workload`` runs with."""
    return tuple(args.vcf_option) if workload == "vcf" else ()


def differing(a: dict[str, tuple[str, ...]], b: dict[str, tuple[str, ...]]) -> int:
    """Samples whose call differs, or that only one run has."""
    return sum(1 for sample in a.keys() | b.keys() if a.get(sample) != b.get(sample))


def evehap_jobs(
    workload: str,
    inputs_per_worker: list[list[str]],
    workers: int,
    out: Path,
    options: Sequence[str] = (),
) -> tuple[Job, list[Path]]:
    outputs = [out / f"{workload}-w{workers}-{i:03d}.tsv" for i in range(len(inputs_per_worker))]
    commands = tuple(
        evehap_command(inputs, output, options)
        for inputs, output in zip(inputs_per_worker, outputs, strict=True)
    )
    return Job(workload, workers, commands, 0), outputs


def measure(job: Job, outputs: list[Path], baseline: dict | None) -> tuple[Timing, dict]:
    wall, cpu = run_all(job.commands, job.workers)
    found = calls(outputs)
    uncalled = no_calls(outputs)
    refuse_if_none_called(job.workload, len(found), uncalled)
    match = "baseline" if baseline is None else f"{differing(found, baseline)} differ"
    timing = Timing(
        job.workload, job.workers, len(job.commands), len(found), wall, cpu, match, uncalled
    )
    print(
        f"{job.workload:13} w={job.workers:<3} {len(job.commands):4} processes "
        f"{len(found):5} samples {uncalled:5} no call {wall:8.1f} s wall {cpu:9.1f} s cpu  "
        f"{match}",
        flush=True,
    )
    return timing, found


def workload_inputs(args: argparse.Namespace, work: Path) -> dict[str, Callable[[int], list]]:
    """For each workload asked for, how to give ``n`` workers their inputs."""
    makers: dict[str, Callable[[int], list]] = {}
    rcrs = str(rcrs_fasta(work))
    makers["startup"] = lambda n: [[rcrs]]
    if args.vcf:

        def vcf_parts(n: int) -> list[list[str]]:
            into = work / f"vcf-{n}"
            into.mkdir(exist_ok=True)
            return [[str(p)] for p in split_vcf(args.vcf, n, into)]

        makers["vcf"] = vcf_parts
    if args.bams:
        bams = sorted(str(p) for p in args.bams.glob("*.bam"))[: args.bam_count]
        if len(bams) < args.bam_count:
            raise SystemExit(f"{args.bams} has {len(bams)} BAMs, fewer than {args.bam_count}")
        makers["bam-pipeline"] = lambda n: [[bam] for bam in bams]
        makers["bam-batch"] = lambda n: chunks(bams, n)
    if args.fasta:

        def fasta_parts(n: int) -> list[list[str]]:
            into = work / f"fasta-{n}"
            into.mkdir(exist_ok=True)
            return [[str(p)] for p in split_fasta(args.fasta, n, into)]

        makers["fasta"] = fasta_parts
    return makers


def time_workloads(args: argparse.Namespace, out: Path, work: Path) -> list[Timing]:
    timings = []
    for workload, inputs_for in workload_inputs(args, work).items():
        baseline = None
        for workers in args.workers:
            if workload == "startup" and workers > 1:
                continue
            inputs = inputs_for(workers)
            job, outputs = evehap_jobs(workload, inputs, workers, work, options_for(args, workload))
            timing, found = measure(job, outputs, baseline)
            baseline = baseline if baseline is not None else found
            timings.append(timing)
    if args.sim_nodes:
        timings.extend(time_simulation(args, work))
    return timings


def time_simulation(args: argparse.Namespace, work: Path) -> list[Timing]:
    """The truth simulation's own runner, ``--sim-nodes`` nodes per tree; its calls are
    compared through ``calls.tsv.gz``."""
    timings, baseline = [], None
    for workers in args.workers:
        sim_out = work / f"sim-w{workers}"
        command = (
            sys.executable, "-m", "tests.truth.simulation", "--workers", str(workers),
            "--nodes", str(args.sim_nodes), "--out", str(sim_out), "--commit", args.commit,
        )  # fmt: skip
        wall, cpu = run_all([command], 1)
        with gzip.open(sim_out / "calls.tsv.gz", "rt") as handle:
            rows = handle.read().splitlines()
        match = "baseline" if baseline is None else f"{len(set(rows) ^ set(baseline))} differ"
        baseline = baseline if baseline is not None else rows
        timings.append(Timing("sim", workers, workers, len(rows) - 1, wall, cpu, match))
        print(
            f"sim           w={workers:<3} {len(rows) - 1:5} samples {wall:8.1f} s wall", flush=True
        )
    return timings


def timed_main(times_out: str, argv: list[str]) -> None:
    """Run as a child: ``evehap`` on ``argv`` with a timer on each phase's function, no
    profiler (which doubles the time), and each sample's ``Classifier.classify`` timed
    on its own: the first builds the tree's derived tables, so it is reported apart."""
    started = time.perf_counter()
    import evehap.cli as cli  # noqa: PLC0415
    from evehap.core.classifier import Classifier  # noqa: PLC0415

    spent = {"import": time.perf_counter() - started}
    per_sample: list[float] = []

    def timer(name: str, func: Callable) -> Callable:
        def timed(*a: object, **k: object) -> object:
            begun = time.perf_counter()
            try:
                return func(*a, **k)
            finally:
                spent[name] = spent.get(name, 0.0) + time.perf_counter() - begun

        return timed

    def timed_classify(self: Any, *a: Any, **k: Any) -> Any:
        begun = time.perf_counter()
        try:
            return classify(self, *a, **k)
        finally:
            per_sample.append(time.perf_counter() - begun)

    classify: Callable[..., Any] = Classifier.classify
    setattr(Classifier, "classify", timed_classify)  # noqa: B010
    for name, attr in (("startup", "load_run"), ("inputs", "classify_inputs")):
        setattr(cli, attr, timer(name, getattr(cli, attr)))
    setattr(cli, "_write_results", timer("writing", cli._write_results))  # noqa: B010
    begun = time.perf_counter()
    cli.main(argv, standalone_mode=False)
    spent["run"] = time.perf_counter() - begun
    spent["first_sample"] = per_sample[0] if per_sample else 0.0
    spent["later_samples"] = sum(per_sample[1:])
    spent["samples"] = len(per_sample)
    Path(times_out).write_text(json.dumps(spent))


def profile_main(prof_out: str, argv: list[str]) -> None:
    """Run as a child: profile ``evehap`` on ``argv`` (for the function list only)."""
    from evehap.cli import main  # noqa: PLC0415

    profiler = cProfile.Profile()
    profiler.enable()
    try:
        main(argv, standalone_mode=False)
    finally:
        profiler.disable()
    profiler.dump_stats(prof_out)


def profile_workloads(args: argparse.Namespace, out: Path, work: Path) -> list[dict]:
    rows = []
    me = str(Path(__file__).resolve())
    for workload, inputs_for in workload_inputs(args, work).items():
        inputs = inputs_for(1)
        if workload == "bam-pipeline":
            inputs = inputs[:1]  # one process of the pipeline: one BAM
        files = [f for share in inputs for f in share]
        called = work / f"profile-{workload}.tsv"
        argv = ["classify", "-q", "-o", str(called), *options_for(args, workload), *files]
        times, prof = work / f"phases-{workload}.json", work / f"profile-{workload}.prof"
        run_all([(sys.executable, me, "--_timed", str(times), *argv)], 1)
        refuse_if_none_called(workload, len(calls([called])), no_calls([called]))
        run_all([(sys.executable, me, "--_profile", str(prof), *argv)], 1)
        listed = io.StringIO()
        pstats.Stats(str(prof), stream=listed).sort_stats("tottime").print_stats(TOP_FUNCTIONS)
        (out / f"profile-{workload}.txt").write_text(listed.getvalue())
        rows.append(phase_row(workload, json.loads(times.read_text())))
    return rows


def phase_row(workload: str, spent: dict) -> dict:
    """One process's time, by phase: import, startup (``load_run``), the first sample
    (tree tables built), reading (``classify_inputs`` less every sample's scoring), later
    samples' scoring, writing, and the rest (option checks, exit)."""
    scoring = spent["first_sample"] + spent["later_samples"]
    accounted = spent["startup"] + spent["inputs"] + spent["writing"]
    return {
        "workload": workload,
        "samples": spent["samples"],
        "import_s": round(spent["import"], 3),
        "startup_s": round(spent["startup"], 3),
        "first_sample_s": round(spent["first_sample"], 3),
        "reading_s": round(spent["inputs"] - scoring, 3),
        "scoring_later_s": round(spent["later_samples"], 3),
        "writing_s": round(spent["writing"], 3),
        "other_s": round(spent["run"] - accounted, 3),
        "total_s": round(spent["import"] + spent["run"], 3),
    }


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--vcf", type=Path)
    parser.add_argument(
        "--vcf-option",
        action="append",
        default=[],
        metavar="OPTION",
        help="an evehap classify option for the VCF, as --vcf-option=--include-filtered",
    )
    parser.add_argument("--bams", type=Path, help="a directory of BAMs")
    parser.add_argument("--bam-count", type=int, default=100)
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--sim-nodes", type=int, default=0, help="0 leaves the simulation out")
    parser.add_argument("--workers", default="1,4,20", help="comma-separated worker counts")
    parser.add_argument("--no-profile", dest="profile", action="store_false")
    parser.add_argument("--commit", default="unknown", help="the eveHap commit measured")
    args = parser.parse_args(argv)
    args.workers = [int(w) for w in args.workers.split(",")]
    if args.workers[0] != 1:
        raise SystemExit("--workers must start with 1: the other counts are compared with it")
    return args


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["--_profile"]:
        profile_main(argv[1], argv[2:])
        return 0
    if argv[:1] == ["--_timed"]:
        timed_main(argv[1], argv[2:])
        return 0
    args = parse(argv)
    out = args.out
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    started = time.time()
    timings = time_workloads(args, out, work)
    write_tsv(out / "timings.tsv", [t.__dict__ for t in timings])
    phases = profile_workloads(args, out, work) if args.profile else []
    write_tsv(out / "phases.tsv", phases)
    import evehap  # noqa: PLC0415

    run = {
        "command": "python scripts/benchmark.py " + " ".join(argv),
        "evehap_version": evehap.__version__,
        "commit": args.commit,
        "run_utc": datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%d %H:%M"),
        "host": f"{platform.system()} {platform.machine()}, {os.cpu_count()} CPUs, "
        f"Python {platform.python_version()}",
        "minutes": round((time.time() - started) / 60, 1),
    }
    (out / "run.json").write_text(json.dumps(run, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
