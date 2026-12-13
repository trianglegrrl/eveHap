# Benchmark: where real runs spend their time (TASKS.md R1)

Measured on 2026-12-13 on the GCP VM `popmix-fast` (44 cores, Linux x86_64, Python 3.12.3),
otherwise idle, with eveHap 1.3.1 at commit `66ebed1` and `scripts/benchmark.py` from that
commit. The command is in `run.json`; it took 5 hours.

## Inputs

All public, all already on the VM from the validation runs, so nothing was fetched:

- **VCF:** the 1000 Genomes phase 3 chrMT VCF, `ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz`
  (2,534 samples, 206,142 bytes, sha256 `ab1a8264…4a74c726`; `../1kg-phase3/MANIFEST.tsv`).
- **BAM:** the first 100, by name, of the 500 deep 1000 Genomes 30x chrM slices of
  `../1kg-nygc` (about 67 MB and 1.7 million reads each; sha256 per slice in
  `../1kg-nygc/slices.tsv`).
- **FASTA:** the golden set, `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz` (129 samples).
- **Simulation:** `python -m tests.truth.simulation --nodes 20`, every cell (4,000 samples).

## Wall clock

Each worker is one `evehap classify` process, as Nextflow and Snakemake run it. At 4 and 20
workers the calls were compared with the 1-worker run: 0 differ in every workload.

| Workload | 1 worker | 4 workers | 20 workers |
|---|---|---|---|
| VCF, split by samples | 16.2 s | 4.8 s | 3.2 s |
| 100 BAMs, one process each (pipeline) | 3,377 s | 861 s | 194 s |
| 100 BAMs, split between processes | 2,990 s | 805 s | 182 s |
| Golden FASTA, split by records | 48.8 s | 18.0 s | 7.7 s |
| Simulation slice (its own runner) | 1,672 s | 459 s | 142 s |

## One process, by phase

From `phases.tsv`, a run with a timer on each phase and no profiler. The first sample's
scoring builds the tree's derived tables, so it is the per-process tree cost.

| Workload | Import and startup | Tree tables (first sample) | Reading | Later scoring | Total |
|---|---|---|---|---|---|
| Startup only (rCRS) | 0.4 s | 3.7 s | 0.1 s | 0 | 4.3 s |
| VCF, 2,534 samples | 0.4 s | 2.0 s | 11.8 s | 1.7 s | 16.0 s |
| One BAM | 0.4 s | 3.8 s | 30.8 s | 0 | 35.1 s |
| 100 BAMs in one process | 0.4 s | 3.8 s | 2,979 s | 12.0 s | 2,995 s |
| Golden FASTA | 0.4 s | 3.8 s | 32.1 s | 12.5 s | 48.8 s |

## What it shows

- **BAM:** reading is 88% of a deep BAM, about 30 s. Per the profile (`profile-bam-pipeline.txt`),
  about 17 s is pysam's `count_coverage` (`_count_coverage`) and about 12.5 s the indel passes
  (`_read_indels`, `_region_reads`); the reads are walked three times. Caching the tree (R2)
  saves 3.8 s of 34, about 1.1 times faster.
- **VCF:** the whole 2,534-sample file takes 16 s; reading it is 11.8 s of that.
- **FASTA:** reading, which aligns each record, is two thirds of the time.
- **Every process** spends about 3 s of CPU, on 44 threads, loading numpy, which Biopython's
  aligner and parasail import: numpy's OpenBLAS starts a thread per core as it loads.
  `/usr/bin/time` gives 0.25 s wall and 3.3 s user for `import evehap.cli`, 0.19 s user with
  `OMP_NUM_THREADS=1` or `OPENBLAS_NUM_THREADS=1`. It costs little wall clock on an idle
  machine, but every process pays it, BAM and VCF too. This first read 4.5 s and blamed
  parasail's OpenMP; L18 found numpy's OpenBLAS (`import numpy` alone: 3.3 s user, 0.06 s with
  `OPENBLAS_NUM_THREADS=1`) and fixed it.
- The `cpu_s` column in `timings.tsv` includes those 4 s per process.

`profile-<workload>.txt` lists the 30 functions with the most time of their own under cProfile,
which roughly doubles the time; take shares from it, not seconds.
