# R9: eveHap after the Python fixes, beside Haplogrep 3

popmix-fast (c3-highcpu-44, 44 cores, 88 GB), idle, 2026-12-29. eveHap 1.3.2 plus R4 to R8
and R10, commit `fbb3ceb`. Haplogrep 3.3.2 on OpenJDK 21.0.13, started as its script starts it
(`-Xmx10G`). A short measurement to choose the next work, not the 2.0.0 benchmark: eveHap ran
on its PhyloTree 17 tree (`--tree-type rcrs17`) and Haplogrep 3 on `phylotree-fu-rcrs@1.3`,
which are not the same tree, and the calls of the two tools were not compared.

## Inputs

All public. The VCF and the golden FASTA are those of `../README.md`. The 2,534-record FASTA
is the 14 parts of the validation set's `work/1kg-phase3/fasta` joined into one file. One
sample: the first golden record as FASTA, and one hand-written HSD line of seven
polymorphisms. BAMs: the first 20 and the first 100, by name, of the 1000 Genomes 30x chrM
slices, copied from the bucket to local disk for the run and deleted after it.

## One core each

`head-to-head.txt` has every run. Each tool pinned to one core (`taskset -c 4`), timed by
`/usr/bin/time`; repeats agreed within 2%. Peak memory is the largest resident size.

| Input | eveHap | Haplogrep 3 | eveHap / Haplogrep 3 | eveHap peak | Haplogrep 3 peak |
|---|---|---|---|---|---|
| One sample, HSD | 1.51 s | 1.46 s | 1.0 | 124 MB | 160 MB |
| One record, FASTA | 1.66 s | 1.59 s | 1.0 | 143 MB | 167 MB |
| VCF, 2,534 samples | 143.8 s | 29.9 s | 4.8 | 193 MB | 531 MB |
| Golden FASTA, 129 records | 25.3 s | 6.6 s | 3.8 | 152 MB | 489 MB |
| FASTA, 2,534 records | 505 s | 73.7 s | 6.9 | 158 MB | 525 MB |

Given all 44 cores Haplogrep 3 takes 0.6 s for one record, 27.7 s for the VCF, 4.7 s for the
golden FASTA and 72.3 s for the large one, with a peak of 1.04 to 1.09 GB. eveHap uses one
core however many it is given (505 s pinned, 508 s not). Haplogrep 3 does not read BAM.

## eveHap by workers

`timings.tsv`, from `scripts/benchmark.py`: one `evehap classify` process a worker. At 4 and
20 workers the calls were compared with the 1-worker run: 0 differ in every workload.

| Workload | 1 worker | 4 workers | 20 workers |
|---|---|---|---|
| VCF, split by samples | 157.2 s | 40.2 s | 10.3 s |
| 20 BAMs, one process each | 685.7 s | 192.9 s | 49.9 s |
| 20 BAMs, split between processes | 648.4 s | 175.1 s | 50.1 s |
| Golden FASTA, split by records | 26.7 s | 9.1 s | 3.9 s |

100 BAMs one process each, 20 at once: 179.0 s (194 s in R1).

## One process, by phase

`phases.tsv`. The first sample's scoring builds the tree's tables.

| Workload | Import and startup | Tree tables (first sample) | Reading | Later scoring | Total |
|---|---|---|---|---|---|
| Startup only | 0.3 s | 1.3 s | 0.1 s | 0 | 1.8 s |
| VCF, 2,534 samples | 0.3 s | 1.3 s | 71.5 s | 82.4 s | 155.6 s |
| One BAM | 0.3 s | 1.4 s | 30.4 s | 0 | 32.1 s |
| 20 BAMs in one process | 0.3 s | 1.4 s | 647.4 s | 1.3 s | 650.3 s |
| Golden FASTA, 129 records | 0.3 s | 1.3 s | 18.6 s | 6.6 s | 26.9 s |

## What it shows

- **Start-up** is 1.8 s, level with Haplogrep 3's own start, and 4% of a deep BAM. On these
  figures a tree cache (R2) would bring no input kind nearer the fastest other tool.
- **VCF:** 28 ms a sample reading and 33 ms scoring, both once a sample, so workers share
  both: 4 processes already take 40 s and 20 take 10 s, against Haplogrep 3's 28 to 30 s.
  In CPU seconds eveHap stays about 5 times behind.
- **FASTA:** reading (the alignment) is 144 ms a record and scoring 51 ms; a FASTA sample
  shows every position, so its scoring costs more than a VCF sample's. 6.9 times behind on
  one core.
- **BAM:** reading is 95% of a deep BAM, unchanged by any fix so far; nothing here measures
  another tool on BAM.
- **Memory:** eveHap's peak is 124 to 193 MB on every input; Haplogrep 3's is 160 MB for one
  sample and about 0.5 GB on the files, about 1 GB when it has every core.
- The 2,534-record FASTA takes 505 s on an idle machine. The 876 to 959 s recorded under R5
  and R6 were taken while other jobs ran on the machine, so they overstate it. The 592 s of
  the 2026-12-28 pilot is still not accounted for: R5 and R6 cut the loaded-machine time by
  a third between them, which from 592 s would give about 390 s, not 505 s. The pilot's
  conditions (tree, pinning, what else ran) were not recorded, so it cannot be compared.
