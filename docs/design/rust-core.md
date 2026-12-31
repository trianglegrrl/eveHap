# A Rust core for eveHap: design

Draft 3, 2026-12-30. Not approved. Draft 2 (2026-12-28) was reviewed and the review
challenged; this draft takes in what survived, listed next. Two steps are built: the
packaging step, R11, and the scorer piece, R12 ("Done as R12", below), which is proved on a
Mac and not yet reviewed or timed on the VM.

## Changes from draft 2

1. Steps A and B are no longer plans: R3 to R10 are done and R9 has measured the result.
   The Evidence section now holds what was done and what R9 found. R2, the tree cache, was
   dropped by the owner and is no longer a plan item.
2. The order of the Rust pieces changed. Draft 2 put the scorer last, "only if Mitotree's
   width needs it". On one core both halves of a run, reading and classifying, are each
   slower than Haplogrep 3's whole run, so both need work. A time budget per input kind is
   added and the order follows from it.
3. What `--workers` does and does not close is stated with its measured time and memory.
4. The scorer piece is specified against today's code (A34, A35, A36, G16, `--workers`).
5. The BAM piece is not yet justified by this note's own rule: no other tool has been timed
   from reads. A pilot timing comes first.
6. Draft 2 said no Python change helps BAM. That was wrong; a Python step is added.
7. A reader-level proof is required before the BAM piece's Python is removed.
8. Packaging names each wheel and the job that builds and tests it, under K10's rule.
9. A `rust-version` floor in `Cargo.toml`, since `rust-toolchain.toml` binds rustup only.
10. A section on what "equal" means for the scorer piece.
11. Two open questions for the owner, undecided then. Both were answered on 2026-12-30
    ("Answered earlier", 6 and 7; `TASKS.md` R11).

Kept from draft 2, found sound by the review: a whole input in and a whole result out across
the boundary; plain Python, not numpy, on the VCF path; one `abi3-py311` wheel a platform; a
packaging-only release first; a piece's old Python removed in a commit of its own.

## Summary

After the Python fixes eveHap is level with Haplogrep 3 on one sample and 3.8 to 6.9 times
behind it on a file, on one core, with less than half its memory
(`validation/results/benchmark/r9/README.md`). Reading and classifying each cost more than
Haplogrep 3's whole run, so no single piece brings a file within the 2.0.0 margin. The plan:

1. A packaging-only release: the workspace and an extension that does nothing.
2. The scorer piece, used by every input kind.
3. FASTA reading, the largest single cost measured.
4. VCF reading.
5. BAM reading only after two things that are Python or measurement, not Rust: a cheaper
   count in Python tried on a real deep BAM, and one pilot timing of another tool from reads.

Python work remains beside the Rust: the part of classification that is not the node scorer.

## What is already decided

All in `TASKS.md`, tasks R1 to R10 and K10.

- **R1 (owner, 2026-12-12):** "a Rust engine ships in 1.x, wheels for Linux and macOS only".
  Its "at least 3 times faster end to end" and its "Python stays the reference
  implementation" were both replaced on 2026-12-28, below.
- **The margin (owner, 2026-12-28, under R9):** a Rust piece ships where it is needed to bring
  that kind of input within the 2.0.0 margin of the fastest other tool (`GOAL.md`), with 0
  calls that differ. The margin's figure is fixed in the method log before the benchmark is
  locked; `GOAL.md` gives 10% as a working figure, not a decision.
- **Old Python (owner, 2026-12-28, under R9):** a piece's Python may be removed once Rust has
  replaced it.
- **A packaging-only release candidate (owner, 2026-12-29, under R9)** may go to TestPyPI
  before any Rust piece is ready; the tag push is still asked for when it is ready.
- **R2, the tree cache, is dropped (owner, 2026-12-29, after R9):** "We don't need the tree
  cache". Start-up is 1.8 s after R10, level with Haplogrep 3's. It is not a plan item here;
  `docs/design/tree-cache.md` stays as the record.
- **R3 (owner, 2026-12-29):** reopened, and done as `evehap classify --workers N`.
- **K10 (owner, 2026-12-29):** macOS is tested only for a release, in `release.yml`'s `macos`
  job on the owner's own runner, which is left running. No other job in any workflow may
  run on a Mac or on that runner (`tests/test_workflows.py`).
- **One core (owner, 2026-12-30, under R11):** the 2.0.0 margin is judged on "one core".
  All-core figures are reported beside it.
- **The Mac wheels (owner, 2026-12-30, under R11):** published Mac wheels are built on "my
  runner", in the existing `macos` job of `release.yml`.
- **Packaging first (owner, 2026-12-30, under R11):** "yes, start the packaging-only change".

## Evidence: what was done and what R9 measured

Draft 2's steps A and B are tasks R4 to R10 and R3 in `TASKS.md`, all done on 2026-12-29,
each proved on the standing comparison with 0 calls differing:

| Task | What changed | Measured where the task records it |
|---|---|---|
| R4 | The VCF benchmark passes `--include-filtered` and stops on all no-calls | VCF 534.1 s |
| R5 | Each distinct scored state is looked up once a sample | VCF 545.4 s to 368.7 s |
| R6 | A FASTA piece with no indel skips the aligner | 2,534 records 857 s to 632 s |
| R7 | `_is_insertion` tests for the dot before parsing | `root_tree` 0.75 s to 0.34 s |
| R8 | An ALT's meaning is worked out once a record | VCF 366 and 359 s to 162 and 163 s |
| R10 | The tree's tables are built with one replay a node | one sample 3.27 s to 1.82 s |
| R3 | `--workers N` for a multi-sample VCF | below |

R5's and R6's times were taken while other jobs ran on the machine (`TASKS.md`; R9's README
says they overstate). R7's is a laptop figure. The rest are from an idle machine.

**R9** (`validation/results/benchmark/r9/`): popmix-fast, idle, eveHap at `fbb3ceb`,
Haplogrep 3.3.2, each tool pinned to one core. The trees were not the same and the two tools'
calls were not compared; it is a measurement to choose the next work, not the 2.0.0 benchmark.

| Input | eveHap | Haplogrep 3 | Ratio | eveHap peak | Haplogrep 3 peak |
|---|---|---|---|---|---|
| One sample, HSD | 1.51 s | 1.46 s | 1.0 | 124 MB | 160 MB |
| One record, FASTA | 1.66 s | 1.59 s | 1.0 | 143 MB | 167 MB |
| VCF, 2,534 samples | 143.8 s | 29.9 s | 4.8 | 193 MB | 531 MB |
| Golden FASTA, 129 records | 25.3 s | 6.6 s | 3.8 | 152 MB | 489 MB |
| FASTA, 2,534 records | 505 s | 73.7 s | 6.9 | 158 MB | 525 MB |

Given all 44 cores Haplogrep 3 takes 27.7 s for the VCF, 4.7 s for the golden FASTA and
72.3 s for the large one, with a peak of 1.04 to 1.09 GB. So more cores gain it little on
these files and cost it about twice the memory. eveHap uses one core unless told otherwise.

**BAM.** One deep BAM takes 32.1 s, of which reading is 30.4 s (`phases.tsv`). Haplogrep 3
does not read BAM, and R9 measured no other tool from reads. In `profile-bam-pipeline.txt`,
of 44.7 profiled seconds, `_count_coverage` (`evehap/adapters/bam.py`, pysam's
`count_coverage` with a Python test called for each read) takes 23.1, `_read_indels` 12.8 and
`_region_reads` 4.2. In `profile-bam-batch.txt` (20 BAMs, 882.5 profiled seconds) they take
496.4, 273.9 and 90.7.

**Not measured:** any tool but Haplogrep 3; any tool from reads; Mitotree (the 390 ms a
sample of draft 2 was the scorer before R5, at a simulated width, and is withdrawn); the
phases of the 2,534-record FASTA; `--workers` counts between those listed below.

## The time budget

One core. Phases are from `phases.tsv`, a run that was not pinned and took 155.6 s for the
VCF and 26.9 s for the golden FASTA; the whole runs and Haplogrep 3's are the pinned ones of
`head-to-head.txt`. Start-up is import, start and the tree's tables. The last column is
Haplogrep 3's whole run plus the 10% working margin of `GOAL.md`, which is not yet fixed.

| Input | Start-up | Reading | Node scoring | Rest of classifying | Whole | Haplogrep 3 | Plus 10% |
|---|---|---|---|---|---|---|---|
| VCF, 2,534 samples | 1.6 s | 71.5 s | about 55 s | about 27 s | 143.8 s | 29.9 s | 32.9 s |
| FASTA, 2,534 records | 1.6 s | about 365 s | about 72 s | about 57 s | 505 s | 73.7 s | 81.1 s |
| Golden FASTA, 129 records | 1.6 s | 18.6 s | about 3.7 s | about 2.9 s | 25.3 s | 6.6 s | 7.3 s |
| One deep BAM | 1.7 s | 30.4 s | in start-up | in start-up | 32.1 s | not measured | none |

How the "about" figures were made, and how far to trust them:

- **Node scoring against the rest.** `phases.tsv` gives classifying as one figure (82.4 s
  for the VCF, 6.6 s for the golden FASTA). It is split by the share `_node_scores` has of
  the profiled run: 112.5 of 304.8 profiled seconds in `profile-vcf.txt`, 6.8 of 49.7 in
  `profile-fasta.txt`. A profiler slows small calls more than large ones, so the split is
  an estimate. The rest includes `informative_sites` (18.9 profiled seconds on the VCF), the
  per-sample preparation, ranking and the back-off.
- **The 2,534-record FASTA** has no phase run. Its row is the golden file's rate (144 ms a
  record reading, 51 ms classifying, R9's README) times 2,534. That sums to 496 s against
  the 505 s measured.

What the budget shows:

- **VCF.** Reading alone (71.5 s) and classifying alone (82.4 s) each exceed Haplogrep 3's
  whole run (29.9 s). To come within 32.9 s a sample must cost about 13 ms all in, against
  61 ms today (28 reading, 33 classifying). With reading and node scoring both at zero, the
  rest of classifying and start-up would still take about 29 s. So three things are needed:
  reading, node scoring, and the rest of classifying.
- **FASTA, 2,534 records.** Reading (about 365 s) and classifying (about 129 s) each exceed
  Haplogrep 3's 73.7 s. A record must cost about 32 ms against 195 ms today.
- **Golden FASTA.** Reading (18.6 s) exceeds Haplogrep 3's 6.6 s; classifying (6.6 s)
  equals it.
- **Start-up** is not a target: 1.6 to 1.8 s, level with Haplogrep 3's.
- **BAM** has no comparator, so no target can be set for it yet.

### What `--workers` closes

`--workers N` (`evehap/workers.py`, `docs/design/workers.md`) splits a multi-sample VCF
only. A FASTA, several BAMs, a VCF of one batch and a run with the damage filter are read by
one process. Measured on the VCF, PhyloTree 17, idle machine; memory is the summed peak of
the run's processes (`TASKS.md` R3):

| | Time | Memory |
|---|---|---|
| eveHap, 1 worker | 140.3 s | 188 MB |
| eveHap, 4 workers | 37.8 s | 776 MB |
| eveHap, 8 workers | 20.9 s | 1,465 MB |
| Haplogrep 3, one core | 29.9 s | 531 MB |
| Haplogrep 3, all 44 cores | 27.7 s | 1.08 to 1.09 GB |

So 4 workers are slower than Haplogrep 3 on one core, and 8 are faster than it on all cores
but use more memory than it does there. 2, 20 and 44 workers were also measured (72.0, 11.8
and 11.8 s; 426, 3,400 and 5,050 MB). No count between 4 and 8 was measured, so the count
at which eveHap passes Haplogrep 3 in time, and its memory there, are not known. No measured
count is within the margin on time and on memory together. In CPU seconds eveHap stays
about 5 times behind.

Workers do nothing for a FASTA, so FASTA needs both halves made faster. The margin is judged
on one core (owner, 2026-12-30), so workers do not close it for the VCF either.

## The order of work

From the budget, with the reason for each place.

1. **Packaging only.** No behaviour changes; it proves the build before anything depends on it.
2. **The scorer piece (Rust).** Every input kind pays it: about 55 s of the VCF and about
   72 s of the large FASTA. It has the smallest boundary and an exact test of equality.
3. **The rest of classifying (Python).** About 27 s of the VCF, which alone is close to
   Haplogrep 3's whole run. First candidate, to be measured: `informative_sites`
   (`evehap/core/scorer.py`) asks about every informative state, and `_carried` then asks
   the same again for the same sample. Each such change is a task with the standing proof.
4. **FASTA reading (Rust).** About 365 s of 505 s, the largest cost measured: anchors, the
   chain, the alignment walk and building the profile. Biopython stays for the pieces that
   have an indel unless an exact replacement is proved, so its tie-breaking is not at risk.
5. **VCF reading (Rust).** 71.5 s. R8 found what is left is about 3 microseconds for each
   of 9.9 million record-by-sample steps, and that taking more means reading a record's
   genotypes as one array.
6. **BAM reading:** not placed yet. See "The BAM piece".

After each piece R9's measurement is repeated and this table redrawn; a later piece is
dropped if the kind of input is already within the margin.

## The scorer piece

Specified against `evehap/core/scorer.py` and `evehap/core/classifier.py` as they are now.

**What moves.** The loop over every node in `_node_scores`: for each node `_table_score`,
and the node's evaluated count. Ranking (`score_all`: the sort, `tie_groups` from
`evehap/core/backoff.py`, then evaluated count, path length and name) moves with it or
stays in Python; either way it is compared (see "What equal means").

**What it must reproduce from today's code.**

- **Event-first flags (A34).** Each scored state carries a flag that it is the first state
  of its event, so an insertion or deletion of several bases is evaluated once.
  `_table_score` counts `evaluated` by that flag. The tables passed to Rust carry it.
- **Two scorers (A35).** On a tree whose weights are derived from its own branch counts
  the classifier holds a second, unweighted scorer (`KulczynskiScorer.unweighted`) and
  chooses between them for each sample by read depth (`Classifier._scorer_for`: reads
  whose mean depth is below `WEIGHTS_MIN_READ_DEPTH`). So there are two sets of tables, and
  the choice stays in Python.
- **The node that expects nothing.** `_table_score` scores it by `_reference_evidence`. That
  stays in Python and its result is passed in.

**What stays in Python, after scoring.** The reference-haplogroup fallback (A36,
`_as_reference` in `evehap/core/backoff.py`), the back-off itself, and private insertions in
`extra_mutations` (G16). They read a handful of nodes, not every node.

**Workers.** `frozen_classifier` (`evehap/workers.py`) pickles the classifier before its
first sample and each spawned worker starts from those bytes. A Rust object does not travel
that way. So the classifier holds no Rust object when it is pickled, and each process, the
parent and every worker, builds its own on first use from the Python tables. A test pickles
a classifier that has already scored and checks the copy scores the same.

**The boundary.** In: the tables (for each node its states' places, weights and event-first
flags, with its path length and name) once a process; then for each sample the answers for
every informative state, the sample's weight for each, and the sample's total weight. Out:
every scoring node's score and evaluated count, and the ranked top. Nothing is called per
node from Python.

### Done as R12 (2026-12-30), not yet reviewed

`TASKS.md` R12 has the record; this is what the piece is and what it measured.

**What it is.** `crates/evehap-python/src/scorer.rs` scores every node and ranks them;
`lib.rs` binds it as `evehap._core.Scorer`; `evehap/core/native_scorer.py` is the one module
that calls it. Ranking moved with the scoring: it cost 2.0 ms a sample in Python, and the
whole Rust call, ranking included, takes 1.4 ms. As built, the boundary is:

| | What crosses | When |
|---|---|---|
| In | `_tables()`: each node's name, path length and states (place, weight, event-first flag); the number of informative states; `TIE_TOLERANCE` | once a process, on a scorer's first sample |
| In | `_carried`'s answers, each informative state's weight in the sample, the sample's whole weight, and `_reference_evidence`'s answer where a node expects nothing | once a sample |
| Out | the ranked `(name, score)` list; every node's score (f64) and evaluated count (u64) in the tables' order; each ranked node's index and tie group | once a sample |

The two scorers of a mitoLeaf tree (A35) are two `KulczynskiScorer` objects with their own
tables, so each builds its own Rust object and the choice between them is untouched. A
scorer leaves its Rust object out of its pickled state. No `unsafe`; the GIL is held for
the call; a wrong length, place or type is a `ValueError` or a `TypeError` naming the entry.

**Where it differs from this note.** No `crates/evehap-core`: the scorer is a module of the
one crate, with no Python in it. A second workspace crate would be named in the wheel's
SBOM without a source in `Cargo.lock`, which R11's `check_dist.py` refuses, and R11's tests
hold the workspace to one crate; the release checks were left as reviewed. Moving the file
into a crate of its own is a packaging change for a later task. The engine switch is the
environment variable `EVEHAP_SCORER` (`rust`, the default, or `python`), and CI runs the
fast tier on both engines on one Python version.

**Proved.** Every node's score bits, evaluated count, rank and tie group, Rust against
Python: 37,835,082 node scores, 0 differ (the golden set on rcrs, rsrs, rcrs17 and the
pinned mitoLeaf tree with both its scorers; the fast simulation slice; the 2,534 phase 3
sequences on rcrs and rsrs). Calls, base `faa13f6` against `eb5af2e`: 3,071, 0 differ.

_After the review (2026-12-30):_ that comparison read the node scores and ranks the Rust
engine hands over and not the ranked `(name, score)` list it hands over beside them, which
is what `score_all` returns and a call is made from. The comparison now holds the list to
the Python ranking too (see "What equal means"). On the golden set again: 823,020 node
scores and 821,944 ranked entries on rcrs, 701,115 and 700,137 on rsrs, 701,115 and
700,039 on rcrs17, 0 differ. The simulation, node by node, on the VM at `3d48053`
(200 shards of 200): 80,000 samples, 495,066,930 node scores and 462,711,093 ranked
entries, 0 differ; and row for row against base `faa13f6`: 80,000 calls, 0 differ.

**Measured, on a laptop.** One process on an Apple arm64 laptop that other jobs kept busy
(load average about 20 on 16 cores). These are not the VM's figures and do not replace the
budget above; they show the size of the change. Wall seconds, median of three:

| Input | Before | After | Saved |
|---|---|---|---|
| Golden FASTA, 129 records | 14.02 | 11.91 | 2.1 s, 15% |
| VCF, 150 samples, `--include-filtered` | 5.51 | 3.74 | 1.8 s, 32% |
| FASTA, 2,534 records | 281.8 | 245.5 | 36.3 s, 13% |

By phase, one timed run each (timers on the scorer's methods, no profiler):

| Input | | Whole | Reading and the rest | Per-sample preparation | Reference evidence | Node scores and ranking | `informative_sites` |
|---|---|---|---|---|---|---|---|
| Golden FASTA, 129 | before | 14.8 | 10.0 | 0.5 | 0.2 | 2.5 | 0.1 |
|  | after | 12.3 | 9.9 | 0.4 | 0.2 | 0.4 | 0.1 |
| VCF, 150 samples | before | 5.4 | 2.0 | 0.1 | 0.3 | 2.2 | 0.2 |
|  | after | 3.7 | 2.0 | 0.1 | 0.3 | 0.5 | 0.1 |
| FASTA, 2,534 | before | 287.1 | 206.5 | 9.5 | 4.2 | 45.8 | 2.6 |
|  | after | 249.2 | 210.1 | 9.6 | 4.2 | 5.7 | 2.0 |

**The budget row, as far as laptop figures go.** The budget's "node scoring" (about 55 s of
the VCF and about 72 s of the large FASTA on the VM) was an estimate from a profiler's
share. Timed directly here, node scoring and ranking were 45.8 s of the large
FASTA before and 5.7 s after, so the piece removes nearly all of what it
could. What is left of `score_all` is Python and belongs to "the rest of classifying":
the per-sample preparation and `_reference_evidence`, which on a tree with a node that
expects nothing (every rCRS-rooted tree) walks every informative state for every sample
and is now larger than the Rust call. Both, with `informative_sites`, are the candidates
for step 3. The row is redrawn from the VM run, below.

**Measured, on the VM.** popmix-fast, idle, one core (`taskset -c 4`, R9's core), wheels of
`faa13f6` and `eb5af2e` built there, 2026-12-30. These runs are on rcrs; R9 and the budget
above were measured on rcrs17 at `fbb3ceb`, so the budget's 143.8 s and 505 s are not
like-for-like with the "before" column here, and no rcrs17 run was made. Wall seconds,
median (lowest to highest) of three, before and after alternating:

| Input | Before | After | Saved | Peak memory before | after |
|---|---|---|---|---|---|
| VCF, 2,534 samples, `--include-filtered` | 167.72 (167.12 to 168.29) | 111.10 (111.08 to 111.81) | 56.6 s, 34% | 203 MB | 207 MB |
| FASTA, 2,534 records | 539.35 (538.29 to 539.97) | 473.09 (472.09 to 473.15) | 66.3 s, 12% | 175 MB | 176 MB |
| Deep BAM, HG00102 | 32.14 (31.94 to 32.19) | 32.22 (32.01 to 32.42) | none | 163 MB | 163 MB |

The calls are the same: 5,069 calls before against after, 0 differ, on every TSV column but
`evehap_version`, and the same again with `EVEHAP_SCORER=python`; the nine timed pairs of
files are byte-identical. Haplogrep 3 3.3.2 on the same core the same day: 30.9 and 30.6 s
for the VCF, 73.8 s twice for the FASTA, as R9 found (29.9 s, 73.7 s).

The budget, redrawn on rcrs from one timed run each (timers on the scorer's methods, no
profiler). "Rest of classifying" holds the per-sample preparation, the reference evidence,
`informative_sites` and what else `classify` does:

| Input | | Start-up | Reading | Node scoring and ranking | Rest of classifying | Whole | Haplogrep 3 | Plus 10% |
|---|---|---|---|---|---|---|---|---|
| VCF, 2,534 samples | before | 1.7 s | 72.9 s | 65.9 s | 26.5 s | 167.7 s | 30.7 s | 33.8 s |
| | after | 1.7 s | 72.3 s | 9.5 s | 26.6 s | 111.1 s | 30.7 s | 33.8 s |
| FASTA, 2,534 records | before | 1.7 s | 388.3 s | 84.4 s | 66.1 s | 539.4 s | 73.8 s | 81.2 s |
| | after | 1.7 s | 393.3 s | 11.0 s | 64.2 s | 473.1 s | 73.8 s | 81.2 s |
| Deep BAM, one sample | after | 1.8 s | 30.3 s | in start-up | in start-up | 32.2 s | not measured | none |

Node scoring and ranking fell from 26.0 ms to 3.7 ms a sample on the VCF and from 33.3 ms
to 4.3 ms on the FASTA. After this piece the VCF is 3.3 times its margin and the FASTA 5.8
times. Reading is now 65% of the VCF and 83% of the FASTA, and reading alone is more than
twice the VCF's margin, so neither input can meet it without steps 4 and 5; the rest of
classifying (26.6 s on the VCF) nearly fills the VCF's margin by itself, which is step 3.

**Memory.** The tables are held twice, in Python and in Rust: the peak rose by about
10 MB a process here (190 to 202 MB on the golden set). The Python copy goes when the
Python scorer is removed, if nothing else reads `_tables()`.

## What equal means

For the scorer piece, on every sample of the proof sets and on both engines:

- every node's score is equal by the bits of its f64, not within a tolerance;
- every node's evaluated count is equal;
- the rank order and each node's tie group are equal;
- the list `score_all` returns is equal before it is cut to `top_n`: the same names in the
  same places, each score equal by its bits. The Rust engine builds that list at the
  boundary, apart from the scores and ranks above, so it is compared on its own.

To make that hold:

- Each sum adds in the present order (`_scored_states`' order, TASKS.md G13), one addition
  at a time. None is fused into a multiply-add, vectorised or reordered, and no fast-math
  option is set.
- Weights are computed in Python and passed in as f64. Rust derives none.
- The per-sample preparation stays in Python: `precompute_sample_info`, with the `sum()` in
  `_add_insertion`, and `_carried`. Python's `sum()` does not add floats as a plain loop
  does on every supported version, so it is not re-implemented.
- The division, the 0.5 factor and the clamp to 0 and 1 are done as `_table_score` does them.

## The BAM piece

**Not yet justified.** This note's rule is that a piece ships where it is needed to come
within the margin of the fastest other tool. For reads there is no such figure: Haplogrep 3
does not read BAM and R9 ran nothing else (`r9/README.md`). `GOAL.md` (analysis F, decision
5) says a tool that cannot read reads is run by the route its authors recommend, and both
figures reported. Its rule 8 allows a feasibility run before the method is fixed.

**Before any Rust for BAM, two steps.**

1. **A pilot timing.** One other tool's recommended route from reads, on the deep BAMs R9
   used, on popmix-fast: wall time and peak memory, marked a pilot, no accuracy scored.
2. **A Python step.** Draft 2 said "no Python change removes a per-read loop". That is
   wrong for the largest cost. `_count_coverage` is about half the profiled time of a deep
   BAM, and it counts base by base inside pysam, calling a Python test for each read. The
   review of draft 2 built a numpy prototype (not in the repo) that groups the voting reads
   by start and CIGAR and counts each group at once. It gave equal counts and ran 3.0 times
   as fast on uniform synthetic reads, 1.6 times with mixed CIGARs and 1.4 times with many
   reads filtered. It did not touch the indel passes, was tried on no real deep BAM, and
   its memory was not compared. The step: try it on one real NYGC BAM, with counts equal at
   every position, time and peak memory before and after. numpy on the BAM path must keep
   one thread (`tests/test_aligner_threads.py`); the VCF path still loads none.

Then decide on Rust for BAM with those two sets of figures. If it goes ahead it means
reading BAM and CRAM in Rust in one pass, which brings htslib or a Rust reader into the
build. That choice needs its own design, with CRAM reference handling, elongated contigs
and every refusal eveHap makes today kept.

## Shape, when there is a first piece

As popmix: a Cargo workspace beside the Python package, `crates/evehap-core` and
`crates/evehap-python` (PyO3, stable ABI `abi3-py311`), one extension module `evehap._core`,
maturin as build backend.

- **A packaging-only release first:** the workspace and an extension that exports its
  version and nothing else, sent to TestPyPI as a release candidate and installed back. No
  behaviour changes.
- **The compiler.** `rust-toolchain.toml` pins the compiler for builds that go through
  rustup: CI and the wheels. It does not bind conda-forge's compiler in the Bioconda build,
  nor a user building the sdist with their own. So `Cargo.toml` also states a `rust-version`
  floor, the oldest compiler the build is tested with, and an older one fails with a plain
  message. One CI job builds and tests at the floor.
- **Version:** maturin cannot read `evehap/__init__.py`, and Cargo spells a release
  candidate such as `X.Y.ZrcN` as `X.Y.Z-rc.N`. One source is chosen and the others checked
  against it, as popmix does with a script.
- **To verify:** that maturin builds with the package left at `evehap/` and the manifest
  under `crates/`. _Verified in R11:_ it does, and ships every file under `evehap/` that
  git does not ignore.
- **Errors:** Rust errors become the existing Python exceptions; no input may panic across
  the boundary. Not done in R11, whose module takes no input and raises nothing: it comes
  with the first piece that has an error to report.

**Done as R11 (2026-12-30), not yet released.** Where it differs from the above, with the
reasons in `TASKS.md` R11:

- One crate, `crates/evehap-python`. `crates/evehap-core` comes with the first piece that
  has Rust code to hold.
- The version stays written in `evehap/__init__.py`. `Cargo.toml` and `Cargo.lock` carry
  copies, which tests hold to it; no script.
- No `extension-module` feature of PyO3 as popmix has: PyO3 0.30 deprecates it, and maturin
  tells PyO3 not to link libpython.
- An editable install (`pip install -e .`) puts the whole checkout on its environment's
  import path, where setuptools put the package alone.
- The wheels and the sdist carry `THIRDPARTY-LICENSES`: the licence texts of the crates
  linked in and the Rust standard library's notices (`scripts/thirdparty_licenses.py`).

### The wheels

One `abi3-py311` wheel a platform serves every supported Python. No Windows, as today.

| Wheel | Built and tested in |
|---|---|
| manylinux x86_64 | a new Linux job in `release.yml`, GitHub-hosted |
| manylinux aarch64 | the same job's second leg: a hosted arm64 runner, or emulation |
| macOS arm64 | the existing `macos` job, on the owner's runner |
| macOS x86_64, or one universal2 wheel | open choice, below |
| sdist | the `build` job; installing it compiles the module (README, Install) |

- **Each wheel is tested where it is built:** installed in a new environment, the package
  made read-only, `tests/installed` run from outside the checkout, as the `build` job does
  for the one wheel today.
- **The Mac.** `tests/test_workflows.py` forbids any job on a Mac, or on the owner's runner,
  other than `release.yml`'s `macos` (K10). So the Mac wheel is built and tested inside that
  job, which today only tests. Published wheels may be built there (owner, 2026-12-30:
  "my runner"). As built in R11 the job needs nothing in the user's home: it installs
  uv and rustup itself, each checked against a pinned sha256, under its temp folder, and runs the
  toolchain and the build in an environment made for them (Risks, 3).
- **Intel Macs: an open choice.** Today's pure-Python wheel installs on one. A macOS x86_64
  wheel, or a universal2 wheel in place of the arm64 one, would have to be cross-built on
  the arm64 runner, where it cannot be tested natively. Without it an Intel Mac builds from
  the sdist. Not chosen here.
- **Install-back from TestPyPI.** `check-testpypi` installs the release from TestPyPI on
  Linux x86_64 and runs it; a second leg can do the same on aarch64. An automated
  install-back on a Mac is not possible under K10's rule, since it would be another job on
  a Mac. Either it is done by hand on a Mac for each release candidate, or the test is
  changed on purpose to allow it.
- **Publishing** stays in the `publish` and `publish-testpypi` jobs on a hosted runner,
  which gather every wheel and the sdist as artifacts.

### Files that change

- `.github/workflows/release.yml`: the Linux wheel job; the `macos` job builds as well as
  tests; `build` makes the sdist and checks the version against every wheel; the publish
  jobs gather the artifacts; `check-testpypi` per platform.
- `tests/test_workflows.py`: its tests of the release build, of the installed wheel and of
  the TestPyPI check. K10's tests do not change: the Mac wheel is built in the `macos` job.
- `packaging/bioconda/meta.yaml`: no longer `noarch: python`; a Rust compiler and maturin
  in place of setuptools in the build requirements.
- `tests/test_bioconda_recipe.py`, which holds the recipe to `pyproject.toml`.
- `pyproject.toml` (build backend), `.github/workflows/ci.yml` (jobs for `cargo fmt`,
  `clippy` and `cargo test`, and the build at the `rust-version` floor), the installed-wheel
  and packaging tests, the list of files that carry the version in `AGENTS.md`, a
  third-party licence file for compiled-in crates, and popmix's test that the module under
  test was built from the current sources.

## The boundary

A Rust piece takes a whole input (a file, or a sample's answers and a tree's tables) and
returns a whole result. A piece that would be called per node or per position from Python is
not ported until its caller can be.

## Two implementations

Python is the reference for a piece until its Rust version is proved. An internal switch
selects the engine per piece; the fast tier runs on both in CI, and a differential test
requires equal output. The simulation is run on both engines once per ported piece, on the
VM, not in CI.

_For the scorer (R12):_ the switch is `EVEHAP_SCORER=python`, read when a scorer is made;
the default is `rust`. `ci.yml`'s `test` job runs the fast tier a second time with it on
Python 3.12. The differential test is `tests/test_scorer_engines.py`, over
`evehap/core/scorer_engines.py`, which `scripts/compare_scorer_engines.py` runs on any
input and, in shards, on the whole simulation. The simulation on both engines is still to
run ("Proof"). The Python scorer has not been removed: its review has not happened.

An install whose compiled module is missing does not fall back to the Python scorer,
whatever the switch says: `import evehap` fails with an ImportError that names
`evehap._core` and says to reinstall. The switch set to nothing is the switch not set.

_Decided (owner, 2026-12-28):_ the old Python for a piece may be removed once Rust has
replaced it. Read here as: after the piece's proof (0 calls differ, counts stated) and its
review, in a commit of its own, so the removal can be reverted alone.

## Proof

### For every change, Python or Rust

- Tests first, expected values from an independent source.
- Row by row on every field but provenance, base against branch, counts stated: the truth
  simulation (80,000 calls), the 1000 Genomes VCF and FASTA on three trees, and the AADR,
  HGDP and 1000 Genomes BAMs (15,344 calls in all, `TASKS.md` R3), and the fixtures.
- A run counts only if its samples were called: the comparison states the no-call count.
- Time and peak memory before and after, same machine, idle.
- One reviewer and one challenger per branch.

### For the scorer piece

"What equal means", above, on every sample of those sets, as well as the calls. For the
simulation that is two runs on the VM, and both are needed:

- **Row for row, base against final.** `python -m tests.truth.simulation` at the base,
  `faa13f6`, and at the final commit, each from its own archive and venv, and the two
  `calls.tsv.gz` compared: 80,000 rows, every column. The base is a run of `faa13f6`
  made for this comparison. The committed `tests/truth/simulation/results/calls.tsv.gz`
  is not the base: it was made at `364d33e` (eveHap 1.3.2), and calls have moved on
  purpose since.
- **Node by node, the two engines at the final commit.**
  `scripts/compare_scorer_engines.py --simulation --shard I/N --out DIR` classifies one
  shard of the simulation's batches in one process, both engines compared on every
  profile scored, and writes the shard's tally: samples, node scores and ranked entries
  compared, differences by kind, the engines compared and the engine the calls were made
  with, `$EVEHAP_SCORER`, and the versions of eveHap and of `evehap._core`. `--merge DIR`
  sums the shards and fails if a shard is missing, if the samples are not the grid's
  80,000, if any shard found a difference, failed to classify a sample or compared
  nothing, or if the shards did not all compare both engines and run alike
  (`tests/truth/simulation/engine_shards.py`). The row-for-row run cannot stand in for
  it: a score can differ in a node that is not called.

### For a reader, before its Python is removed

The standing proof compares calls, and a call can stay the same while the profile under it
changes. It is also thin on reads:

- real data has 140 BAMs among the 15,344 calls (`TASKS.md` R6, R8);
- the simulated reads all have mapping quality 60 and flag 0 or 16
  (`tests/truth/bam_writer.py`) and are at most 30x (`tests/truth/simulation/grid.py`);
- CRAM is covered by fixtures only; no validation set and no simulation cell is CRAM.

So a reader piece needs a proof at the reader's level. Required before the BAM piece's
Python is removed: the whole `AlleleProfile`, and the indel counts, equal exactly between
the two engines on

- the 500 1000 Genomes 30x slices (`validation/results/1kg-nygc/`);
- the AADR and HGDP BAMs (`validation/results/aadr/`, `validation/results/hgdp/`);
- some of each converted to CRAM, read with the bundled reference and with one given;
- the CircularMapper fixtures (`tests/fixtures/circularmapper/`), BAM and CRAM;
- generated reads that cover every flag eveHap tests (unmapped, secondary, supplementary,
  duplicate, QC-failed) and both strands, mapping qualities on both sides of the threshold,
  every CIGAR operation, missing base qualities, and reads across the origin.

Refusals are compared too: for every input either engine refuses, the exception and its
message are equal. The FASTA and VCF readers get the same kind of proof on their own sets
(whole profiles equal on the 2,534 records and samples, on three trees where the tree
changes the profile).

## Mitotree

As draft 2: nothing here has been measured on Mitotree, and it is measured only if the
owner's approval allows it to be loaded (`GOAL.md` decision 3). How a Mitotree file is
fetched by URL with a checksum is in `docs/design/tree-download.md`; this note changes
nothing there. Mitotree's width (53,588 haplogroups by its preprint, `GOAL.md`) is a second
reason for the scorer piece, not the reason for it.

## Risks

1. **Believing a run that did nothing.** It happened twice (R1, the first pilot). Guard:
   the benchmark stops on all-no-call output (R4), and every proof states its no-call count.
2. **A budget built on estimates.** The split of classifying is from a profiler. The first
   piece's measured gain replaces it.
3. **Packaging:** platform wheels in place of one pure-Python wheel, and a Mac wheel that CI
   can build in one place only. That place is the owner's own Mac, a machine that keeps its
   state between jobs, and the wheel is a binary that users install. **What is exposed:**
   whatever ran on that machine before, as the runner's user or as anyone who can write to
   its folders, could alter the compiled module in the published wheel, and nothing would
   show: the module is not rebuilt anywhere else to compare, and two builds of it are not
   byte-identical (seen locally: the build's path is in it). **What R11 does about it**
   (`TASKS.md` R11): the job installs its own rustup, checked against a pinned sha256, and
   keeps cargo, the compiler, uv's cache and its Pythons under the job's temp folder; the
   toolchain and the build run under `env -i` with only variables the workflow sets
   (`.github/scripts/clean_env.sh`); the job stops on a cargo configuration above the
   checkout; maturin is taken by hash and `Cargo.lock` is honoured; the wheel is built and
   uploaded before a dev dependency is installed or a test runs; and
   `.github/scripts/check_dist.py` holds every other file in the wheel to the checkout,
   `pyproject.toml` or `Cargo.lock`, and logs each sha256. **What that leaves:** the same
   user, the same disk and the same kernel; a job cannot defend itself from a machine that
   is already compromised. **The alternative,** a GitHub-hosted Mac for the release build,
   which starts clean every time, the owner declined on 2026-12-30 ("my runner"); an
   ephemeral VM or a separate user on her Mac were not considered and are outside R11.
   **What guards the runner** is who can start `release.yml` or push a `v*` tag, since
   either runs the checkout's code there: see `TASKS.md` R11 for what the repository has.
4. **BAM and CRAM in Rust:** a second reader beside pysam, with CRAM references and
   elongated contigs to reproduce.
5. **Two implementations drifting,** guarded as above.
6. **Float equality across compilers and platforms.** The bit-equal test runs on every
   wheel's platform, not on Linux x86_64 alone. _Since R12:_ `tests/installed`, which each
   wheel job runs against its own wheel, compares the two engines node by node on the
   bundled rCRS, a J1c2 sequence and the fixture BAM. It has run on macOS arm64 only so far.

## Open questions for the owner

None. The two that draft 3 asked were answered on 2026-12-30 ("Answered earlier", 6 and 7).
One choice stays open and is not asked here: a wheel for Intel Macs ("The wheels").

## Answered earlier

1. _2026-12-28:_ the 2.0.0 margin replaces "3 times faster".
2. _2026-12-28:_ a ported piece's Python may be removed once Rust has replaced it.
3. _2026-12-29:_ R3 is reopened (and since done).
4. _2026-12-29:_ a packaging-only release candidate may go to TestPyPI before any Rust piece.
5. _2026-12-29:_ R2 is dropped.
6. _2026-12-30:_ **On how many cores is the 2.0.0 margin judged?** "one core". On one core
   eveHap is 4.8 times behind on the VCF; with 8 workers it is ahead of Haplogrep 3 on all
   cores in time and behind in memory. The recommendation she answered was to judge on one
   core and report all cores beside it: one core is what a pipeline job gets, it is the only
   comparison that holds for FASTA and BAM, and it does not trade time against memory.
   `GOAL.md` analysis F now says so.
7. _2026-12-30:_ **May published Mac wheels be built on the owner's own runner, in the
   existing release job?** "my runner". K10 put the Mac tests there; the alternative was one
   GitHub-hosted Mac job for releases, which K10's test in `tests/test_workflows.py` forbids,
   and K10 was decided because GitHub's macOS queue cancelled jobs. That test stays as it is.
8. _2026-12-30:_ "yes, start the packaging-only change". It is `TASKS.md` R11.

## Review record

Draft 1, 2026-12-28: one adversarial reviewer, one challenger. Six items in: three held,
three corrected, none wrong outright; four sub-claims cut; one finding added. Taken in by
draft 2.

Draft 2: reviewed, and the review challenged. The findings that survived are the eleven
changes listed at the top. This draft has not itself been reviewed.
