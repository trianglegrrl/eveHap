# A Rust core for eveHap: design

Draft 3, 2026-12-30. Not approved. Draft 2 (2026-12-28) was reviewed and the review
challenged; this draft takes in what survived, listed next. Two steps are built: the
packaging step, R11, and the scorer piece, R12 ("Done as R12", below), which is proved on a
Mac and not yet reviewed or timed on the VM. The FASTA piece was measured and designed
("The FASTA piece") and that design reviewed and challenged on 2026-12-31. What was built
from it is the Python-only option, R13, proved on a Mac and not yet reviewed or timed on the
VM; the Rust reader is `TASKS.md` R14 and waits for a budget redrawn from that timing.
Step 3 of the order of work, the rest of classifying, was measured and built in Python as
R15 on 2026-12-31 ("The rest of classifying"), proved on a Mac, reviewed, and timed and
proved on the VM ("The budget, measured"): neither input meets its target yet. No Rust
piece was designed for it, for the reasons given there.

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

Added since, 2026-12-31:

12. "The FASTA piece": FASTA reading timed step by step, three options with what each
    would save, and the design of the one recommended. Nothing is built.
13. "The FASTA piece" after its review and the review's challenge ("After the review:
    Python first"): the step table was distorted by garbage collection; the Python-only
    option was mis-estimated, and is now built and proved as R13; the order is Python
    first, then A39, then Rust decided on a redrawn budget (R14); and build step 1 proves
    less than it said.

14. "The rest of classifying": what `classify` does for a sample outside the node scores,
    timed step by step, what R15 changed in Python, what is left, and why no Rust piece is
    proposed for it.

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
3. FASTA reading, the largest single cost measured: in Python first (R13, done), then in
   Rust if the budget redrawn after it still asks for it (R14).
4. VCF reading.
5. BAM reading only after two things that are Python or measurement, not Rust: a cheaper
   count in Python tried on a real deep BAM, and one pilot timing of another tool from reads.

Python work remains beside the Rust: the part of classification that is not the node scorer.

**The plan to the 2.0.0 targets** (2026-12-31, after the owner's ruling R-255) is `TASKS.md`
R16, and its measurements are "The parity profile" below. It changes steps 3 to 5: the VCF's
reading is made cheaper in Python with pysam kept (R17), the aligner stays Biopython's and is
given smaller pieces (R18), and Rust takes a FASTA record's plan only (R14).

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
   _Done as R15 (2026-12-31):_ measured, and it was three passes over the
   informative states, not two, and for a complete sequence ten passes over its 16,569
   observations beside them. Both are now one. See "The rest of classifying".
4. **FASTA reading, in Python first and then in Rust.** About 365 s of 505 s, the largest
   cost measured: anchors, the chain, the alignment walk and building the profile. Most of
   it was object-making and garbage collection that Python can avoid: R13 did that, with
   whole profiles equal ("After the review: Python first"). Then A39, so that the C-tract's
   spelling is changed in one reader and not two. Then the Rust reader, R14, decided on the
   budget redrawn from R13's VM run; Biopython stays for the pieces that have an indel
   unless an exact replacement is proved, so its tie-breaking is not at risk.
   _Redrawn (2026-12-31, R16):_ Biopython is 17.3 s of the 43.1 s of reading that R13 left
   on the laptop. It is C and is not ported (owner, R-255); closer cuts give it a tenth of
   the cells (R18). R14 is the record's plan alone, 18.3 s of Python ("The parity profile").
5. **VCF reading (Rust).** 71.5 s. R8 found what is left is about 3 microseconds for each
   of 9.9 million record-by-sample steps, and that taking more means reading a record's
   genotypes as one array.
   _Redrawn (2026-12-31, R16):_ not Rust. 99% of those steps are a cell that says only
   "reference"; not visiting them, in Python with pysam kept, took reading from 28.4 s to
   1.0 to 2.0 s in a prototype on the laptop (R17, "The parity profile").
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
| Out | every node's score (f64) and evaluated count (u64) in the tables' order; each ranked node's index and tie group; four byte strings and no object a node (R21: until then also the ranked `(name, score)` list, which `evehap/core/ranking.py` now makes pair by pair as it is read) | once a sample |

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

## The rest of classifying

Step 3 of the order of work, done as R15 (2026-12-31) in Python. `TASKS.md` R15 has the
record and the proof; this is what was measured, what was built, what is left and why no
Rust piece is proposed for it. Every figure but those of "The budget, measured" is from
one process on an Apple arm64 laptop that other jobs kept busy (load average 14 to 20 on 16
cores), so indicative. Base `f668c16`, after R12 and R13.

### What a sample cost outside the node scores

Timers round each function `classify` calls once or a few times a sample, none round
anything called for a state, a position or a node, no profiler, and the garbage collector
timed by `gc.callbacks` and taken out of the step it ran in. The 2,534 phase 3 records
(sha256 `6df01302...`) and a 150-sample 1000 Genomes VCF with `--include-filtered` (sha256
`fb01188d...`; the 2,534-sample VCF is not on the laptop), on rcrs. Seconds for the run and
milliseconds a sample:

| Step | FASTA before | | FASTA after | | VCF before | | VCF after | |
|---|---|---|---|---|---|---|---|---|
| The sample's weight and its answers for every informative state | 7.90 | 3.12 | 1.77 | 0.70 | 0.15 | 1.00 | 0.01 | 0.07 |
| Reference evidence | 4.01 | 1.58 | 0.42 | 0.16 | 0.25 | 1.64 | 0.02 | 0.15 |
| `informative_sites` | 1.69 | 0.67 | 0.31 | 0.12 | 0.13 | 0.86 | 0.02 | 0.11 |
| Node scores and ranking, the Rust call | 3.77 | 1.49 | 3.83 | 1.51 | 0.19 | 1.29 | 0.18 | 1.23 |
| Every observation read for the mixed sites, the private variants and the depths | 10.28 | 4.05 | 3.83 | 1.51 | 0.00 | 0.03 | 0.00 | 0.02 |
| The profile as scored: placeholder, tree notation, hotspots | 2.60 | 1.03 | 0.82 | 0.32 | 0.07 | 0.44 | 0.03 | 0.18 |
| The back-off walk | 1.19 | 0.47 | 1.18 | 0.47 | 0.06 | 0.40 | 0.06 | 0.40 |
| Building the result | 1.89 | 0.75 | 0.67 | 0.26 | 0.09 | 0.60 | 0.03 | 0.21 |
| The minor-allele summary | 0.16 | 0.06 | 0.14 | 0.06 | 0.00 | 0.01 | 0.00 | 0.01 |
| The collector, inside `classify` | 2.93 | 1.16 | 1.46 | 0.58 | 0.11 | 0.76 | 0.11 | 0.74 |
| Once a run: the tree's tables | 0.54 | | 0.55 | | 0.54 | | 0.54 | |
| `classify` | 36.95 | 14.58 | 14.99 | 5.91 | 1.60 | 10.64 | 1.01 | 6.75 |
| The whole run | 80.3 | | 58.9 | | 3.55 | | 2.96 | |

The VCF's milliseconds a sample carry the once-a-run 0.54 s spread over 150 samples: without
it `classify` is 7.0 ms a sample before and 3.1 after. Each step alone, with no run round
it (12 samples as scored, the best of 30 passes): `classify` 11.8 ms to 4.4 ms for a
complete sequence and 6.2 ms to 2.5 ms for a VCF sample; `score_all` 5.5 to 2.5 and 4.0 to
1.6. So the run's figures are not the collector's, as R13's were: it took 2.9 s of 37.0
inside `classify` before, and what it freed was 11 objects in the golden set's run.

What the table showed, step by step, and whether the cost was the work or avoidable:

- **The same question three times.** `_carried`, `informative_sites` and
  `_reference_evidence` each asked the sample about every one of the 5,068 informative
  states: 15,200 calls of `called_allele` a sample, with a weight looked up by a string
  made for each state each time. Avoidable: the states and their weights are the tree's,
  and nearly every answer is the reference's.
- **Ten passes over the observations.** A complete sequence has 16,569 of them, nearly all
  the reference's own (R13 shares them, so they are the same objects in every record).
  Each was asked whether it is a variant three times (`precompute_sample_info` twice,
  `get_variants`), whether it is mixed three times (`mixed_site_counts` twice,
  `mixed_site_list`) and for its depth four times (`mean_depth` three times,
  `low_depth_positions`), and the whole dictionary was sorted once and copied three times
  (`read_placeholder_base`, `read_in_tree_notation`, and `exclude_hotspots` for the 97% of
  records that show a hotspot). Avoidable but for one reading and the one copy that
  changes something.
- **Per tree, done per sample.** The 13 hotspot polys were parsed twice a sample, and the
  reference was searched for its placeholder, 16,569 characters, once a sample.
- **The scores copied to read one.** Every node's score (6,372 pairs) was made into a
  dictionary to look up the called node's, and into a list to take the first five
  alternatives.
- **The work itself:** the back-off walk (0.47 ms), the evidence of the path and the
  branch, and the Rust call.

### What R15 built

All in Python, inside the existing flow; no result field changes (`TASKS.md` R15, 11,131
calls on every field, 0 differ).

1. **One pass for the informative states** (`evehap/core/state_answers.py`). What depends
   on the tree alone is worked out once a scorer: each state's position and place, the
   states at each position, the answer of a position read as the reference, each state's
   weight and the sum of them all. A sample is then read only where it has something to
   say: its observations, the positions it marks unobserved and its insertions. The scores,
   the count of informative sites and the reference evidence are read from that one set of
   answers. A VCF sample's pass fell from 0.75 ms to 0.03 ms alone, and a complete
   sequence's from 0.45 to 0.40: it is observed at every informative position, so each is
   still looked up.
2. **One reading of the observations** (`evehap/core/profile_facts.py`): the variants, the
   mixed sites and the depths, taken once when the profile is as it will be scored and
   handed to the six readers. The facts name their profile and a reader given another
   profile's refuses them. Nothing is kept on the profile.
3. **Copies only where something changes,** the hotspot polys parsed once, the
   placeholder found once, and the scores read without being copied.

Each sum is the same additions in the same order: the reference evidence adds the weights
in the informative states' order with `functools.reduce(operator.add, ..., 0.0)`, which is
a loop of `+=`, and not with `sum()`, which compensates for rounding since Python 3.12.
The sample's weight is added in position order, as before.

**Two checkouts, not a switch.** R12 and R13 each kept the old path behind an environment
variable. R15 does not: the changes are inside a dozen functions of one flow, so an old
path would mean each of them twice, and what R15 replaces has no engine of its own to
select. The state-by-state function the passes replaced, `_carries_state`, is still in the
scorer (the back-off asks it for one state at a time), and the tests hold the new pass to
it for every state; the whole result is held to a checkout of the base.

### What is left, and why

Of the 5.9 ms a sample left in `classify` for a complete sequence (3.1 ms for a VCF
sample without the once-a-run tables):

| Left | FASTA, ms | VCF, ms | Why |
|---|---|---|---|
| The Rust call | 1.51 | 1.23 | R12's piece, not this step's |
| The collector | 0.58 | 0.74 | For a sequence 0.54 ms of it runs inside the Rust call, as the list of ranked nodes is made. The VCF's figure has the once-a-run tables' share in it |
| Reading the observations once | 1.51 | 0.02 | Three passes over 16,569 Python objects. Alone they take 1.0 ms |
| The answers | 0.64 | 0.04 | One lookup for each of the 4,650 informative positions |
| The back-off walk | 0.47 | 0.40 | The walk itself: a branch's states asked for node by node |
| The profile as scored | 0.32 | 0.18 | The tree's indel clusters, each read from the sample |
| Reference evidence, informative sites | 0.28 | 0.26 | 5,068 additions in order, in C |
| Building the result | 0.26 | 0.21 | |

Tried and not kept: the three questions answered on each observation and kept there
(`functools.cached_property`, as `major_allele` is). A pass then takes 0.2 ms, not 0.3 to
0.5, but an observation that keeps a second value costs 320 bytes more: 5.3 MB for a
sample read from a BAM, whose observations are its own.

### No Rust piece for this step

The order of work expected one: "`_reference_evidence` walking every informative state for
every sample is the likely candidate". Measured, it is not worth a boundary:

- **Reference evidence** is 0.16 ms a sample now, 0.4 s of the 2,534 records. In Rust it
  would save at most that, and the answers would have to carry a second list of 5,068.
- **The answers and the reading of the observations** (2.2 ms of a complete sequence) read
  Python objects, a profile's `AlleleObservation`s. Rust cannot read them without each one
  crossing the boundary, which is the per-position call the boundary rule forbids. Their
  cost is in what a profile of a complete sequence holds, 16,569 objects of which about 40
  differ from the reference. A VCF's profile holds only the differences and these steps
  cost it 0.06 ms. That is a question for the FASTA reader's design (R14), whose reading
  is already "the columns that differ": whether the profile it makes can hold them the
  same way. It changes what `AlleleProfile` is for every reader of one, so it is a design
  of its own and is not proposed here.

**What a Rust step could take next is inside R12's call,** and it is not designed here
because it has not been measured from inside. From outside, one sample on the rCRS tree:
the call takes 1.19 ms with the collector off and 1.37 ms with it on, and in the run 1.49
ms with 0.54 ms of collection beside it. Making the list of 6,372 ranked `(name, score)`
pairs takes 0.1 to 0.2 ms of that when timed alone in Python; `evehap._core.rank` on 6,372
entries takes 0.71 ms, its own conversion of them included. So ranking every scoring node
is a large part of the call, and `classify` reads from the ranking only the first tie
group, the called node's score and the first five other nodes. Before any design: timers
inside `Scorer.score` for the conversion of the two lists, the scoring, the ranking and
the building of the list. The whole of it bounds the gain at 2.0 ms a sample, 5.1 s of the
2,534 records here.

### The budget, measured

**Measured on the VM** (2026-12-31): popmix-fast, one core (`taskset -c 4`), base `f668c16`
and R15 at `215e590` in turn, three times, the median; rcrs. The base holds R12 and R13, so
its column is also the first VM time of R13's reader in this note.

| Input, rcrs | Base `f668c16` | R15 `215e590` | Peak memory | Haplogrep 3 plus 10% |
|---|---|---|---|---|
| VCF, 2,534 samples | 110.17 s (109.80 to 110.86) | 89.38 s (88.95 to 89.48) | 230 MB and 233 MB | 33.8 s |
| FASTA, 2,534 records | 163.80 s (163.76 to 164.06) | 123.51 s (123.40 to 123.53) | 220 MB and 221 MB | 81.2 s |

R15 took 20.8 s off the VCF and 40.3 s off the FASTA. **Neither meets its target yet:** the
FASTA is 1.5 times it and the VCF 2.6 times. The TSV of base and branch is the same bytes in
each of the 6 pairs, 2,534 calls each, 0 differ; the truth simulation's `calls.tsv.gz` has
the same sha256 at both commits (`4e5e58c9...`, R12's and R13's too), 80,000 calls, 0
differ. The commits on the branch after `215e590` change the engine comparison and tests
only and were not timed.

**The estimate it replaces,** made on the laptop before that run. After R12 the VM's
`classify` outside the node scores was 64.2 s for the 2,534 records and 26.6 s for the
2,534-sample VCF ("Measured, on the VM"); here, at the base, it was 33.2 s for the records
and 5.8 ms a VCF sample (10.5 ms there), so the VM takes 1.9 and 1.8 times as long. R15
saves 22.0 s of the records here and 3.9 ms a VCF sample, which at those ratios is about 42
s of the FASTA run there and about 18 s of the VCF's: the VCF's 111.1 s would be about 93 s
against a target of 33.8 s (measured: 89.38 s, 20.8 s saved). R13's reader had not been
timed there, so the FASTA's whole was not estimated.

### R20: a profile read where it differs

Built 2027-01-01 on `differs-only`, in Python (`TASKS.md` R20 has the proof and the
planted faults). "What is left" above names the two steps that read all 16,569 observations
of a complete sequence: the profile's facts and its answers for the tree's states. Both
readers of such input give every profile the same objects for the rCRS's own base (R13 for
FASTA, R22 for HSD), so `shared_observations.differences` finds the positions where a
profile is not the reference by identity, in one pass of C loops (`map`, `compress`,
`frozenset.difference`), and the two steps read those positions alone. The answers start
from the table's own answers for the rCRS, `StateTable.assumed`, which the table says it
may be used for (`rcrs_read`).

Nothing is kept on the profile or the scorer: the positions are found again each time a
profile's facts are read, so no place that copies, filters or rewrites a profile has
anything to keep true, and a profile that shares nothing is read in full as before. The
variant that kept a list on the profile was faster in the prototype (4.2 s against 2.0 s)
and was rejected: five of six faults planted in the list's upkeep passed every check.

No Rust: the walk was tried in a scratch crate for the design and was slower than the C
loops Python already has (0.45 ms a profile against 0.39 ms), the reference counting
costing as much as the loop. On a busy laptop the 2,534 records went from 29.2 s to 26.1 s
as FASTA and from 11.9 s to 9.7 s as HSD (medians of three); the VM figures are for the
R16 end verification.

## The FASTA piece

Phase A of R13 (2026-12-31): measured and designed, nothing built. `TASKS.md` R13 has the
record. Every figure here is from one process on an Apple arm64 laptop that other jobs kept
busy (load average 16 to 24 on 16 cores), so the figures are indicative: the shares are
what matter. Where a VM figure is given it is the laptop's times 1.86, the ratio of the two
machines on this input (reading 393.3 s on the VM against 211.7 s here; whole 473.1 s
against 256.2 s), and is marked as an estimate.

### After the review: Python first

Added 2026-12-31. The design below was reviewed and the review challenged (see "Review
record"). Four things changed, and R13 was redrawn as the Python-only option; the rest of
this section is kept as it was written, with a note where a figure is corrected.

1. **The step table was distorted by garbage collection.** About a third of the run's CPU
   was the collector walking the loaded tree: each record made 16,569 new objects, which
   set off full collections, and their cost fell on whichever step was running (93.3 s of
   273.0 s CPU in the challenger's run, 36.8 ms a record). `placements_across_codes` is
   about 7.9 ms a record measured with no tree in memory, not 23.9: about two thirds of its
   60.5 s was the collector. So the shares in "What reading costs today" are not the costs
   of those steps. Freezing the heap (`gc.freeze()`) showed it and is not the fix: it acts
   on the whole process, which other programs import, and once the objects are no longer
   made it gains nothing.
2. **Option (c) was mis-estimated.** "About 85 s, not built" was 2.4 + 20.0 + 38.7 + 4.2 +
   16.9 + about 3, which took the anchors and the chain as untouchable in Python. A
   prototype read the 2,534 records in about 49 s. Built as R13 it is 41.2 s
   against 194.9 s, below.
3. **The order is now (c), then A39, then Rust** decided on a redrawn budget. (c) brings
   most of the gain on complete genomes with no second reader, so A39 is written once.
   (c) does not reach the target alone, so the case for Rust is not removed: it is
   re-measured.
4. **Build step 1 proves less than it said** ("The build, test first"). A finished profile
   has lost how its insertions were found: `_add_insertions` has already joined them,
   dropped them or marked their anchors unobserved, and an inserted `Y` after 570 survives
   only as unknown anchors 570 to 573. A reading taken from a finished profile and put
   together again can therefore be equal without ever exercising "join" or "mark". The
   reading has to come from the reader's own walk. R13's walk (`fasta_profile._walk`) now
   gives exactly that: the columns that differ and the insertions in record order.

**What R13 built** (`TASKS.md` R13 has the record and the proof). The reader is in
`evehap/adapters/fasta_profile.py`; the one it replaces is kept as the reference behind
`EVEHAP_FASTA=reference` ("Two implementations").

- The reference's own observations are made once a process and shared, read-only, by every
  profile; a record makes an observation only at a column where it differs.
- Only those columns are read, by the rule the reference reader has for every column.
- Deletions are placed and mixed sites looked for only in a record that has one, since
  only a column that differs can hold either.
- The chain's anchors are found without a list for every stretch, and the chain is not
  searched for where the anchors already rise.
- Placement cuts each stretch of the record out and looks it up once (it did so twice
  for a stretch found, three times in all) and measures each different start once, not
  each anchor. The design's review did not ask for these two; they are equal by
  construction and small: see the table of steps.
- The record with a letter whose upper case is two letters (the sharp s) is refused by the
  same check as before. The prototype dropped it and read such a record one position on.
  _Since B22 (2026-12-31):_ such a letter is one character in both readers
  (`evehap/core/letter_case.py`), and the record is read as with any other letter outside
  ASCII; the check stays.

One process, timers and no profiler, the 2,534 records on rcrs, the real command writing
TSV and JSON, median of three runs taken in turn with the base, on the same busy laptop
(indicative):

| | Base `0010449` | R13 `edfd478` |
|---|---|---|
| Whole, wall | 240.6 s | 82.3 s |
| Whole, CPU | 240.1 s | 82.1 s |
| Reading | 194.9 s | 41.2 s |
| Parsing the file | 2.3 s | 2.4 s |
| `classify` | 39.0 s | 38.0 s |
| Garbage collection, CPU | 81.6 s | 4.7 s |
| Peak memory | 215 MB | 227 MB |

Each replaced step against its replacement, alone, with no tree in memory (12 of the
records, the best of five passes, milliseconds a record):

| Step | Reference reader | Fast reader |
|---|---|---|
| The walk, placing deletions and the profile (`_extract_variants_from_alignment`) | 22.80 | 0.71 |
| The chain's anchors | 6.54 | 2.02 |
| The chain | 1.95 | 0.31 |
| Placement's scans of both strands | 3.05 | 2.51 |
| The agreeing anchors | 1.96 | 0.86 |
| The count of differences, a record of the reference's length | 0.64 | 0.15 |

What is left of reading, by timers on 300 of the records with no tree in memory, 16.6 ms a
record: Biopython's alignment of the pieces 6.9 ms; placement 3.1 ms (the scans of both
strands and the turned copy); the chain's anchors 2.2 ms; the cuts 1.4 ms; the agreeing
anchors 1.0 ms; the walk 0.4 ms; the chain 0.3 ms; the test of each piece 0.2 ms; the
shared observations, the profile and the rest about 1 ms. So about 40% of what is left is
inside the aligner, and a third is three scans of the record's 16,550 stretches.

**The gain is for complete genomes.** Milliseconds a record by how the record was made
(`tests/fasta_records.py`, three records a kind, each read twice by each reader in turn,
the rcrs tree in memory; the median):

| Record | Reference reader | Fast reader |
|---|---|---|
| A tree node, with its real indels | 53.0 | 17.4 |
| A tree node with 5 substitutions | 54.9 | 13.2 |
| The rCRS | 57.4 | 8.5 |
| Reverse complement | 53.1 | 7.8 |
| Ambiguity codes | 54.4 | 9.2 |
| A code beside a deletion | 70.7 | 27.3 |
| `-` in place, the rCRS's length | 57.4 | 9.5 |
| N in runs | 35.1 | 7.4 |
| A tree node with `force_alignment` | 68.4 | 29.1 |
| Rotated | 69.4 | 31.1 |
| Start trimmed by 1 to 40 bases | 77.6 | 23.2 |
| Cut short by 200 bases | 72.1 | 26.7 |
| Tandem duplication | 81.9 | 49.9 |
| Written twice | 112.2 | 67.8 |
| 5 kb fragment | 127.7 | 111.0 |
| Control region, across the origin | 184.3 | 179.8 |
| HVS-I | 75.1 | 73.3 |
| Not mtDNA (refused) | 129.6 | 129.4 |
| `U` for `T` | 1,590 | 1,695 |
| 30% N, base by base | 1,889 | 1,837 |

A fragment is aligned with the reference's ends free, in one table of its length times the
reference's (83 million cells for 5 kb), and a record with no anchors (`U` for `T`, a genome
masked base by base) in one table of the whole: that time is Biopython's and no change to
the Python round it reaches it. A rotated or cut genome gains from the walk, and its
junction (`fasta_junction.junction`, 10 ms of its 31 ms) is left as it was.

### R14: the record's plan in Rust

Design of 2026-12-31, on `20383b1` (after B22, R18, R19 and R21). **Reviewed and challenged
the same day; not built.** The lead's verdict: the same plan is first made with less work in
plain Python (`TASKS.md` R25), and this design is the fallback. "Review record" has the
tally, and R14 in `TASKS.md` what was found.
It replaces "The boundary", "What stays in Python, on purpose", "The switch" and "The
build, test first" below, which were drawn for a whole reader in Rust; those are kept as
written. The aligner stays Biopython's (owner, R-255), and the walk and the profile stay
R13's Python.

**What a plan is.** Everything the reader decides about a record before a base is
aligned: which strand it is on, where the reference is started for it or where a complete
genome is cut, whether it is aligned at all, where the alignment is cut, and which pieces
have one best alignment with no gap. Today that is six passes in Python over a record's
16,550 stretches or its 16,000 anchors, a tuple each.

#### The boundary

```python
class FastaPlanner:                      # evehap._core, one a process
    def __new__(cls, reference: str, constants: tuple[int, ...], codes: bytes) -> Self: ...
    def plan(self, record: bytes, force: bool, reverse: bool | None) -> tuple[
        int,                    # kind: 0 planned, 1 "judge the strand" (nothing below holds)
        int, int,               # anchors found on the strand given, and on the other
        bool,                   # reverse: read the record turned
        int,                    # rotation: the reference index the reference is started at
        int,                    # cut: the index a complete genome is cut at, or -1
        bool,                   # align: False is the position-by-position reading
        list[tuple[int, int]],  # cuts: (record index, reference index), what `cuts` gives
        bytes,                  # one byte a piece: 1 where it has one ungapped optimum
        int,                    # paths: a bit for each branch taken (the proof, below)
    ]: ...
```

| | What crosses | When |
|---|---|---|
| In | The rCRS as text, and the reader's constants from the Python modules that define them: `ANCHOR_LENGTH`, `MIN_ANCHORS`, `INDEL_SLACK`, `COMPLETE_GENOME_SLACK`, `SPLIT_SPACING`, `CUT_RUN`, `GENOME_COPIES`, `UNGAPPED_MAX_MISMATCHES`, `NAIVE_DIFF_THRESHOLD`, and the ambiguity codes | once a process; again if a constant has changed (a test that sets `SPLIT_SPACING`): the index is 0.6 ms to build |
| In | The record, upper-cased by `letter_case.upper_case`, one byte a character (below); `force_alignment`; the strand if Python has judged it, else `None` | once a record; twice for a record with fewer than `MIN_ANCHORS` anchors |
| Out | The tuple above: nine numbers and flags, about 33 pairs, 34 bytes | once a record |

- **Held in the object:** the reference's bytes and one table, each 20-base stretch of the
  circular reference to its starts (16,569 entries, under 1 MB). Both of Python's indexes
  come from it: a stretch with one start on the circle is a placement anchor
  (`fasta_placement._anchor_index`); for the reference started at `rotation`, a stretch
  with exactly one start that does not run over the new end is a chain anchor
  (`fasta_alignment._unique_stretches` of the rotated text), at that start less `rotation`.
  Python builds a second dictionary for each rotation; Rust does not.
- **No float crosses, and nothing is hashed for equality.** A stretch is 20 letters of
  `ACGTN` (the reference holds one `N`, at 3107) at 3 bits a letter: a 60-bit key that is
  the text, not a digest of it. A stretch holding any other byte has no key and matches
  nothing, as in Python.
- **Rust raises nothing for a record.** Every refusal stays where it is, in Python, with
  its words: `_check_unanchored_length` and `_judged_reverse` ("does not look like human
  mtDNA ..."), `_check_pieces` ("too costly to align ...", from the cuts returned),
  `_align_piece`. Rust raises `ValueError` only for a caller's mistake (a reference that is
  not `ACGTN`, a wrong number of constants), and nothing panics across the boundary.
- **Code.** `crates/evehap-python/src/fasta_plan.rs`, no Python in it, with its own
  `cargo test`s; bound in `lib.rs` as `scorer.rs` is; `evehap/_core.pyi`.
  `evehap/adapters/native_fasta.py` is the one module that calls it
  (`tests/test_rust_extension.py` then allows two importers). No new crate: `Cargo.lock`
  and `THIRDPARTY-LICENSES` do not change.

#### What it replaces, and what stays

| Python, at `20383b1` | With the plan |
|---|---|
| `fasta_placement._found_anchors` (178), twice a record | Rust |
| `fasta_placement.place` (190): the strand by the counts, no anchors, complete genome or not | Rust; `reverse_complement` (150) is called once more in Python, for the text of a turned record |
| `_cut_genome` (219), `_rotation` (348), `_agreeing` (359), `_with_near_starts` (376), `_crosses_origin` (388), `_distance` (399) | Rust |
| `fasta_alignment.anchor_chain` (174), `_lone_anchors` (211), `_without_copies` (224), `_alone` (233), `_chain` (247), `_longest_chain` (257) | Rust |
| `fasta_alignment.cuts` (152) | Rust |
| `FASTAAdapter._needs_alignment` (197), `_count_naive_differences` (181), `fasta_profile.differing_bases` (101) | Rust |
| `fasta_alignment._has_one_ungapped_optimum` (104), 57,837 pieces | Rust, a byte a piece; Python still asks `ends == NO_FREE_ENDS` first |
| `_check_unanchored_length` (242), `_judged_reverse` (277), `_local_score` and parasail | Python, unchanged: Rust answers "judge" with the two counts, Python judges and asks again with the strand |
| `FASTAAdapter._profile` (451), `_cut_genome_profile` (483): the strip of end Ns from a record too long, the order of the steps, `fragment`, the warnings | Python, reading the plan where they called the functions above |
| `fasta_alignment.align` (77): the loop over the pieces, `_check_pieces`, `_free_ends`, `_align_piece` (Biopython) | Python, given the cuts and the bytes |
| The walk, the junction, the profile (`fasta_profile`, `fasta_junction`, `fasta_columns`), parsing (`fasta_reading`) | Python, untouched |

The Python functions in the first seven rows are not removed: they are the `fast` reader,
which the plan is held to.

**The switch.** `EVEHAP_FASTA` gains `rust`, which becomes the default; `fast` (R13's
reader, today's default) and `reference` (the reader before R13) stay. The plan is held to
`fast`, since both make the same decisions by the same rules and `fast` is already held to
`reference`. `ci.yml`'s second run of the fast tier sets `EVEHAP_FASTA=fast` where it sets
`reference` today; `reference` is still run by `tests/test_fasta_engines.py`, which names
its readers. There is no fallback without the compiled module and none is added: `import
evehap` already fails with `native_scorer.NOT_BUILT`, whatever a switch says.

#### What it costs today, and what is expected

Timers round the functions, own time, the collector timed apart, one process, the 2,534
records on rcrs on the laptop (load 16 to 22), `20383b1`. The run is 40.05 s: reading
28.61 s, classifying 10.88 s.

| Step the plan takes | Seconds | ms a record |
|---|---|---|
| The stretches looked up, both strands (`_found_anchors`) | 6.31 | 2.49 |
| The chain's anchors (`_lone_anchors`) | 4.65 | 1.84 |
| The cuts (`cuts` itself; 32 cuts a genome since R18) | 2.99 | 1.18 |
| The agreed start (`_agreeing`) | 2.72 | 1.07 |
| The chain (`_chain`) | 0.98 | 0.39 |
| `place`, `_cut_genome`, `reverse_complement` themselves | at most 0.6 | 0.2 |
| Whether to align (`_needs_alignment` itself, `differing_bases`) | 0.45 | 0.18 |
| R6's test of a piece (`_has_one_ungapped_optimum`) | 0.42 | 0.16 |
| **Sum** | **19.1** | **7.5** |

What reading keeps: Biopython 4.13 s (2,813 pieces), the position-by-position reading of
702 records 1.22 s, the walk and the profile of the 1,832 aligned 1.63 s, parsing 0.92 s,
and the collector, 1.38 s in reading, some of it for the tuples above.

**Rust, measured.** A throwaway of 190 lines outside the repository (standard library
only, no Python in it) makes the plan of the 2,534 records in 1.9 s, or 3.9 s with the
standard library's own hash; 0.75 to 1.5 ms a record. Its plans were held to the `fast`
reader's, field for field and cut for cut: the 2,534 records, the golden 129 and 516
generated records of 43 kinds (86 cut genomes, 55 rotated, 36 turned, 43 that Python must
judge and that have no plan to compare): 3,136 plans, 0 differ (_corrected by the review:_
3,179 as first written counted the 43). It had one fault first, kept here because the build must not
repeat it: see "no anchor" below. Not in it: the byte a piece, the crossing, and a record
with a letter outside ASCII.

| The 2,534 records | Laptop, run | On the VM, by the whole run's ratio of 2.21 |
|---|---|---|
| Today (`20383b1`) | 40.0 s | about 88 s, to be replaced by the figure being taken; target 81.2 s |
| R14 alone: 19.1 s becomes 2 to 4 s | 23 to 25 s | 33 to 38 s less |
| R20 alone: `profile_facts` 2.97 s and `state_answers` 1.19 s lose about 4.0 s (R20's own estimate, no prototype) | about 36 s | about 9 s less: within the target by 2 s if the 88 holds, which an estimate cannot promise |
| Both | 19 to 21 s | 42 to 47 s less |

R14 reaches the target alone with room; R20 alone only if the VM figure is under about
89 s. R20 changes what an `AlleleProfile` is for every reader of one and has no prototype;
R14 has one and changes no Python object.

#### Where Python's behaviour has to be reproduced exactly

Each is a `cargo test` and a generated record.

1. **Of two starts as common, the first seen.** `_agreeing` takes
   `Counter(starts).most_common(1)`: the start with the highest count and, of two with the
   same count, the one whose first anchor comes first in the record. Rust counts into a
   table that keeps each start's first index and takes the highest count, then the lowest
   first index; never the order of a hash map. Pinned by
   `test_of_two_starts_as_common_the_first_seen_is_the_one_agreed_with`; four test records
   tie today.
2. **The cut of a complete genome** is `min(agreeing, key=distance from the middle)`: of
   two as near, the first in record order. Rust replaces its choice only for a strictly
   smaller distance.
3. **The strand:** turned only if the turned record has strictly more anchors; as many
   reads as given.
4. **The chain.** Where the reference indices already rise, all the anchors; else
   `_longest_chain` as it is written: `bisect_left` on the tails (a strict rise, so two
   anchors at one reference index never chain), the later anchor replaces the tail of its
   length, and the chain is read back from the last tail. The same loop, not another
   longest-increasing-subsequence that could return a different chain of the same length.
5. **A copy of the genome.** `_alone`: a stretch that recurs in the record is an anchor
   only if every recurrence is 1 or 2 genomes away within `COMPLETE_GENOME_SLACK`; looked
   at only when two found stretches share a reference index, as `_lone_anchors` does.
6. **"No anchor" is not an index.** `cuts` asks whether `(i + t, r + t)` is in the chain
   for `t` from -60 to 60; `r + t` is negative near the reference's start, and Python's
   set then says no. The throwaway marked "no anchor here" with -1 and took a cut at
   reference index 59 that Python refuses (one of 516 generated records, a genome written
   twice). The mark must be a value no index can take.
7. **Whole numbers as Python's.** `%` of a negative number is not negative (`rem_euclid`):
   `(ref - i) % length` and `_distance`. `i + middle - last < SPLIT_SPACING` skips and
   `len(sample) - (i + middle) < SPLIT_SPACING` ends the loop. All indices are `i64`.
8. **Characters, not bytes.** A plan's numbers are character positions in the record,
   which Python then uses on its own `str`. Python hands over
   `upper_case(record).encode("ascii", "replace")`: B22's upper case keeps the length, and
   every character outside ASCII becomes one `?`, so byte `i` is character `i`. Rust
   refuses nothing and decodes nothing. A `?` is in no table, which is what such a letter
   already is: no base, no code, a break in a stretch, a mismatch in a piece, a difference
   in the count. Checked over every code point: each is one byte, and the two letters
   whose upper case is ASCII (U+017F `S`, U+0131 `I`) are handed over as that letter, as
   Python reads them.
9. **The turned strand.** Python complements the record as written and then upper-cases
   it; Rust complements the upper-cased bytes with the upper-case half of `_COMPLEMENT`.
   The two agree for every code point (checked, 0 differ). `U` complements to `A`, and
   `A` to `T`: a record with `U` for `T` has no anchor as given and may have some turned.
10. **Codes, lower case, N, gaps.** Lower case is upper-cased before anything. An IUPAC
    code, `-` and `.` break a stretch; an `N` breaks it unless the reference has its `N`
    there. In the count of differences a code or an `N` is not one (`AMBIGUITY_CODES`,
    passed in), a `-`, a `.` and a `?` are.
11. **Short and empty records.** Under 20 characters there is no stretch: 0 anchors on
    both strands, so "judge"; Python's checks run as today and the second call plans a
    record with no anchors: no rotation, aligned because its length is not the
    reference's, no cuts, one piece. An empty record the same.
12. **A long record.** Python holds a list of every stretch; Rust keeps only the anchors
    found and rolls the key, so a record of `MAX_RECORD_BASES` takes less memory than
    today, not more.

Dictionary and sort order matter nowhere else: the plan's lists are in record order, and
the profile's order is made in Python as before.

#### A39

A39 no longer has to come first. The order was made for a reader whose walk was in Rust,
so that the C-tract's spelling would be changed in one walk. Here the walk, the scores and
the profile stay in Python, and A39 lives there: `309.1CT 310C` comes from the aligner's
scores inside one piece (one gap of two and a mismatch cost less than two gaps) and from
how the walk spells the gap. The plan only says where the pieces end, and a cut lies in
the middle of 140 bases equal to the reference, which a C tract with an insertion is not.
Two places where A39 could still reach the plan, both covered: if it changes the scores,
`UNGAPPED_MAX_MISMATCHES` is derived from them in Python and passed in; if it changes
where a cut may lie, Python's `cuts` changes and the comparison fails until Rust follows.
Either order works; whichever is second reruns the comparison.

#### The proof

`evehap/adapters/fasta_engines.py` gains the third reader and a comparison of plans:
`fast`'s plan is read off its own functions (`place`, `_needs_alignment`, `cuts`,
`_has_one_ungapped_optimum`), and every field of Rust's must equal it. A plan that differs
is a difference even where the profile comes out equal.

**Every line of the Rust side is reached.** `paths` has a bit for each branch of
`fasta_plan.rs` that a record can take (turned; no anchors; a complete genome read as
given, or cut; a fragment across the origin; a tie between starts; stretches that recur,
copies and not; the chain searched; each reason to align; a cut skipped for its spacing,
for its run, and the loop ended; a piece passed and not). The comparison tallies them over
the generated records and a test fails if a bit is never set; a bit that no record can set
is a branch to delete. Lines outside a counted branch are straight-line code that every
record runs. `cargo llvm-cov` is not installed here; see the end verification.

Quick tier (R-262), at hand-back:

1. Tests first: the plan comparison failing with no `rust` reader; each rule above as a
   `cargo test` with its value worked by hand.
2. Plans and whole profiles, `rust` against `fast`: the 2,534 records and the golden 129
   on rcrs, and the generated records, 12 of each kind with the slow kinds, which hold the
   classes R14 records (gap characters in place and in a record of another length, `U`,
   `force_alignment`, a code beside a deletion, letters outside ASCII and B22's letters
   whose upper case is longer), and records under 20 bases, empty and all `N`. Every path
   bit set. Refusals equal by type and message.
3. CLI, base against branch row by row on every field but provenance: the 2,534 on rcrs,
   the golden set on rcrs, rsrs and rcrs17; R19's 42 odd and broken files with stdout and
   stderr compared.
4. `cargo fmt`, `clippy -D warnings`, `cargo test`; the fast tier once on the default and
   the FASTA test files with `EVEHAP_FASTA=fast` and `reference`.
5. Laptop timing before and after, one run each, and the timers' table again.

Left for the R16 end verification: the simulation on both readers and its hash; whole
profiles on rsrs, rcrs17 and mitoLeaf inputs; the fast tier whole on each reader; line
coverage of `fasta_plan.rs` by `cargo llvm-cov` if the owner allows the tool (a developer's
tool, not a dependency); the wheels' own comparison (`tests/installed`) on Linux and
Python 3.11 to 3.14; time and peak memory on the VM, medians of three.

#### Risks, and what stops the build

- **A wrong plan moves calls.** It decides the strand and the cuts. Held by the plan
  comparison on every record of every set, before any profile is looked at.
- **A rule copied nearly.** The throwaway's one fault was of this kind and one record in
  516 showed it. The generated records must set every path bit, and the rules above are
  tests of their own.
- **Two copies of the rules** until `fast` is removed: a change to `cuts` or `place` has
  to be made twice. The comparison runs in the fast tier, so the second copy cannot be
  forgotten silently.
- **The saving is an estimate for the VM.** Measured on the laptop only.

The build stops and reports, without choosing, if: a plan differs and the `fast` reader's
answer looks like a fault of its own; a path bit cannot be set by any record; the laptop
run after the build is not at least 10 s shorter; or anything needs a crate.

**Estimate.** 150 minutes to hand-back, range 110 to 240: about 350 lines of Rust with
their tests, 80 of binding, 200 of Python, 400 of tests, and 25 minutes of machine time for
the proof. The basis is R12 (107 minutes for 971 lines of Rust and a new boundary) and
this session's three tasks (B22, R18 and R19: 41, 22 and 19 minutes each with their
proofs); the plan's rules are already written once, in the throwaway.

### R25: the same plan with less work, in Python

Built 2026-12-31 on `fasta-less` in place of R14, after R14's review. Not reviewed. The
reference reader is untouched; only the `fast` reader changes, and only in how much it does
to reach the same plan.

**Three facts about the rCRS**, each a test in `tests/test_adapters/test_fasta_plan.py`:
all 16,569 of its 20-base stretches occur once on the circle; none is the reverse
complement of one; and turning a character and raising its case give the same result in
either order, for every character. `fasta_placement.stretches_sound` checks the first two
for the reference in use, once a process; where they do not hold (another reference), the
reader runs as before R25.

| | Before | With R25 | Why it is the same |
|---|---|---|---|
| The turned strand | every record is turned and its 16,550 stretches looked up again | not where at least half of the record's windows are anchors as given (and at least `MIN_ANCHORS`) | a window and the same window turned are a stretch and its reverse complement, so not both anchors: the two strands' anchors sum to no more than the windows, the turned strand has no more than half, and as many reads as given |
| The chain's anchors (`_lone_anchors`) | the record's stretches cut out and looked up a third time, against the reference as started for it | the placement's anchors, shifted by the reference's start, less those that run over its end (`_placed_anchors`) | every stretch of the circle occurs once, so the text started anywhere holds each stretch that does not run over its end, once |
| A run of 121 anchors (`cuts`) | a set of the chain's 16,000 tuples, and 121 lookups at each candidate | the anchors 60 places before and after are 60 bases away in both (`_cuts_by_ends`), and the candidates too near the last cut are stepped over | a chain rises by at least one in the record and in the reference from each anchor to the next |
| The agreeing anchors (`_agreeing`) | a start worked out, modulo the genome, for each anchor | the anchors counted by the difference of their indices, and the handful of different differences brought onto the circle (`_agreeing_by_start`) | the same count, in the same order of first sight |

**What is passed, and what is not kept.** `fasta_placement.placed` returns the placement
and the anchors it found; `FASTAAdapter._profile` hands them to `_needs_alignment` and,
with the reference's start, to `align`, `cuts` and `anchor_chain` as an argument. Nothing
is remembered between records and nothing is keyed on an object's identity. A genome that
was cut gets no anchors: they were found before the cut, and a genome cut at its first
base is the same text against a reference that starts elsewhere (the prototype's fault at
starts 8285 to 8295). `placed` returns none for it, and `_cut_genome_profile` passes none
on. `cuts`, `align` and `anchor_chain` called without anchors, as tests call them on
windows, scan as before.

**Where the half bound is exact.** On the rCRS no record sits at the bound with one more
anchor turned. The longest stretch of the rCRS whose reverse complement is also in it is 16
bases (a palindrome at 7329), and a window that is an anchor as given shares 19 bases with
the next; so between an anchor as given and an anchor turned at least three windows are
anchors on neither strand, and the two strands' anchors sum to at most the windows less
three. The bound could be three lower and is not: half is what the proof gives for any
sound reference. The test for its exact place uses a 500-base reference made for it, which
holds 19 of its own bases turned, one short of unsound: every window of a record can then
be an anchor on one strand or the other.

**The planted faults** are in `TASKS.md` R25, with the test that catches each.

### R26: a place for a base at 3107

Built 2026-12-31 on `fasta-slot`, the one part of R20's design that stands alone (R20 is
held: `TASKS.md`). The reference has no observation at its placeholder N, 3107. A record
with a base there had it added last and its dictionary made again in column order, 1.22 ms
of a record's reading. `_Shared.slotted` is the shared dictionary with every position in
order and None at 3107; a record that spans the whole reference from position 1 and gives
an observation there starts from a copy of it (`_whole_reference`), and is in order as it
is filled. Whether the record fills the place is checked before the copy is taken, so no
profile holds an empty place; every other record, a part or a rotation goes the old way.
The template is built once for a source format, lives as long as `_shared`'s cache, and is
never written to or handed out. The reference reader does not use it.

### What reading costs today

The 2,534 phase 3 records in one file (sha256 `6df01302...`, not in the repository), rcrs,
`rust-fasta` at `8ebf461`, Python 3.12, Biopython 1.89, no parasail (it has no wheel for
this machine). Timers round each function called a few times a record or a piece, none
round anything called for a base, and no profiler. Whole run 256.2 s: reading 211.7 s
(83%), `classify` 40.0 s, start-up, output and the rest 4.4 s. Peak memory 201 MB.

What the records are: all 2,534 are complete genomes on the reference's strand that start
at position 1. None is cut, rotated, turned, a fragment or refused, so `junction`, the end
margins and the local alignment that judges a record with few anchors never ran. 702
records (28%) have the reference's length and are read position by position, with no piece
and no aligner. The other 1,832 are aligned in 15 or 16 pieces each, 29,180 pieces: 25,687
(88%) are taken as they are (R6) and 3,493 go to Biopython, at least one for each of the
1,832 (803 records one piece, 559 two, 352 three, 118 four to seven). Of those 3,493
pieces, 2,240 come back with a deletion, 1,253 with no gap at all and none with an
insertion: these sequences were made from a VCF and hold no insertion.

| Step | Calls | Seconds | Share of reading | Runs as |
|---|---|---|---|---|
| Parsing the file (`_records`): three passes, for the note, the ids and the records | 3 a file | 2.4 | 1.1% | Python |
| Placement: anchors on both strands (`fasta_placement._anchors`) | 5,068 | 14.2 | 6.7% | Python |
| Placement: the rest (`_agreeing`, `_cut_genome`, the turned copy) | 2,534 | 5.9 | 2.8% | Python |
| The chain's anchors (`fasta_alignment._anchors`) | 2,534 | 33.1 | 15.6% | Python |
| The chain (`_longest_chain`) | 2,534 | 5.5 | 2.6% | Python |
| Whether to align, the cuts, the test of each piece | 29,180 pieces | 4.2 | 2.0% | Python |
| Biopython `align()`: the score table of a piece | 3,493 | 16.2 | 7.6% | C |
| Biopython, the first alignment: the traceback | 3,493 | 0.1 | 0.0% | C |
| Biopython `.aligned`, the gapped strings, making the aligner | 3,493 | 0.6 | 0.3% | numpy, Python |
| The walk (`_walk_alignment`), an aligned record | 1,832 | 44.2 | 20.9% | Python |
| Reading position by position (`_extract_variants_naive`) | 702 | 16.2 | 7.6% | Python |
| Deletions: `placements_across_codes` | 2,534 | 60.5 | 28.6% | Python |
| Deletions: `right_align_deleted` and the rest of `_placed_deletions` | 2,534 | 3.6 | 1.7% | Python |
| Building the profile (`_add_calls`, `_add_insertions`, the rest) | 2,534 | 5.3 | 2.5% | Python |
| The junction of a cut genome (`junction`), end margins | 0 | 0 | 0% | Python |
| Reading | | 211.7 | 100% | |

What it shows:

- **The aligner is not the cost.** 16.3 s of 211.7 s (7.7%) is inside Biopython's C code.
  The other 92% is Python run for every base of every record: a record is 83.5 ms of
  reading, of which the aligner is 6.4 ms.
- **A record's 20-base stretches are looked up three times,** once on each strand to place
  it and once more for the chain: 47.3 s (22%), and 58.7 s with the chain and the rest of
  placement.
- **16,569 objects a record.** The walk and the naive reading make one `AlleleObservation`
  for each position (10.9 ms for 16,569 of them, measured alone), nearly all of them the
  reference base. `placements_across_codes` is the largest single step, and not because
  of deletions: its first line asks every one of those new observations for
  `major_allele`, which each works out once and keeps (on one golden record alone, 6.1 ms
  the first time it is asked and 0.4 ms the second). `right_align_deleted` asks the same a
  moment later and takes 1.7 s. _Corrected 2026-12-31:_ 6.1 ms alone against 23.9 ms in
  the run is the garbage collector, not this step: see "After the review: Python first".
- **Calls a record:** three passes over the file, three scans of the record's stretches,
  one chain, 11.5 pieces, 1.4 aligner calls (1.9 for a record that is aligned).

The golden set, the same way (129 records, 15.5 s whole): 38 read position by position, 91
aligned in 1,450 pieces of which 162 went to Biopython; reading 10.6 s, of it 0.7 s in
Biopython's C code and 1.0 s loading Biopython and numpy, once a process.

### Three measurements made for the options

Each is a throwaway outside the repository; none is production code.

1. **The profile from shared observations.** An observation cannot change, so profiles may
   share one. A profile made by copying a dictionary of the reference's observations, one
   a position, dropping the positions not observed and setting the ones that differ took
   0.30 ms a record against 10.9 ms for making them all, and was equal to today's, in the
   same order, on 40 of 40 golden records (28 positions changed a record on average, 1
   dropped).
2. **The rest in Rust.** A Rust program with the standard library's hash map did, for the
   2,534 records: the anchors on both strands, the chain's anchors, the chain, whether to
   align, the cuts, the test of each piece and a pass over every column. 5.6 s (2.2 ms a
   record), three runs within 2%. Its cuts were compared with Python's for the 1,832
   aligned records: 0 differ. Not in it: placing deletions and insertions, the junction,
   the margins and handing the result to Python.
3. **Biopython's aligner, ported.** Biopython's source is installed with it
   (`Bio/Align/_pairwisealigner.c`, 1.89). With these scores it runs `GOTOH_GLOBAL_ALIGN`:
   three states, a trace of every state that ties within `epsilon` (1e-6) at each cell,
   and a first path that takes the match state before a gap in the sample before a gap in
   the reference (`PathGenerator_next_gotoh_global`). A line-for-line Rust port aligned
   the 3,493 pieces: 3,493 alignments and scores, 0 differ. It took 16.9 s, as Biopython
   does (16.2 s): 3.7 ns a cell over 4.54 billion cells. Not covered: a piece with a free
   end (a fragment's first and last), since the set has no fragment, and any insertion.

### The options

Reading is 211.7 s here. "Left" is what reading would take, with the arithmetic; the VM
column is the estimate at 1.86.

| | (a) All of reading in Rust | (b) Rust but for the pieces' alignment | (c) Python only |
|---|---|---|---|
| What moves | Everything after parsing, with a port of Biopython's aligner | Everything after parsing but the alignment of a piece that may have an indel, which stays Biopython | The reader makes shared observations and finds deletions without asking each observation; the anchors and the chain stay as they are |
| Crossings a record | 1 | 1 where no piece needs the aligner (702 of 2,534 here); else 2, with 1.9 Biopython calls between them | none |
| Left, laptop | 2.4 parsing + 5.6 Rust + 16.9 aligner + 0.8 profile = 25.7 s | 2.4 + 5.6 + 16.9 Biopython + 0.8 = 25.7 s | 2.4 + 20.0 placement + 38.7 chain + 4.2 + 16.9 + about 3 = about 85 s |
| Saved, laptop | 186 s (88%) | 186 s (88%) | about 127 s (60%), not built |
| Reading on the VM, estimated | about 48 s of 393.3 s | about 48 s | about 158 s |
| Whole on the VM, estimated | about 125 s | about 125 s | about 235 s |
| Risk to equal profiles | The aligner's choice between equal alignments is ours to reproduce: 3,493 of 3,493 so far, free ends and insertions not yet tried | None from the aligner: it is the same Biopython call. The rest is whole numbers and text, no floats | Low; it changes the Python reader that is the reference |
| New crates | none | none | none |
| Memory | No 16,569 objects a record; a ported aligner holds 2 to 3 bytes a cell as Biopython does (a 4.4 million cell piece: 9 to 13 MB, freed after it) | No 16,569 objects a record; about 2 MB for the reference's two indexes, held once | No 16,569 objects a record |

Notes on the table:

- **(a) is no faster than (b).** The port takes the time Biopython's C takes. What (a)
  buys is that the choice between equal alignments no longer depends on which Biopython is
  installed (`pyproject.toml` asks for `biopython>=1.80`, any later one), and that the
  aligner becomes ours to make cheaper, below.
- **(c) is real but stops at the anchors.** About 127 s of the 186 s is object-making
  that Python can avoid too. It was not built: the 3 s is measurement 1 (0.30 ms a record)
  with a pass over 16,569 columns that makes nothing (0.31 ms), doubled. The 59 s of
  anchors and chain cannot be taken in Python without a second way of finding them, which
  would need its own proof. _Corrected 2026-12-31:_ wrong for the chain's share, and the
  59 s was itself swollen by the collector. (c) is built as R13 and reads the records in
  41.2 s here, not about 85: "After the review: Python first".
- **Crates.** (a) and (b) need only the standard library and `pyo3`, which is already
  there. Looked at and not taken: `flate2` 1.1.10 with `miniz_oxide` 0.9.1 (MIT or
  Apache-2.0, pure Rust; both in this machine's cargo cache) would be needed only to parse
  a compressed file in Rust, and parsing is 1.1%. For the aligner, `bio` (rust-bio),
  `block-aligner` and `parasail-rs` could not be checked here (no network): whatever their
  speed, none promises Biopython's choice between equal alignments, `block-aligner` is
  not exact by design and `parasail-rs` wraps a C library, which the wheels would then
  have to build. Their versions and licences are not confirmed.

**Is the margin reachable by FASTA reading alone? No.** On the VM start-up is 1.7 s and
classifying 75.2 s (11.0 s node scoring, 64.2 s the rest): 76.9 s of the 81.2 s target
before a base is read. That leaves 4.3 s for 2,534 records, 1.7 ms each. With (a) or (b)
the whole is about 125 s, 1.5 times the target, from 5.8 times today. Two more things
would have to move:

1. **The table of a piece.** After (b), 16.9 s of the 25.7 s left is the score table: 1.3
   million cells a piece for an alignment that has one deletion or none (1,253 of the
   3,493 come back with no gap). A band that is proved to hold every best alignment would
   give the same answer from about a twentieth of the cells: at the 3.7 ns a cell measured,
   3.9 million reference bases by 65 cells is about 1 s. That needs the aligner to be
   ours, (a), and a proof of the band in the manner of R6's. Not built, not proved.
2. **The rest of classifying,** step 3 of the order of work, 64.2 s on the VM. With the
   band, reading would be about 10 s here and about 18 s on the VM, the whole about 95 s;
   the last 14 s have to come from there.

### Recommendation

_Replaced 2026-12-31 by the order in "After the review: Python first": (c) first, done as
R13; then A39; then (b) or (a), as R14, on the budget redrawn from R13's VM run. What
follows is the recommendation as it was written._

**(b), built so the aligner is a seam.** It is what the order of work already says. It
takes 88% of reading (about 346 s of 393 s on the VM, estimated), brings the 2,534 records
from 5.8 to about 1.5 times the target, adds no crate, and leaves the one hazard, the
choice between equal alignments, exactly where it is. The pieces are handed to Python as
text and come back as blocks, so replacing Biopython later is a change behind one
function. The aligner port and the band are then a task of their own, after (b) is proved:
measurement 3 says the port is feasible, and the arithmetic above says it pays only with
the band.

### The boundary

_Replaced 2026-12-31 by "R14: the record's plan in Rust", above; kept as written._

A whole record in, a whole reading out. Nothing is called for a base or a stretch.
Parsing stays in Python: it is 1.1% of reading, and it holds the handling of gzip, bytes
that are not text and the record limits, each with its own message.

| | What crosses | When |
|---|---|---|
| In | The reference (rCRS, text) and the reader's constants, from the Python modules that define them | once a process |
| In | A record's sequence; `force_alignment`; the strand, if Python has had to judge it | once a record |
| Out | A plan: the pieces that need the aligner, each as two upper-case texts and which ends are free; or a refusal's kind and numbers; or "judge the strand" with the anchor count | once a record |
| In | For each such piece, the blocks Biopython's `.aligned` gives | once a record that has one |
| Out | A reading (below) | once a record |

- **The object.** `evehap._core.FastaReader`, built once a process on first use from the
  reference and the constants (`ANCHOR_LENGTH`, `MIN_ANCHORS`, `INDEL_SLACK`,
  `COMPLETE_GENOME_SLACK`, `SPLIT_SPACING`, `CUT_RUN`, `GENOME_COPIES`,
  `UNGAPPED_MAX_MISMATCHES`, `MAX_ALIGNED_CELLS`, `NAIVE_DIFF_THRESHOLD`,
  `FRAGMENT_END_MARGIN`, `MARGIN_SEED`, the ambiguity codes). It holds the reference's two
  indexes of 20-base stretches and is never pickled. `plan(sequence, force, turned)` and
  `finish(plan, blocks)`; a record no piece of which needs the aligner is one call, which
  returns the reading.
- **A reading** is plain data: the positions with no observation; the positions whose
  observation is not the reference's, each with its reference base and the record's
  character (a base, `-` or a code); the order of the observations where it is not 1 to
  16,569 (a rotated or cut record); the insertions in record order, each with what
  `_add_insertions` does with it (add, join, mark the anchor unobserved, unknown); each
  deletion's readings where it crosses a code (`deletion_placements`); whether the record
  shows insertions; and the warning codes in order.
- **The profile is made in Python** from the reading and a dictionary of shared reference
  observations (measurement 1): `AlleleObservation` and `AlleleProfile` are not touched,
  and the profile's own `add_insertion`, `add_unknown_insertion` and `mark_unobserved`
  are called as today. An ambiguity code's fractions (`1.0 / len`) are worked out in
  Python: Rust derives no float.
- **Errors.** A refusal comes back as a kind and its numbers and Python raises the
  `InputError` with today's words, from the one function both engines use. A wrong type or
  length is a `ValueError` or `TypeError`; nothing panics across the boundary.
- **Code.** A module of the one crate, `crates/evehap-python/src/fasta/`, with no Python in
  it, bound in `lib.rs`, as `scorer.rs` is. `evehap/adapters/native_fasta.py` is the one
  module that calls it; `tests/test_rust_extension.py` then allows two importers.

### What stays in Python, on purpose

_Replaced 2026-12-31 by "R14: the record's plan in Rust", above; kept as written._

- Parsing the file and choosing the samples (`fasta_reading`, `samples`).
- Biopython's global alignment of a piece that may hold an indel.
- Judging the strand of a record with fewer than `MIN_ANCHORS` anchors: the length checks
  and the local alignment by parasail or Biopython (`_check_unanchored_length`,
  `_judged_reverse`). It ran for none of the 2,534 records.
- A record that holds a character outside ASCII is read by the Python reader whole:
  `str.upper()` can change such a record's length and Rust's upper case is not promised to
  agree. So the Python reader cannot be removed outright; when its removal is proposed,
  what such a record should get is a question for the owner.
- Every message, the profile's classes and the warnings' meaning.

### The switch

_Replaced 2026-12-31 by "R14: the record's plan in Rust", above; kept as written._

_Since R13:_ `EVEHAP_FASTA` exists, with `fast` (the default) and `reference`, the reader
R13 replaced. R14 adds `rust` and says then which Python reader it is held to.

As R12's: the environment variable `EVEHAP_FASTA`, `rust` (the default) or `python`, read
when a `FASTAAdapter` is made; set to nothing it is unset; any other value stops the run.
The Python reader is the reference and is not changed by R13. `ci.yml`'s second run of the
fast tier, which sets `EVEHAP_SCORER=python`, sets `EVEHAP_FASTA=python` too, so the tier
still runs twice. A missing compiled module is an ImportError that says to reinstall,
whatever the switch says.

### What equal means for this piece

For every record of the proof sets, the two engines agree when:

- both refuse it, with the same exception type and the same message; or
- both read it, and every attribute of the two `AlleleProfile`s is equal: `observations`
  as dictionaries and in the same order, each `AlleleObservation` field for field
  (the fractions by `==`); `covered_positions`, `unobserved_positions`,
  `unknown_insertions` and `unknown_insertion_anchors` as sets; `heteroplasmic_sites` and
  `insertions` with their order; `deletion_placements` and `input_warnings` as lists; and
  the flags and `metadata`. No attribute is left out: the comparison walks `vars(profile)`
  and fails on a name it does not know.

Beside the profile, the plan is compared with what the Python reader did: the strand, the
rotation, the cut, the cuts of the alignment and which pieces went to the aligner. A
difference there that leaves the profile equal is still a difference.

The reader is given no tree, so a record's profile is the same on every tree. The trees
enter the proof twice: as the source of sequences to read, and in the calls.

### The proof

`evehap/adapters/fasta_engines.py` holds a run to the above as `scorer_engines.comparing`
does: while it is open every record a `FASTAAdapter` reads is read by both engines and
tallied (records, profiles equal, refusals equal, differences by kind).
`scripts/compare_fasta_engines.py` runs it on any file and prints the counts.
_Since R13_ both exist, for the fast and the reference reader, with the generated records
(`tests/fasta_records.py`) and a count of the records that reach each line of the reader;
R14 extends them to a third reader.

1. **The real sets, profile by profile:** the 2,534 phase 3 records and the golden 129.
   These hold deletions and no insertion, no rotation, no fragment and no refusal, so
   they are not enough alone.
2. **Generated records, profile by profile,** so that every path runs: the sequence of
   every node of rcrs, rsrs, rcrs17 and the pinned mitoLeaf tree, which brings the trees'
   insertions and deletions; and a sample of them rotated, turned, cut to fragments at
   and near the common indels, masked with N in runs and base by base, written with
   ambiguity codes and in lower case, given junk before and after, written twice over,
   and shortened until they have too few anchors. Counts stated for each kind.
3. **Refusals:** each refusal the FASTA tests raise today, the exception and its message
   equal on both engines.
4. **The fast tier on both engines,** as CI will run it, and `tests/installed` holding
   each wheel to the comparison on its own platform.
5. **Calls, row for row, base against final:** the golden set on rcrs, rsrs, rcrs17 and
   mitoLeaf, the 2,534 records on rcrs, rsrs and rcrs17, and the truth simulation, whose
   one FASTA cell, `a_fasta`, is 800 of its 80,000 samples: the cell profile by profile on
   both engines, and the whole simulation row for row on the VM, once.
6. **Time and peak memory** before and after, one core, on the idle VM, and the budget
   redrawn.

### A39

_See "R14: the record's plan in Rust", A39: with the walk left in Python, A39 need not
come before R14._

A39 (open, for 2.0.0) is that eight Cs, T, six Cs is read as `309.1CT 310C` where the
guidelines write `309.1C 315.1C`. That reading comes from the scores, not from a tie: one
gap of two bases and a mismatch cost less than two gaps. R13 must carry it over unchanged,
since it moves no call: the A39 record (rCRS with those two insertions) is in the
generated set, and the proof holds both engines to `309.1CT` and `310C` for it. In Rust
the walk gives each run of gap columns as one event before it is placed, so A39's
respelling has one place to go. Under (b) the scores stay in Python with Biopython, so a
fix by the scores would not touch Rust at all. If A39 is worked while both readers exist
it is written in both and the comparison holds them to each other.

### The build, test first

_Replaced 2026-12-31 by "R14: the record's plan in Rust", above; kept as written._

Each step's test is written and seen to fail before its code.

1. `test:` then `feat:` the reading and the profile made from it, in Python only. A test
   helper takes today's profile apart into a reading; put together again it must be equal,
   attribute by attribute, on the golden set and the generated records. This proves the
   data can carry every profile before any Rust exists. _Corrected 2026-12-31:_ it does
   not prove that. A finished profile has lost how its insertions were found, so the
   helper cannot give the reading's actions and the test can pass without touching "join"
   or "mark" ("After the review: Python first", 4). The Python reader is to emit the
   reading from its own walk; R14 rewrites this step.
2. `feat:` placement, the chain, the cuts and the test of a piece in Rust, with
   `FastaReader.plan`. Tests hold the plan to `place` and `cuts` on the proof sets.
3. `feat:` the walk, the margins, the junction and the placing of deletions and
   insertions in Rust, with `finish`; the switch; `fasta_engines` and its tests, which
   alter one field of a reading at a time and must each be caught.
4. `test:` the generated records and refusals, `scripts/compare_fasta_engines.py`,
   `tests/installed`.
5. `ci:` the second fast-tier run sets `EVEHAP_FASTA=python`; `AGENTS.md`.
6. `docs:` `TASKS.md`, `CHANGELOG.md` and this note, with the counts and the times.

Removing the Python reader is not in R13: a commit of its own after the proof and the
review, as for the scorer, and with the question of records outside ASCII answered.

**Estimate.** 240 to 420 agent-minutes to the laptop proof, then machine time on the VM:
two simulation runs of about 45 minutes on 20 workers and six timed runs of the 2,534
records. The basis is R12, the one Rust piece built so far: 107 clock minutes from its
branch to its docs commit by the reflog, for 971 lines of Rust and 1,837 changed lines in
all. R13 ports about 1,200 lines of Python against the scorer's one loop, has two calls
across the boundary in place of one and a proof set to generate, so two to four times
R12. Whether work on R12 came before its branch is not recorded, which would make this
low.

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

_Corrected (2026-12-31, "The parity profile"):_ the Python test for each read is not what
makes the count slow. With htslib's own filter in its place the count of 165,690 synthetic
reads takes 1.16 s against 1.18 s; the time is pysam's own loop over each base. The numpy
step stands, for that reason. `TASKS.md` R24 holds both steps.

Then decide on Rust for BAM with those two sets of figures. If it goes ahead it means
reading BAM and CRAM in Rust in one pass, which brings htslib or a Rust reader into the
build. That choice needs its own design, with CRAM reference handling, elongated contigs
and every refusal eveHap makes today kept.

## The parity profile

Made on 2026-12-31 for `TASKS.md` R16, after the owner's ruling R-255: "2.0.0 must be at
parity with targets", every place for a speed-up to be found, and "C functios from biopython
are going to be just as good as rust". This section is the measurements behind tasks R14 and
R16 to R24. Nothing was built and no behaviour changed; the prototypes named here are not in
the repository.

### How it was measured

- **Where:** an Apple M4 Max laptop (16 cores), macOS, Python 3.15.2, pysam 0.24.1,
  Biopython 1.89, at `46aa9ef` (R15's branch, the fastest code). Other jobs kept the machine
  busy throughout (load average 9 to 17), and one process ran at a time. Two runs of the same
  FASTA command differed by 1.8 s of 58, so a difference under 2 s between two runs here
  shows nothing.
- **Not the VM.** The targets are the VM's: Python 3.12 on x86-64, one core. A laptop second
  is scaled by the whole run's ratio on the two machines, 2.21 for the FASTA (123.51 s there,
  55.93 s here) and 2.41 for the VCF (89.38 s, 37.03 s). That is a scaling, and it assumes
  every phase scales alike. The older splits say reading scales by about 2.0 (FASTA) and 2.5
  (VCF) and classifying by about 1.8, and the collector behaves differently on 3.12. The
  VM's phases have not been timed since R15.
- **Instruments.** Whole runs: `/usr/bin/time -l` round the real command writing TSV and
  JSON (`--top-n 5 -q`), wall time and peak resident memory, the median of three for the two
  large inputs. Phases and steps: `time.perf_counter` round functions called once or a few
  times a sample, a record or a piece, never round anything called for a position, a state
  or a cell, with the collector timed by `gc.callbacks` and taken out of the step it ran in
  ("timers" below). Start-up: `python -X importtime`. The profiler: `cProfile` on 150 VCF
  samples and 100 records, used for call counts only, since it doubled the run (5.36 s
  against 2.72 s). Inside the Rust call: `std::time::Instant` in a scratch build of the
  crate. `py-spy` is not installed.
- **Inputs,** all public: the 2,534 phase 3 records (sha256 `6df01302...`); the 2,534-sample
  phase 3 chrMT VCF (sha256 `ab1a8264...`, the whole file, found on the laptop) with
  `--include-filtered`, and its first 1, 10 and 150 samples; the golden set; the first 100
  records cut to 1001-6000, to the control region and to HVS-I; the fixtures' HSD,
  microarray and BAM; the HSD's four synthetic rows 250 times over; a synthetic BAM of
  165,690 reads. Not on the laptop: a real deep BAM, and Haplogrep 3.

### Whole runs

rcrs unless said; seconds of wall time and peak memory as `/usr/bin/time -l` gives them.

| Input | Samples | Time | A sample | Peak memory |
|---|---|---|---|---|
| FASTA, complete genomes | 2,534 | 55.93 s (55.44 to 58.13) | 22 ms | 220 to 271 MB |
| VCF | 2,534 | 37.03 s (36.61 to 37.21); gzipped 37.09 s | 15 ms | 279 to 313 MB |
| Golden FASTA (gzip) | 129 | 3.54 and 3.73 s | 27 ms | 211 MB |
| FASTA, 1001-6000 | 100 | 8.84 s | 88 ms | 283 MB |
| FASTA, control region | 100 | 18.82 s | 188 ms | 233 MB |
| FASTA, HVS-I | 100 | 7.54 s | 75 ms | 197 MB |
| HSD, synthetic rows | 1,000 | 26.35 s | 26 ms | 203 MB |
| HSD, the fixture | 4 | 0.93 s | | 181 MB |
| Microarray, the 23andMe fixture | 1 | 0.83 s | | 156 MB |
| BAM, a fixture of a few reads | 1 | 0.90 s | | 162 MB |
| BAM, synthetic, 165,690 reads | 1 | 2.31 s | | 177 MB |
| FASTA, one record | 1 | 0.97 s | | 187 MB |
| FASTA, ten records | 10 | 1.14 s | | 201 MB |
| VCF, one sample | 1 | 0.88 s | | 158 MB |
| VCF, ten samples | 10 | 0.99 s | | 164 MB |

**The tree does not move the picture** (timers, one run each; FASTA and VCF, 2,534): rcrs
57.5 s and 37.0 s, rsrs 54.1 s and 36.0 s, mitoLeaf 56.7 s and 37.3 s; one record 0.85 s,
0.71 s and 0.99 s. No task is for one tree.

### Phases

Timers; the driver's own run, a second or two above the plain command.

| Phase | FASTA, 2,534 | | VCF, 2,534 | | One record | One VCF sample |
|---|---|---|---|---|---|---|
| Interpreter start | 0.02 s | | 0.02 s | | 0.02 s | 0.02 s |
| `import evehap.cli` | 0.08 s | | 0.13 s | | 0.07 s | 0.08 s |
| The tree read (`load_run`) | 0.12 s | | 0.12 s | | 0.12 s | 0.12 s |
| Tables made at the first sample | 0.56 s | | 0.55 s | | 0.56 s | 0.56 s |
| Reading | 43.06 s | 75% | 28.46 s | 77% | 0.08 s | 0.04 s |
| Classifying, less the tables | 12.97 s | 23% | 7.63 s | 21% | 0.08 s | 0.05 s |
| Writing TSV and JSON | 0.54 s | | 0.13 s | | 0.00 s | 0.00 s |
| The run | 57.50 s | | 36.95 s | | 0.85 s | 0.78 s |
| Of it, the collector | 2.27 s | | 3.51 s | | 0.06 s | 0.05 s |

**The fixed cost** of a run is about 0.8 s here: `-X importtime` gives `import evehap.cli`
108 ms in all (pysam 24 ms, `evehap.downloads` 14 ms), and the tables made at the first
sample are the node tables (0.14 s), the indel clusters (0.16 s) with the states they are
made from (0.17 s), and the rooting (0.09 s). They depend on the tree alone. A cache of them
is R2, which the owner dropped. Ten samples cost 0.11 to 0.17 s more than one.

### The VCF

_Since R17 (2026-12-31):_ what follows is the reader as it was profiled, which is now the
reference reader (`EVEHAP_VCF=reference`). The fast reader does not visit a `0` cell of a
record whose FORMAT is `GT` alone, and a pass holds 512 samples: 41.9 s to 10.8 s here for
the whole command (TASKS.md R17).

pysam (htslib) reads it; eveHap has no parser of its own. `extract_profiles` reads the
records once for every 64 samples (`SAMPLES_PER_PASS`, B3's bound on memory): 40 passes of
this file. In each pass `_read_records` visits every sample of the batch for every record,
9,862,328 record-by-sample cells in all, and each visit is Python: a sample proxy made, FORMAT
DP, GT and AD asked for, the genotype's call looked up, and for a reference call each of the
record's ALTs added to the sample's set of refused ALTs. `cProfile` counts about 17 Python
calls a cell. Genotypes are decoded a call at a time. Every record's FORMAT is `GT` alone,
and 96,328 cells (1.0%, 38 a sample) are anything but `0`.

| Piece of reading (timers) | Seconds |
|---|---|
| `_read_records`, 40 passes | 27.84 (25.20 without the collector's 2.45) |
| The rest of a sample's reading (`_finish`, placing deletions) | 0.6 |
| Of `_read_records`, measured apart on one batch of 64 and multiplied by 40, each line with those above it: | |
| htslib parsing the file, nothing read from a record | 2.7 |
| and a sample proxy made for each cell | 2.9 |
| and its GT read | 3.6 |
| and DP and AD asked for too, which the file does not have | 10.3 |
| One pass, the record's text split on tabs and the cells that are not `0` found | 0.29 |
| The same on the text file with no pysam at all | 0.07 |

So of 28 s, 2.7 s is the file being parsed 40 times, 6.7 s is asking for two FORMAT keys
that are not there, and the rest is the bookkeeping of a cell that says only "reference".

**Prototypes** (the whole command, one run each; rows compared with the base's):

| Reader | Samples a pass | `_read_records` | Whole | Peak memory | Rows |
|---|---|---|---|---|---|
| Today's | 64 | 28.37 s | 37.40 s | 279 MB | |
| A `0` cell's bookkeeping without pysam, each cell still visited | 64 | 14.27 s | 23.26 s | 278 MB | equal |
| | all | 11.50 s | 20.29 s | 3,389 MB | equal |
| A `0` cell not visited; its bookkeeping worked out at the end | 64 | 9.61 s | 17.86 s | 221 MB | equal |
| | 512 | 1.95 s | 10.70 s | 239 MB | equal |
| | 1,024 | 1.48 s | 10.17 s | 271 MB | equal |
| | all | 1.03 s | 9.09 s | 341 MB | equal |

"Equal": the TSV is the same bytes as the base's, 2,534 rows; for the last row the JSON too,
on its 42 fields but `provenance`; and 150 samples on rsrs and mitoLeaf. The second
prototype takes the cells of a record from `str(record)`, which is htslib writing the record
out again, since pysam gives no array of a record's genotypes. What it must get right is
A23's rule: an ALT one record calls and another refuses is disputed, and the refusals are
the visits it skips. It finds them at the end, for the ALTs a sample calls, from an index of
the records that carry each ALT. This is R17.

**A column-wise or numpy read, or a Rust reader.** pysam offers no column; cyvcf2 does, with
a second copy of htslib and its own refusals. After R17 the parse is 0.07 s a pass and the
split 0.16 to 0.22 s, so any of them could remove at most 1 to 2 s. None is proposed.

### FASTA, complete genomes

Reading is 43.1 s of 57.5 s. Of the 2,534 records, 702 are read position by position and
1,832 are aligned, in 29,180 pieces of which 3,493 go to Biopython (R6 passes the rest).

| Step of reading (timers, own time) | Seconds | A record | What it is |
|---|---|---|---|
| Biopython, 3,493 pieces | 17.31 | 6.8 ms | C: a table of the piece's two lengths |
| The record's stretches looked up, both strands (`_found_anchors`) | 6.39 | 2.5 ms | Python, 16,550 slices a strand |
| The chain's anchors (`_lone_anchors`) | 4.88 | 1.9 ms | Python, the same stretches a third time |
| The strand, the agreed start, the cut (`place` itself) | 3.42 | 1.4 ms | Python, 16,000 tuples |
| The cuts (`cuts` itself) | 2.28 | 0.9 ms | Python, 16,000 tuples |
| The chain (`_chain`) | 1.00 | 0.4 ms | Python |
| Parsing, three passes over the file | 2.67 | 1.1 ms | 0.89 s a pass; one is needed |
| Read position by position (`naive_profile`), 702 records | 1.19 | 1.7 ms each | |
| The walk and the rest of the profile | 1.58 | 0.6 ms | R13's |
| R6's test of a piece, 29,180 pieces | 0.53 | | |
| Whether to align (`_needs_alignment` itself, `differing_bases`) | 0.46 | | |
| The collector, in reading | 0.94 | | |

**The pieces** handed to Biopython: a median of 1,063 reference bases, since the cuts are at
least `SPLIT_SPACING` = 1,000 bases apart; 4.54 thousand million cells in all, filled at 263
million a second. By the length the record lacks: 1,253 pieces none (they hold 8 or more
mismatches, one over R6's bound, and come back with no gap), 1,979 one base, 41 two, 39
three, 175 nine and 6 others. The first and last differing columns of a piece are a median
of 687 apart.

| Less for the aligner (reading alone, one process) | Reading | Biopython | Differ |
|---|---|---|---|
| Today, `SPLIT_SPACING` 1,000 | 41.52 s | 17.28 s | |
| 500 | 28.86 s | 4.20 s | 0 of 2,534 profiles |
| 250 | 28.02 s | 1.84 s | 0 of 2,534 profiles |
| 150 | 30.15 s | 1.28 s | 0 of 2,534 profiles |
| A piece trimmed to where it differs, margin 25 | | 8.90 s | 0 of 3,493 alignments |
| margin 200 | | 13.02 s | 0 of 3,493 alignments |

_Since R18 (2026-12-31)_ `SPLIT_SPACING` is 500; the table above is the measurement that led
to it. A profile is compared as a digest of every attribute (`fasta_engines.describe`).
Closer cuts are R18: the same rule for where a cut may lie, used more often, which F1 held
by trial and not by proof. Trimming is rejected as the smaller gain.

**The three scans** as numpy arrays (3-bit codes so that `N` and other letters stay
themselves, a 60-bit key a stretch, `searchsorted` in the reference's sorted keys): 3.54 s
against 11.13 s for the 2,534 records, the anchors equal on the first 300. No record has an
anchor on its turned strand. R13's throwaway Rust did the anchors, the chain, the cuts and a
pass over every column in 5.6 s; the steps it replaces are 18.3 s today. This is R14.

### Classifying

Timers, own time, ms a sample; the FASTA's 2,534 records and the VCF's 2,534 samples.

| Step | FASTA | VCF |
|---|---|---|
| The Rust call (`Scorer.score`) | 1.40 | 1.28 |
| The collector, set off inside the Rust call | 0.49 | 0.41 |
| The observations read once (`profile_facts`) | 1.18 | 0.01 |
| The answers (`state_answers`) | 0.49 | 0.03 |
| The back-off walk (`_backed_off`, `_tied_names`, `best_score`) | 0.39 | 0.38 |
| Reference evidence, informative sites | 0.35 | 0.32 |
| The profile as scored (tree notation, hotspots, placeholder) | 0.30 | 0.18 |
| Building the result (path and branch evidence, the row) | 0.21 | 0.19 |
| `classify`, with the rest | 5.12 | 3.01 |

Inside the Rust call (a scratch build with a timer round each part, ms a call on the
records): the two lists of 5,068 read 0.04, every node scored 0.57, the scoring nodes ranked
0.53, the list of 6,372 `(name, score)` pairs made 0.25, the byte strings 0.01. `classify`
reads the first tie group, one node's score and five names from that list. This is R21, and
it is what R15 asked to have measured first. `profile_facts` and `state_answers` are R20:
16,569 observations read to find the 40 that differ.

### Fragments, HSD, microarray, reads

| Input | Reading | Classifying | Where the time is |
|---|---|---|---|
| Control region, 100 records | 177 ms a record | 8.6 ms | Biopython 173 ms: 1,122 bases against all 16,569 |
| HVS-I, 100 records | 65 ms | 7.4 ms | Biopython 62 ms |
| 1001-6000, 100 records | 78 ms | 9.3 ms | Biopython 71 ms, three pieces |
| HSD, 1,000 synthetic rows | 14.6 ms a row | 11.0 ms | An observation made for every position of the range; `profile_facts` 5.3 ms; the collector 6.5 s of 26.8 s |
| Microarray, one file | 0.00 s | | The fixed cost only |
| BAM, 165,690 synthetic reads | 1.47 s, 8.9 microseconds a read | | pysam's `count_coverage` 1.13 s, the indel passes 0.19 s, the sites 0.08 s |

- **Fragments** aligned to the stretch of the reference their anchors put them on, with 200
  bases each side: reading 17.78 s to 1.05 s (control region), 6.57 s to 0.47 s (HVS-I),
  7.71 s to 2.42 s (5 kb), 300 profiles, 0 differ. Not proved: R23.
- **HSD** is where FASTA was before R13: R22.
- **Reads.** The VM's real deep BAM is 17.9 microseconds a read (30.4 s for about 1.7 million),
  the synthetic one's cost at the machines' ratio. "The BAM piece" below says the count is
  slow for the Python test called for each read. Measured, it is not: with htslib's own
  filter in its place the count takes 1.16 s against 1.18 s. The time is inside pysam's
  loop, a base at a time. The synthetic reads have no soft clip and few indels, so the indel
  passes weigh less here than at R9 (13% against 38%). R24.

### The collector

| Probe (timers, one run each) | FASTA | VCF |
|---|---|---|
| As it is | 57.50 s and 59.34 s; collector 2.27 s in 34,398 runs, 0.30 s of it 12 full ones | 36.95 s; 3.51 s in 8,777 runs, 1.97 s of it 64 full ones |
| `gc.disable()` | 53.61 s | 33.37 s |
| `gc.freeze()` after the first sample | 58.31 s, collector 2.35 s | 38.01 s, collector 2.91 s |

The collector is 4% of the FASTA run and 9% of the VCF's. Freezing the tree's objects gains
nothing that shows. Turning the collector off is a probe, not a proposal. What sets it off
is the list of 6,372 pairs a sample (R21) and the VCF's objects a cell (R17).

### Done more than once, or not used

- The VCF is parsed 40 times (R17). A FASTA is parsed three times (R19).
- A record's stretches are cut out and looked up three times (R14).
- 6,372 nodes are ranked and listed a sample, and about ten are read (R21).
- FORMAT DP and AD are asked of every cell of a file that has neither (R17).
- 1,253 pieces go to the aligner and come back with no gap (R18).
- Nothing was found that is computed for every sample and depends on the tree alone, beyond
  the tables of the fixed cost: R15 moved the rest.

### Not measured

The VM, and so every target directly. Linux and Python 3.12. Haplogrep 3 on anything here,
and any tool on an HSD of many rows, on fragments or on reads. A real deep BAM. The three
FASTA tasks together, or R17 with R21: each prototype ran alone, and the sums in R16 add
them. R14's Rust, which is R13's throwaway and was not rebuilt. R20 and R22 have no
prototype. Peak memory after any task but R17's prototype.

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

_For the FASTA reader (R13):_ both readers are Python. The switch is
`EVEHAP_FASTA=reference`, read when a `FASTAAdapter` is made; the default is `fast`.
`ci.yml`'s second run of the fast tier sets it beside `EVEHAP_SCORER=python`. The
differential test is `tests/test_fasta_engines.py`, over `evehap/adapters/fasta_engines.py`,
which `scripts/compare_fasta_engines.py` runs on any input. The reference reader has not
been removed: R13's review has not happened. R14's plan in Rust is a third value of the
same switch, `rust`, held to `fast`; see "R14: the record's plan in Rust".

_For the VCF reader (R17):_ both readers are Python. The switch is `EVEHAP_VCF=reference`,
read when a `VCFAdapter` is made; the default is `fast`, which does not visit a cell that
says only "reference" (`evehap/adapters/vcf_cells.py`). `ci.yml`'s second run of the fast
tier sets it beside the other two. The differential test is `tests/test_vcf_engines.py`,
over `evehap/adapters/vcf_engines.py`, which `scripts/compare_vcf_engines.py` runs on any
input and on the hand-made VCFs of `tests/vcf_cell_cases.py`. The reference reader has not
been removed: R17's review has not happened.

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

The two that draft 3 asked were answered on 2026-12-30 ("Answered earlier", 6 and 7). One
choice stays open and is not asked here: a wheel for Intel Macs ("The wheels"). Three from
"The FASTA piece", 2026-12-31. The design's review and its challenge replace the third:
they recommend the Python-only option first (done since, as R13), then A39, then Rust, so
that A39 is written once. The first two are now questions about R14 and wait for the
budget redrawn from R13's VM run:

1. **Build option (b)?** Rust for FASTA reading but for the alignment of a piece that may
   hold an indel, which stays Biopython. Recommended: yes.
2. **Then a task for an aligner of our own,** a port of Biopython's with a proved band?
   Without it and the rest of classifying the 2,534 records stay at about 1.5 times the
   target. Recommended: yes, as its own task, after (b) is proved.
3. **R13 or A39 first?** Each changes the FASTA reader; done together, A39 is written
   twice. Recommended: R13 first, since it moves no call and A39 still needs its
   measurement and her go-ahead.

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

"The FASTA piece", 2026-12-31: the design was reviewed by one adversarial reviewer and the
review challenged. Tally of the four findings: 1 hold, 3 corrected, 0 wrong, 0 not
required, 0 added; of the reviewer's two questions for the owner, 1 kept. What survived is
"After the review: Python first" and the notes marked _Corrected 2026-12-31_. R13 as built
has not itself been reviewed.

"R14: the record's plan in Rust", 2026-12-31: reviewed by one adversarial reviewer and the
review challenged. Tally: 0 hold, 3 corrected, 0 wrong, 2 not required, 2 added. The
verdict taken: not built now; the plan is made with less work in Python first (R25), from
the reviewer's prototype and the three facts about the rCRS it rests on, with the fault the
challenge found in that prototype (a cut genome's anchors, starts 8285 to 8295) as a
condition of the build. On the VM that night the FASTA was 83.02 s against 81.2 s.
