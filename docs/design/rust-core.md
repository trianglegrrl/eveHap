# A Rust core for eveHap: design

Status: draft 2, 2026-12-28. Not approved, not committed. Draft 1 was reviewed by one
reviewer and one challenger the same day; this draft takes in what survived (the last section
lists it). Nothing here has been built.

## Summary

Draft 1 proposed porting the scorer to Rust first. The review showed that is the wrong first
step: the scorer's cost falls by about two thirds with a change in plain Python that keeps
every score bit-identical, and most of the remaining time is in reading inputs. So:

1. **Step A, Python only:** five cheap changes and a corrected benchmark.
2. **Step B:** measure again on the VM.
3. **Step C, Rust:** only for what step B shows is still too slow. On present evidence that is
   reading: BAM first, then FASTA and VCF.

The owner's recorded decision on Rust (TASKS.md R1, 2026-12-12) is the starting point and is
quoted below. Where this design would change it, that is a question for the owner, not a
decision made here.

## What is already decided

TASKS.md, 2026-12-12:

- **R1:** "a Rust engine ships in 1.x, wheels for Linux and macOS only, and only where it makes
  a representative run (the 2,504-sample VCF, or 100 BAMs through a pipeline) at least 3 times
  faster end to end, measured after R2, with 0 calls that differ. Python stays the reference
  implementation behind the same interface (strangler fig)."
- **R2** (open): cache the built tree, in plain Python, so a run does not rebuild it.
- **R3** (decided "not now"): classify a large VCF's samples in parallel in one process.

R1's benchmark also found that "the 3-times candidate is reading a BAM in one pass, in Rust".

The 2.0.0 goal (`GOAL.md`, 2026-12-28) asks for more than R1 did: best, or tied within a margin,
against every other tool on speed and memory.

## Evidence

Machines differ between rows; ratios within a row group are the usable part.

**The committed VCF benchmark is invalid.** `scripts/benchmark.py` does not pass
`--include-filtered`, every record of the 1000 Genomes chrMT VCF has FILTER `fa`, and without
the option eveHap calls nothing. Replayed at commit `66ebed1` on 32 samples: without the option
32 of 32 are `NA` with `NO_CALLED_RECORDS`; with it 32 of 32 are called. So R1's VCF row (16.2 s),
its "0 differ" across workers for VCF, and R3's "4.7 ms a sample" describe a run that classified
nothing. L18's "2,534 VCF samples, 0 differ" probably does too (its command was not checked).
The author's own pilot made the same mistake and that figure is withdrawn.

**Valid figures from R1** (`validation/results/benchmark/`, VM, eveHap 1.3.1, one process):

| Workload | Start-up and tree | Reading | Later scoring | Total |
|---|---|---|---|---|
| One deep BAM (1.7 million reads) | 4.2 s | 30.8 s | 0 | 35.1 s |
| Golden FASTA, 129 records | 4.2 s | 32.1 s | 12.5 s | 48.8 s |

BAM reading walks the reads three times: pysam's `count_coverage` about 17 s, the indel passes
about 12.5 s.

**Pilot, 2026-12-28** (VM, eveHap at `19d2ad5`, Haplogrep 3.3.2):

| Input | eveHap | Haplogrep 3 |
|---|---|---|
| 129 finished sequences | 49.3 s, 157 MB | 4.3 to 4.6 s, 0.9 to 1.07 GB |
| 2,534 finished sequences | 592 s, 161 MB | 72.2 s, 1.06 GB (372 MB with a 256 MB heap) |
| 2,534 VCF samples | no valid VM figure | 22.5 to 27.7 s |

**VCF, with the option, on a loaded laptop** (CPU time; 127 real samples): reading 44 ms a
sample, classifying 49 ms. Haplogrep's VM figure is 9 to 11 ms a sample all in. Different
machines, so "several times slower" and no more.

**What the reviewers measured** (laptop CPU, real inputs, prototypes not in the repo):

| Change | Before | After | Equality checked |
|---|---|---|---|
| Scorer: each distinct state looked up once a sample | 46.9 ms a sample | 14.6 ms | 32 of 32 |
| The same with numpy | 46.9 ms | 11.8 ms | 104 of 104 |
| FASTA: skip the aligner for pieces with no indel | 115 ms a record | 61 ms | 50 of 50 profiles |
| `root_tree`: test for `.` before parsing a key | 0.62 s | 0.20 s | rooting and clusters equal |

The rCRS tree has 5,068 distinct scored states; the shipped scorer checks about 200,000 a
sample, asking the same question once per node. The plain-Python version is preferred to numpy:
numpy saves about 3 ms, adds a dependency and breaks the guarantee that a VCF run loads no
numpy (`tests/test_aligner_threads.py`). At Mitotree's width (53,588 nodes, simulated by
repeating columns, not the real tree) the shipped scorer would take about 390 ms a sample.

**Not measured:** any of the above on the VM; Mitotree itself; the BAM path beyond R1; a valid
VCF baseline.

## Step A: Python only

Each is a `TASKS.md` task, test first, proved to move no call by the standing rule.

1. **Fix the benchmark.** Pass `--include-filtered` for that VCF, make the script fail when a
   workload's samples are all no-calls, rerun, and correct R1, R3, L18 and the benchmark
   README. Until this is done there is no VCF baseline for R1's rule.
2. **Scorer:** evaluate each distinct scored state once per sample, then sum each node's states
   in the present order, so the same floats are added in the same order.
3. **FASTA:** for an equal-length piece with no free ends and fewer than 8 mismatches, take the
   ungapped alignment without calling the aligner. It is the only optimum: with match 2,
   mismatch -1, gap open -10, ungapped scores 2L - 3m and any gapped alternative at most
   2L - 22. This also shrinks the tie-breaking risk to the few pieces with indels.
4. **`_is_insertion`** (`evehap/core/branch_evidence.py`): the one-line test above.
5. **R2, the tree cache,** as already specified.
6. **Profile VCF reading** (`_read_records` loops over every record for every sample) and take
   what Python allows.

Estimated effect, to be replaced by step B's figures: FASTA from about 164 to about 83 ms a
record on the laptop; VCF classification from 49 to about 17 ms a sample; fixed cost near zero
on a warm cache.

## Step B: measure

On the VM, with the corrected benchmark and Haplogrep 3 beside it: VCF, golden FASTA and the
2,534 FASTA set, one deep BAM, 100 BAMs one process each, on rCRS and on Mitotree if the
owner's approval allows it to be loaded. Report per input kind: start-up, reading, classifying,
peak memory, and the gap to the fastest other tool.

## Step C: Rust, where step B says so

Expected candidates, in order of expected gain:

1. **BAM reading in one pass.** 88% of a deep BAM's time, and no Python change removes a
   per-read loop. This means reading BAM and CRAM in Rust, which brings htslib or a Rust
   reader into the build; that choice needs its own design and a check that CRAM reference
   handling and every refusal eveHap makes today are kept.
2. **FASTA reading:** anchors, cuts, the alignment walk and variant extraction, producing a
   compact profile instead of one object per position. Biopython stays for the few pieces with
   indels unless an exact replacement is proved, so its tie-breaking is not at risk.
3. **VCF reading,** if profiling leaves it the larger half.
4. **The scorer,** only if Mitotree's width needs it.

Each piece ships only where it is needed to come within the 2.0.0 margin of the fastest other
tool for that kind of input (owner, 2026-12-28), with 0 calls that differ.

### Shape, when there is a first piece

As popmix: a Cargo workspace beside the Python package, `crates/evehap-core` and
`crates/evehap-python` (PyO3, stable ABI `abi3-py311`), one extension module `evehap._core`,
maturin as build backend, the compiler pinned in `rust-toolchain.toml`.

- **A packaging-only release first:** the workspace and an extension that exports its version
  and nothing else, sent to TestPyPI as a release candidate and installed back on each
  platform. No behaviour changes.
- **Platforms:** Linux x86_64 and aarch64, macOS; no Windows, as today. The sdist needs a Rust
  toolchain.
- **Version:** maturin cannot read `evehap/__init__.py`, and Cargo spells a release
  candidate such as `X.Y.ZrcN` as `X.Y.Z-rc.N`. One source must be chosen and the others checked against it, as popmix does
  with a script.
- **Also changing:** `release.yml` (it builds and installs one wheel), the Bioconda recipe
  (no longer `noarch`), the installed-wheel and packaging tests, the list of files that carry
  the version, a third-party licence file for compiled-in crates, CI jobs for `cargo fmt`,
  `clippy` and `cargo test`, and popmix's test that the module under test was built from the
  current sources.
- **To verify:** that maturin builds with the package left at `evehap/` and the manifest
  under `crates/`.
- **Errors:** Rust errors become the existing Python exceptions; no input may panic across the
  boundary.

### The boundary

Draft 1 said data crosses "never per node or per position". That was untrue for its own early
phases: the back-off, `root_tree` and the cluster tables stay in Python and need each node's
states. The honest rule: a Rust piece takes a whole input (a file, or a profile and a tree)
and returns a whole result. A piece that would be called per node from Python is not ported
until its caller can be.

### Two implementations

Python is the reference for a piece until its Rust version is proved. An internal switch
selects the engine per piece; the fast tier runs on both in CI, and a differential test
requires equal output. The simulation is run on both engines once per ported piece, on the VM,
not in CI.

_Decided (owner, 2026-12-28):_ the old Python for a piece may be removed once Rust has
replaced it. This changes R1's "Python stays the reference implementation". Read here as: after
the piece's proof (0 calls differ, counts stated) and its review, in a commit of its own, so
the removal can be reverted alone.

## Proof for every change, A or C

- Tests first, expected values from an independent source.
- Row by row on every field but provenance, base against branch, counts stated: the truth
  simulation (80,000 calls), the 1000 Genomes FASTA on three trees, HGDP, the 1000 Genomes
  and AADR BAMs, and the fixtures.
- A run counts only if its samples were called: the comparison states the no-call count.
- Time and peak memory before and after, same machine.
- One reviewer and one challenger per branch.

## Risks

1. **Believing a run that did nothing.** It happened twice (R1, the pilot). Guard: the
   benchmark fails on all-no-call output, and every proof states its no-call count.
2. **Packaging:** platform wheels in place of one pure-Python wheel.
3. **BAM and CRAM in Rust:** a second reader beside pysam, with CRAM references and
   elongated contigs to reproduce.
4. **Two implementations drifting,** guarded as above.
5. **Estimates.** Every "after" figure here is from a prototype on a loaded laptop.

## Questions for the owner

1. _Answered 2026-12-28:_ the 2.0.0 margin replaces "3 times faster". A Rust piece ships where
   it is needed to bring that kind of input within the margin of the fastest other tool,
   measured after R2 and step A, with 0 calls that differ.
2. _Answered 2026-12-28:_ a ported piece's Python version may be removed once Rust has
   replaced it (see "Two implementations").
3. _Answered 2026-12-29:_ R3 (parallel VCF classification) is reopened. It follows the scorer
   and VCF-reading changes, so the workers share what is left.
4. _Answered 2026-12-29:_ yes, a packaging-only release candidate may go to TestPyPI before
   any Rust piece is ready.

## Review record

Draft 1, 2026-12-28: one adversarial reviewer, one challenger. Six items in (five findings and
the benchmark claim): three held, three corrected, none wrong outright; four sub-claims cut;
one finding added (VCF reading has no phase). All are taken in above. Cut: "13 ms, near
Haplogrep" (it left out VCF reading and compared machines); "phase 3 has little to gain" as a
claim about total speed; a musllinux wheel (Biopython ships none, so Alpine users already need
a compiler); listing the setuptools-tied tests here.
