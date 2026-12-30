# A42: on complete input, a branch is tested by count

The proof lists for TASKS.md A42. Base `d38594e` (2.0.0rc2), with the measurement harness
at `c4d999e` (nothing under `evehap/` differs between the two). Run on a Mac laptop on
2026-12-30, but for the simulation, which ran on the popmix-fast VM.

Agreement with Haplogrep 3 is concordance, not accuracy.

## What was built, and what was not

The owner chose "e plus dropping" on 2026-12-30: on complete input a branch is supported
when more sites are for it than against (rule E), and the contradicted-ancestor rule
(TASKS.md A30) is not applied (rule H). **Only E is built.** Without A30, complete input a
few variants from the reference is called a deep unrelated node: the rCRS with 5459T is
D4a1g, with 2759C L0a1a1 (with 10420G beside it too), with 5563A and 14106C L0a1b2
(`pinned_cases.tsv`). Those are the
cases A30 and A36 were written for, and their tests are not weakened. The harness measures
the whole of her choice as candidate `EH`, and `EHN`, the same with A30 kept for a sample
within 3 private variants of the reference's own haplogroup. `EHN` leaves every pinned
case as it is now and gives the same calls as `EH` on all 2,534 sequences on both trees.
It is a proposal for the owner, not built.

Complete input is at least 0.99 of the 16,569 positions shown and, for BAM or CRAM, a mean
read depth of at least 15 (`evehap/core/complete_input.py`).

## Files

- `moved_calls.tsv`: every call that moved from `d38594e` to this commit, with Haplogrep
  3.3.2's stored call for the sample and where eveHap's call lies against it before and
  after (`validation.scoring`: `ancestor`, eveHap is less specific; `descendant`, more).
  Sets `fasta.rcrs` and `fasta.rsrs` are the 2,534 sequences of the 1000 Genomes phase 3
  chrMT FASTA, ungapped as `../1kg-phase3/README.md` describes (sha256
  `6df01302aaa70a594c3c8e544529f3b5bd200839f82f32691815d833c1db07e4`, checked), each
  classified by `evehap classify --tree-type T --output-format tsv` at both commits and
  compared on every column. Sets `golden.*` are the 129 records of
  `tests/fixtures/golden` on `rcrs`, `rsrs` and `rcrs17`; they are among the 2,534.
- `a30_rows.tsv`: the rows A30 still holds back: where candidate `EH` (A30 not applied)
  gives another call than eveHap now does. Not moved; listed for the owner's decision.
- `pinned_cases.tsv`: the cases the A30, A36 and A40 tests pin, as whole sequences (FASTA,
  or reads at 30x), under the rule before, the rule as built, and A30 not applied with the
  standing branch test (`H`), with the count test (`EH`) and kept beside the reference
  (`EHN`). Each cell is call, score, quality label, and `fallback` or `backed_off`.
- `simulation_candidates.txt`: the truth simulation, 80,000 samples (seed 20261206), with
  every candidate's call recorded beside eveHap's own, at harness commit `0081f54`
  (2.0.0rc1) on popmix-fast, 2026-12-30, 1,540 s on 40 workers. `E` is the rule built
  here; `EH` and `EHN` were added to the harness afterwards and are not in that run. The
  per-sample calls (`calls.tsv.gz`, 2.7 MB, sha256
  `bdf1b58041b95f3c805df6daf6a498a06e8e3d860bd6bba9b3d45518f38cc6db`) are not committed.
- `simulation_moved_expected.tsv`: the 25 samples of that run that rule E moved, read from
  its `calls.tsv.gz`: the rows of `tests/truth/simulation/results/` expected to differ when
  the simulation is run again at this commit. That run has not been made.

## Counts

Rows compared on every column; a row differs only where its call moved.

| Set | Calls | Moved | Rows that differ with the same call |
|---|---|---|---|
| `fasta.rcrs` | 2,534 | 118 | 0 |
| `fasta.rsrs` | 2,534 | 81 | 0 |
| `golden.rcrs` | 129 | 10 | 0 |
| `golden.rsrs` | 129 | 6 | 0 |
| `golden.rcrs17` | 129 | 8 | 0 |

Every old call is an ancestor of the new one: all 223 moves are one or more steps deeper
on the same lineage.

Where eveHap's call lies against Haplogrep 3's, before and after, and under `EH`:

| Set | | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|
| `fasta.rcrs` | before | 2,318 | 173 | 42 | 1 |
| | now | 2,424 | 64 | 45 | 1 |
| | `EH`, not built | 2,451 | 37 | 45 | 1 |
| `fasta.rsrs` | before | 2,295 | 159 | 72 | 8 |
| | now | 2,372 | 82 | 72 | 8 |
| | `EH`, not built | 2,395 | 58 | 73 | 8 |

The moved calls by relation to Haplogrep 3's call, before to after:

| Set | Ancestor to exact | Ancestor, nearer | Exact to descendant | Descendant, deeper | Other |
|---|---|---|---|---|---|
| `fasta.rcrs` | 109 | 3 | 3 | 2 | 1 |
| `fasta.rsrs` | 77 | 3 | 0 | 1 | 0 |

- Now deeper than Haplogrep 3, 5 on `rcrs` and 1 on `rsrs`. HG02600, HG03491 and HG03604
  are R6a2* where Haplogrep 3 has R6a2: 5894G and 16213A shown, 15100T not, and R6a2* is
  eveHap's best-scoring node (0.889, 0.850, 0.892; R6a2 0.885, 0.845, 0.885). NA18546 is
  B4a5 (5814C and 14518G shown, 12732C not; 0.897) and NA18549 B4k (5483C and 12741T
  shown, 16093C not; 0.972, `rsrs` 0.964), where Haplogrep 3 has R+16189 and eveHap was
  already below it at B4a and B4+16261. Each is eveHap's best-scoring node with two of its
  branch's three sites shown.
- On another lineage than Haplogrep 3, 1, on `rcrs` and `rcrs17`: HG00543 is B5a2 (0.860;
  9962A and 11151T shown, 16266T not), Haplogrep 3 has R30. It was B5a, backed off from
  B5a2, and on another lineage before as well. The `rcrs` and `rcrs17` tree files name
  HG00543 as B5a2's own sequence (`accessionNr`), so the new call is the tree's. No call
  moved from Haplogrep 3's lineage to another.
- Three calls on each tree moved a step nearer Haplogrep 3's and lost score and label,
  `medium` to `low`: HG03238 L3 0.899 to N 0.600, NA18881 L3'4 0.899 to L3 0.667, NA19383
  L3'4 0.844 (`rsrs` 0.853) to L4 0.667. A backed-off call's score is the share of its own
  branch's sites that are for it (at most the best node's score), and these now stop on a
  branch with a site against. 82 of the 118 `rcrs` moves and 47 of the 81 `rsrs` ones went from `medium` to
  `high`.

## The implementation against the harness

The harness walks each candidate over the scores eveHap computed, in code of its own
(`tests/truth/simulation/depth_rules.py`). Its candidate `E`, recorded at `c4d999e` where
eveHap's rule was still the old one, against the call of eveHap at this commit:

| Set | Rows | Differ |
|---|---|---|
| `fasta.rcrs` | 2,534 | 0 |
| `fasta.rsrs` | 2,534 | 0 |
| `golden.rcrs`, `golden.rsrs`, `golden.rcrs17` | 129 each | 0 |

At this commit the harness's control (`current`, eveHap's rule walked by the harness)
equals eveHap's own call on all of them, and its `before` equals the call at `d38594e`.
Against candidate `EH`, the owner's whole choice, eveHap's call at this commit differs on
27 `rcrs` rows and 24 `rsrs` rows, every one a row A30 holds back (`a30_rows.tsv`): `EH`
recovers 136 and 100 of the rows where eveHap was less specific than Haplogrep 3, as the
analysis before the decision found; the rule as built recovers 109 and 77.

## Commands

```bash
# harness, at c4d999e and again at this commit (one table per tree)
PYTHONPATH=. python -m tests.truth.simulation.depth_hg3 --fasta ungapped.fasta \
    --haplogrep3 validation/results/1kg-phase3/haplogrep3.fasta.rcrs.txt \
    --tree-type rcrs --workers 2 --out calls.rcrs.tsv
# eveHap's own rows, at d38594e and at this commit
python -m evehap.cli classify ungapped.fasta --tree-type rcrs -q --output-format tsv \
    -o plain.rcrs.tsv
```

Clock time on the laptop, 2 workers: harness 138 s and 131 s (`rcrs`, `rsrs`) at the
base, 141 s and 150 s at this commit; `evehap classify` in one process 246 s and 233 s at
the base, 247 s and 244 s at this commit; the golden set about 19 s a tree for both.

## Not run again here

`validation/results/1kg-phase3`, `1kg-nygc`, `aadr`, `hgdp`, `rc1`, `benchmark` and
`tests/truth/simulation/results/` are as they were: of eveHap before A42.
