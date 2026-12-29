# A36: a sample beside the reference gets the reference's haplogroup

The measurement behind TASKS.md A36: two candidate rules for a sample the back-off places
nowhere, measured on the whole truth simulation before one was built.

- **C**: test the reference's own haplogroup (H2a2a1, the node that expects nothing) with the
  back-off's own tests, and report it if it passes as it stands. Built (`evehap/core/backoff.py`).
- **B**: start the back-off again from the next-best tie group, down to a rank (`B2` stops at
  the second group, `B10` at the tenth) or a score floor (`B10>=0.9` tries only groups that
  score 0.9 or more). Measured and rejected.

## What was run

On the popmix-fast VM (44 cores, Linux x86_64, Python 3.12.3) on 2026-12-29, 20:00 UTC: the
80,000-sample simulation (100 cells x 2 trees x 400 nodes, seed 20261206) with the rule
`record`, which leaves every call as it is and, for each sample the back-off placed nowhere,
lists the starts C and B would make (B down to the tenth tie group), each with the row it
would give and how that row scores against the truth. 21.9 minutes on 40 workers. The
package was `cdbaa65`; the harness is not on this branch: it is five files under `tests/` on
branch `a36-nocalls`, commit `3ed2710` (`tests/truth/simulation/candidate.py`,
`candidate_run.py`, `candidate_report.py`, `candidate_cli.py`, and their tests). It patches
`Classifier` in each worker process and changes nothing under `evehap/`.

```bash
PYTHONPATH=. python -m tests.truth.simulation.candidate_run --rule record --workers 40 \
    --out a36/record --commit 3ed2710
PYTHONPATH=. python -m tests.truth.simulation.candidate_report \
    --baseline tests/truth/simulation/results/calls.tsv.gz --record a36/record \
    --ranks 2,3,4,5,10 --floors 0.9,0.8,0.7,0.6,0.5 --out a36/report1
```

The baseline is the committed plain run (`tests/truth/simulation/results/calls.tsv.gz`, run
at `364d33e`; since then the package changed only in listing private insertions in
`extra_mutations`, G16, which no call reads). Each worker also
classified two planted samples (rCRS with 2759C; rCRS with 5563A and 14106C) on both trees:
160 of 160 rows as expected (NA under `record`).

## Files

- `report1.txt`: for each variant, the rows that change; what the 2,716 baseline no-calls
  become (exact, ancestor, wrong by quality label, still NA), in all, by tree and by class
  of cell (low coverage, damaged, mixture, complete or perturbed); the totals beside the
  baseline's; and, for B, where its first placement falls by rank.
- `report1.tsv`: the same counts by variant and scope, down to each cell.
- `attempts.tsv.gz` (326 kB): every recorded start, 2,716 samples. Any other stopping rule
  for B can be read from it.

## Result

The record run equals the baseline: 80,000 rows, 0 differ. All 2,716 no-calls were decided
by the back-off (2,690 `NO_SUPPORTED_NODE`, 26 `ROOT_TOO_DISTANT`). No row that had a call
at baseline changes under any variant.

| variant | no-calls given a call | exact | ancestor | wrong | wrong labelled high |
|---------|----------------------:|------:|---------:|------:|--------------------:|
| C | 0 | 0 | 0 | 0 | 0 |
| B2 | 120 | 5 | 69 | 46 | 0 |
| B3 | 169 | 6 | 95 | 68 | 0 |
| B4 | 211 | 6 | 104 | 101 | 0 |
| B5 | 231 | 7 | 108 | 116 | 0 |
| B10 | 297 | 7 | 115 | 175 | 0 |
| B10, groups scoring 0.9 or more | 38 | 0 | 23 | 15 | 0 |
| B10, 0.8 or more | 122 | 3 | 62 | 57 | 0 |
| B10, 0.7 or more | 200 | 5 | 90 | 105 | 0 |
| B10, 0.6 or more | 245 | 6 | 104 | 135 | 0 |
| B10, 0.5 or more | 273 | 6 | 107 | 160 | 0 |

Every wrong call B adds is labelled low. The simulation has no sample one or two private
variants from the reference, so C moves nothing in it: C placed none of the 2,716, the 26
`ROOT_TOO_DISTANT` among them. What C fixes is the real records of A36, where H2a2a1 is the
second tie group for two of the four and the fourth on the `rcrs` tree for the other two
(the third on `rcrs17`, `rsrs` and mitoLeaf). B must therefore reach rank 4 to call them on
the default tree, and at rank 4 it adds 101 wrong calls to the simulation's 173; a score
floor does not help, since H2a2a1 scores 0.5 there. B was rejected and C built.

## The fix itself on real data and the simulation

Run on the 44-core machine, 2026-12-29 20:41 to 21:17 UTC, base `cdbaa65` against the fix
(`24944b6` before it was brought onto the release branch), every field but provenance.

| set | rows | calls moved | rows differ |
|-----|-----:|------------:|------------:|
| Real data: 1000 Genomes phase 3 VCF and FASTA on `rcrs`, `rsrs`, `rcrs17`; HGDP, NYGC and AADR BAMs (59 commands, 0 failed) | 15,344 | 0 | 0 |
| Truth simulation against the run at `364d33e` | 80,000 | 0 | 0 |

The three AADR BAM samples that are `NA NO_SUPPORTED_NODE` (LesCloseaux13, GoyetQ56-16,
I1370; their published haplogroups are U5a2, U2 and B4a1a1) stay `NA`: the read rule does
not let the reference's haplogroup through for them. Real data took 7.0 minutes per commit
at 40 commands side by side; the simulation 21.9 minutes on 40 workers.

## The limit of three private variants

Added after the review of the release branch (2026-12-29). Rule C had no limit on how far
from the reference the sample may be. The reviewers gave both versions the same inputs on
the `rcrs` tree: for each node, rCRS carrying only the node's variants at 16024 and above
(HVS-I), and rCRS carrying a random tenth of the node's variants; and rCRS with k random
variants of the tree. "1.3.2" is `19d2ad5`; "no limit" is `0013ea3`; "limit 3" is the fix.

| input | rows | reference fallback, no limit | the same rows at 1.3.2 | variants listed | fallback, limit 3 |
|-------|-----:|-----:|------|------|-----:|
| 189 L0 nodes, HVS-I variants only | 189 | 75 | 74 `NA`, 1 H2a2a1d | 8 to 14 | 0 |
| 189 L0 nodes, a random tenth of the variants | 189 | 109 | 109 `NA` | 2 to 15 | 5 (2 list two, 3 list three) |
| 400 other nodes, HVS-I variants only | 400 | 0 | | | 0 |
| 400 other nodes, a random tenth | 400 | 0 | | | 0 |
| rCRS plus 1, 2, 3, 4, 5, 6, 8, 10 variants of the tree, 60 each | 480 | 1 (k = 2) | | 2 | 1 |

The 179 rows the limit stops are `NA` with `NO_SUPPORTED_NODE`, 178 of them the row 1.3.2
gave; the other was H2a2a1d at 1.3.2. No other row of the 1,658 differs between no limit and
limit 3. A limit of 2 would stop 107 of the 109 and 5 only 89 (reviewer's count). On 500
draws for each k, rCRS plus 1, 2, 3, 4, 5 random variants of the tree took the fallback 8, 2,
0, 0, 0 times without a limit (reviewer's count), so 3 leaves what the rule was measured to
reach. A variant-only VCF of eight HVS-I variants of L0d1, without `--callable-bed`: `NA` at 1.3.2,
`H2a2a1 0.499 low` without the limit, `NA` with it.

What is counted is the row's own `extra_mutations` at the reference's haplogroup: every
variant listed, whether the tree knows it or not (hotspot polys, which the row does not
list, are not counted).

`0013ea3` against the fix, every field but provenance (the golden FASTA is read from each
commit's own copy, so `input` is compared by file name), on a laptop:

| set | rows | rows differ | fallback rows |
|-----|-----:|------------:|--------------:|
| Golden 129 on `rcrs`, `rcrs17`, `rsrs` | 387 | 0 | 0 |
| `all23.fasta` on the pinned mitoLeaf tree (`bc881ced`) | 23 | 0 | 4 (1, 2, 2 and 2 listed) |
| 3,000 GenBank records on the pinned mitoLeaf tree | 3,000 | 0 | 0 |

The 15,344 real-data calls and the 80,000 simulated ones were not run again: neither run had
a fallback row to stop (rule C placed none of the simulation's 2,716 no-calls and moved none
of the 15,344).
