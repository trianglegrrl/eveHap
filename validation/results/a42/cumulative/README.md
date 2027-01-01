# A42: candidates for the HGDP01386 pattern, measured

Measured on branch `depth-cumulative` (cut from `depth-rule` at `3c92250`; base `331e8ff`,
the A42 rule as built), on 2026-12-31. The owner chose `EHCAW` after these measurements
("fourth candidate", coord ruling R-247; TASKS.md A42) and the classifier is built with
it from `f9fb903`; `EHCA` and `EHCAR` were built only at the commits named below, to be
measured. The pass of every set through the CLI with `EHCAW` built is the section "The
full pass with `EHCAW` built". Agreement with Haplogrep 3 is concordance, not accuracy.

## The pattern

HGDP01386 (HGDP reads, coverage 0.99976, mean depth 11,222) on the `rsrs` tree shows both
sites of H (2706A, 7028C), lacks 6776C, H3's one site (the tree changes to it on 3
branches), and has 182T, H3am's one site (`182T!!`; on 10 branches). A42 dropped the
contradicted-ancestor rule (A30) on complete input, and the call moved from H to H3am:
one site for and one against below H. Haplogrep 3 calls it H on both trees. On `rcrs` H3am
is not the best-scoring node and eveHap calls H.

## The candidates

Each is `EHC` (the rule at `331e8ff`: on complete input a branch is supported when more
strong sites are for it than against, and A30 is applied only to a sample no nearer the
node the walk starts from than the reference) with one condition more, for complete input
only. They are in `tests/truth/simulation/depth_rules.py`, each with hand-made cases in
`tests/test_truth/test_depth_rules.py`.

- `EHCS`, cumulative from the last supported ancestor. A node is also refused when, over
  its own branch and the branches of the ancestors between it and the nearest ancestor
  whose own branch passes the count test, the strong sites for are no more than the sites
  against. The root's branch is never summed.
- `EHCA`, cumulative from where A30 would have stopped. Asked only of a node A30 would
  refuse (it lies below an ancestor with no strong site for and a site against at a state
  on fewer than 10 branches). The sum runs over every branch from the node's own up to,
  not including, the node at which the walk would stop with A30 applied; supported
  branches between are summed too. Refused when the sites for are no more than the sites
  against.
- `EHCW`, not a sum, added because both sums undo two calls that Haplogrep 3 confirms (the
  next section). A node A30 would refuse is refused when no strong site for, at a state
  the tree changes on fewer than 10 branches (`STABLE_CONFLICT_BRANCHES`, the number A30
  already uses for the site against), lies below the contradicted ancestor, on the node's
  own branch or between the two.
- `EHCAW`: a node is refused only where `EHCA` and `EHCW` both refuse it. Its call is the
  deeper of theirs.

Five more in the harness only, for the question whether `EHCW`'s number is fitted to one
sample ("The number 10" below): `EHCW5`, `EHCW20`, `EHCWw`, `EHCWR`, `EHCAR`.

Built in the classifier: `EHCA` at `44df1b6` (the commit of the first pass on the VM),
`EHCAW` from `92f4130` to `19d0f49` (the second pass ran `11c6a18`, where only the
harness differs), then `EHCAR` at `3023d5a`, the third pass (`evehap/core/backoff.py`,
`_refusal`, and `evehap/core/contradicted.py`).

## What a sum by count cannot keep

H3b's sequence with 6776 at rCRS's base and A5a1b's with 14944 at rCRS's base are pinned
by A42's tests as H3b and A5a1b, and Haplogrep 3.3.2 calls them so on both trees
(`../README.md`). Each has one site for the node and one against its parent, the same
count as HGDP01386: under `EHCS` and `EHCA` they are H and A5a again, as before A42. What
tells them from HGDP01386 is the site for: 2581G and 16160G are each on 1 branch of the
tree, 182T on 10 (`rsrs`) or 15 (`rcrs`). `EHCW` and `EHCAW` keep both pins; B4i1 with
6302 at rCRS's base (two for, one against) is B4i1 under all four.

## Simulation

The depth harness on the 80,000 samples (seed 20261206) at `44df1b6`, on popmix-fast,
1,559 s on 40 workers (`simulation_candidates.44df1b6.txt`; per-sample calls not
committed, sha256
`ff66d5a472abcc1a7caa63d436d5f493ba14d43e0cbef6a0c957a4b3b62f81d6`), against the run at
`331e8ff`. Control: 80,000 samples, 0 where the harness's walk of eveHap's rule is not
eveHap's own call. eveHap at `44df1b6` against eveHap at `331e8ff`: 80,000 calls, 0
differ. `before`, `E`, `EH`, `EHN`, `EHC` against the same candidate in the base run:
80,000 calls, 0 differ each. 12,926 samples are complete input.

| Candidate | Calls | Differ from base | On input that is not complete |
|---|---|---|---|
| `EHCS` | 80,000 | 36 | 0 |
| `EHCA` | 80,000 | 0 | 0 |
| `EHCW` | 80,000 | 0 | 0 |
| `EHCAW` (the deeper of `EHCA` and `EHCW`) | 80,000 | 0 | 0 |

`simulation_moved.44df1b6.tsv` lists the 36. Of them 29 are the root's own sequence made
a no-call: a defect of the harness's `EHCS` as run, which summed nothing for the root and
refused it (fixed in `2bc740a`, with a test). The other 7: 5 exact calls become an
ancestor and 2 wrong calls (`A+16189!` for A, `rsrs`) become exact.

Run again at `11c6a18`, with `EHCAW` built in the classifier and the root fixed, 1,483 s
on 40 workers (`simulation_candidates.11c6a18.txt`; calls sha256
`dc29006e7e620809be1b6e58aefa77a394844c711f537d0a2370e03a15029a54`). Control: 80,000
samples, 0 differ. eveHap at `11c6a18` (`EHCAW`) against eveHap at `331e8ff`: 80,000
calls, 0 differ. `EHCAW` walked by the harness against the deeper of `EHCA` and `EHCW`:
0 differ.

| Candidate | Calls | Differ from base | On input that is not complete |
|---|---|---|---|
| `EHCS` | 80,000 | 7 (`simulation_moved.11c6a18.tsv`) | 0 |
| `EHCA`, `EHCW`, `EHCAW` | 80,000 | 0 each | 0 |
| `EHCW5`, `EHCW20`, `EHCWw` | 80,000 | 0 each | 0 |

The simulation cannot tell these rules apart: its complete samples do not have the
pattern. What moves is on real data.

## Real data

The first pass, at `44df1b6` on popmix-fast: 327 commands, 42 at once, 4,067 s
(10:08:31Z to 11:16:18Z), 0 failed. Each command is `evehap classify -q` with the harness
recording every candidate's row beside the CLI's own (call, score, quality). Base rows are
those of A42's proof at `331e8ff` (`../README.md`), and the golden set at `331e8ff` run in
the same pass. A candidate is applied to complete input only.

| Set | Input | Tree | Calls | `EHCS` | `EHCA` | `EHCW` | `EHCAW` |
|---|---|---|---|---|---|---|---|
| 1000 Genomes phase 3 | FASTA | `rcrs` | 2,534 | 27 | 2 | 2 | 0 |
| | | `rsrs` | 2,534 | 27 | 3 | 1 | 1 |
| | | `rcrs17` | 2,534 | 26 | 2 | 0 | 0 |
| | VCF, `--include-filtered` | `rcrs` | 2,534 | 27 | 3 | 2 | 0 |
| | | `rsrs` | 2,534 | 27 | 4 | 1 | 1 |
| | | `rcrs17` | 2,534 | 26 | 3 | 0 | 0 |
| Golden set | FASTA | `rcrs` / `rsrs` / `rcrs17` | 129 each | 1 / 1 / 1 | 0 | 0 | 0 |
| HGDP, 828 slices | BAM | `rcrs` | 828 | 2 | 1 | 1 | 0 |
| | | `rsrs` | 828 | 3 | 2 | 1 | 1 |
| NYGC, 500 slices | BAM | `rcrs` | 500 | 7 | 1 | 0 | 0 |
| | | `rsrs` | 500 | 6 | 1 | 0 | 0 |
| AADR, 100 (9 complete) | BAM | `rcrs` | 100 | 0 | 0 | 0 | 0 |
| Total | | | 18,347 | 181 | 22 | 8 | 3 |

Checks on the pass: the harness's control equals the CLI's call in 18,347 of 18,347; the
harness's `EHCA` equals the CLI's call (the classifier built with it) in all; the harness's
`EHC` equals the base call in all. The CLI rows at `44df1b6` against base, every column
but provenance: 18,347 calls, 22 differ, each a moved call.

`moved_calls.tsv` lists every moved call per candidate (214 rows): set, input, tree,
sample, the call, score and quality before and after, the steps moved, Haplogrep 3's call
where there is one and both calls against it, whether the move is toward or away from it
(by steps on its lineage), and whether A42 had moved the call (`a42_move`, its old call,
and `a42_taken_back`: `all` when the candidate returns to the call before A42). For the
VCF on `rsrs` Haplogrep 3's call is not a valid comparison (`../../1kg-phase3/README.md`);
for `rcrs17` FASTA and VCF there is none.

| | `EHCS` | `EHCA` | `EHCW` | `EHCAW` |
|---|---|---|---|---|
| Calls moved, of 18,347 | 181 | 22 | 8 | 3 |
| People | 36 | 6 | 5 | 2 |
| Toward Haplogrep 3 / away, where it has a valid call | 14 / 88 | 1 / 12 | 1 / 6 | 1 / 1 |
| No valid Haplogrep 3 call | 79 | 9 | 1 | 1 |
| Of A42's 600 one-step moves, taken back | 0 | 0 | 0 | 0 |
| Of A42's 213 moves of two to eight steps, taken back | 42 | 22 | 8 | 3 |
| Calls A42 had not moved (the 3 golden rows included) | 139 | 0 | 0 | 0 |
| Quality `high` to `medium` | 142 | 19 | 5 | 0 |
| Quality unchanged (`medium`) | 39 | 3 | 3 | 3 |
| New no-call; moved on input that is not complete | 0; 0 | 0; 0 | 0; 0 | 0; 0 |

Every call an A42 move is taken back from returns to the call before A42 (none part of the
way). Every moved call is two or three steps shallower on the same lineage. The 139 calls
`EHCS` moves without A42 having moved them were the same before A42: it makes eveHap
shallower than it was at `d38594e`.

Exact agreement with Haplogrep 3 / eveHap less specific (the other rows are more specific
or on another lineage):

| Set | Tree | Base 331e8ff | `EHCS` | `EHCA` | `EHCW` | `EHCAW` |
|---|---|---|---|---|---|---|
| Phase 3 FASTA | `rcrs` | 2451 / 37 | 2430 / 60 | 2449 / 39 | 2449 / 39 | 2451 / 37 |
| Phase 3 FASTA | `rsrs` | 2395 / 58 | 2374 / 81 | 2392 / 61 | 2394 / 59 | 2394 / 59 |
| Phase 3 VCF | `rcrs` | 2449 / 40 | 2426 / 64 | 2446 / 43 | 2447 / 42 | 2449 / 40 |
| Phase 3 VCF (not a valid comparison) | `rsrs` | 1430 / 230 | 1416 / 244 | 1427 / 233 | 1430 / 230 | 1430 / 230 |
| Golden set | `rcrs` | 119 / 5 | 118 / 6 | 119 / 5 | 119 / 5 | 119 / 5 |
| Golden set | `rsrs` | 81 / 21 | 80 / 22 | 81 / 21 | 81 / 21 | 81 / 21 |
| Golden set | `rcrs17` | 122 / 2 | 121 / 3 | 122 / 2 | 122 / 2 | 122 / 2 |
| HGDP reads | `rcrs` | 789 / 14 | 788 / 15 | 788 / 15 | 788 / 15 | 789 / 14 |
| HGDP reads | `rsrs` | 760 / 27 | 760 / 28 | 760 / 28 | 761 / 27 | 761 / 27 |
| NYGC reads | `rcrs` | 477 / 7 | 471 / 13 | 476 / 8 | 477 / 7 | 477 / 7 |
| NYGC reads | `rsrs` | 467 / 13 | 462 / 18 | 466 / 14 | 467 / 13 | 467 / 13 |

The named samples, from reads:

| Sample | Tree | Haplogrep 3 | Before A42 | Base 331e8ff | `EHCS` | `EHCA` | `EHCW` | `EHCAW` |
|---|---|---|---|---|---|---|---|---|
| HGDP01386 | `rsrs` | H | H 0.841 medium | H3am 0.841 medium | H 0.841 medium | H | H | H |
| HGDP01386 | `rcrs` | H | H 0.842 medium | H 0.842 medium | H | H | H | H |
| HGDP01102 | `rsrs` | D4b2b2 | D4b2b2 0.899 medium | D4b2b2b 0.899 medium | D4b2b2b | D4b2b2b | D4b2b2b | D4b2b2b |
| HGDP01102 | `rcrs` | D4b2b2b | D4b2b2 | D4b2b2b 0.899 medium | D4b2b2b | D4b2b2b | D4b2b2b | D4b2b2b |

No candidate changes HGDP01102. Its move is the count test's, not A30's: D4b2b2b's own
branch has two sites for (16172C, on 55 branches of the `rsrs` tree, and 16223C, on 27)
and one against (8577G, on 3), below D4b2b2, whose branch is supported. On `rcrs` both
tools call D4b2b2b.

## `EHCAW` in the classifier, `92f4130`

The real-data rows of the first pass are `EHCA`'s through the CLI; `EHCAW`'s there are
the harness's. Through the CLI with `EHCAW` built, every column but provenance:

- popmix-fast at `11c6a18`, phase 3 FASTA and VCF and the golden set on `rcrs`, `rsrs`,
  `rcrs17` (50 commands, 263 s, 0 failed): 15,591 calls, 2 differ from `331e8ff`, HG04182
  on `rsrs` from the FASTA and from the VCF (`D4j+16311T!` 0.899 medium to D4 0.899
  medium). The harness's `EHCAW`, walked, equals the CLI's call in 15,591 of 15,591, and
  the deeper of `EHCA` and `EHCW` in all. The moved calls of `EHCS`, `EHCA`, `EHCW` and
  `EHCAW` on these sets are the same 188 rows as in the first pass.
- popmix-fast, 12 BAMs on two trees, 24 calls: the 11 any candidate moved in the first
  pass (HGDP01386, HGDP00905, HGDP00976, HGDP01207, HG02439, HG00351, HG02031 at
  `92f4130`; HG00179, HG00614, HG01341, HG03971 at `11c6a18`) and HGDP01102. 1 differs
  from base: HGDP01386 on `rsrs`, `H 0.841 medium` with `BACKED_OFF` where base has `H3am
  0.841 medium`. The harness's `EHCAW` equals the CLI's call in 24 of 24.
- Laptop at `92f4130`, phase 3 FASTA and golden on three trees: 7,989 calls, 1 differs
  (HG04182 on `rsrs`), as on the VM.
- Not run with `EHCAW` built at those commits: the other 1,316 BAMs on two trees and
  AADR's 100. They were run at `5d9c27c`: the section "The full pass with `EHCAW` built".

## The number 10

Where it comes from. `evehap.core.branch_evidence.branch_recurrence` counts, on the tree
in use, the branches that change to each state: one count for each (position, state the
node has after the branch). 182T and 182C are counted apart, so a change and its return
are two states, and a branch that changes to T counts for 182T whether the tree writes it
`182T`, `182T!` or `182T!!`. A30 (TASKS.md A30) calls a site against stable when its
state is on fewer than 10 branches (`STABLE_CONFLICT_BRANCHES`); `EHCW` and `EHCAW` ask
the same of one site for. The number was not chosen here. 182T is on 15 branches of the
`rcrs` tree and 10 of the `rsrs` and `rcrs17` trees (6776C on 3 of each): on `rsrs` it is
unstable by one branch.

`EHCW` at other numbers, in the harness, against base (`moved_calls.variants.tsv`):

| Site for on fewer than | Simulation, 80,000 | Phase 3 FASTA, VCF and golden on three trees, 15,591 | People | HGDP01386's pattern on `rsrs` |
|---|---|---|---|---|
| 5 (`EHCW5`) | 0 | 20 | 4 | H |
| 10 (`EHCW`) | 0 | 6 | 3 | H |
| 20 (`EHCW20`) | 0 | 2 | 1 | H3am |
| any number (one strong site for is enough) | 0 | 0 | 0 | H3am |

With no number the rule is `EHC`, the base: a node the walk tests has a strong site for
on its own branch. A smaller number refuses more: at 5, HG00119 (T1a1 to T1) and, on
`rsrs` and `rcrs17` too, NA20289 and NA20341 (L1b1a4a to L1b1a), every one away from
Haplogrep 3. The HGDP01386 row is the hand-made case of the tests, not a BAM run. So
`EHCW` fixes HGDP01386 at any number from 1 to 10 and not from 11 up, and each lower
number costs calls Haplogrep 3 confirms: the number is not fitted to the sample, but the
sample sits on its edge.

The weights do not give a better rule (`EHCWw`: the site for must weigh more than 6.3,
the weight of a state on 10 branches). In `weights.txt` and `weights-rcrs-17.txt` the
weight is a falling function of the same count (10 for a state on 1 branch, 8.9 on 2,
6.3 or 6.1 on 10, 1.0 on the most recurrent), and a state the file does not list weighs
5. In `weights-rsrs.txt` a state the RSRS tree returns to has the weight of the rare
change: 182T weighs 10 there, 16311C 8.8, 16189C 8.8. `EHCWw`: simulation 0 differ;
phase 3 12 differ (NA20289 and NA20341 on all three trees, FASTA and VCF); HGDP01386's
pattern stays H3am, and HG04182 stays `D4j+16311T!`.

A form with no number of its own (`EHCWR`, `EHCAR`): the site for is compared with the
site against. `EHCWR` refuses a node A30 would refuse when every strong site for below
the contradicted ancestor is at a state on more branches than that ancestor's least
recurrent stable site against; `EHCAR` refuses only where `EHCA` and `EHCWR` both do.
For HGDP01386 that is 10 branches against 3, not 10 against a threshold of 10; for A5a1b
1 against 3, for H3b 3 against 3 (`rcrs`) or 1 against 3 (`rsrs`). Measured on the laptop
only, phase 3 FASTA and golden on three trees, 7,989 calls: `EHCWR` 13 differ (7 people,
three of them `L3b1a+@16124*` to L3b1a; all 10 with a Haplogrep 3 call away from it);
`EHCAR` 1
differs, HG04182 on `rsrs`, the same call `EHCAW` moves. Hand-made cases: HGDP01386's
pattern is H under both, A5a1b and L1b1a4a are kept by `EHCAR`. `EHCAR` was then built
and run on everything: the section "`EHCAR`, measured fully" below.

## The moved calls read from the tree

Sites as the sample shows them; the number in brackets is how many branches of the tree
change to the state (`rcrs` tree unless said).

| Sample (input) | Deeper call (base) | Shallower call, and which candidates give it | For the deeper node | Against, between the two | Which looks right |
|---|---|---|---|---|---|
| HGDP01386 (reads, `rsrs`) | H3am | H: all four | 182T [10] | H3: 6776C [3] | H. The one site for is a recurrent one, written as a double back mutation; H3's own site is absent. Haplogrep 3: H |
| HG04182 (FASTA, VCF, `rsrs`) | `D4j+16311T!` | D4: `EHCA`, `EHCW`, `EHCAW`, `EHCS` | 16311C [138] | D4j: 11696A [6] | D4. The node is D4j with the tree's most recurrent site, and D4j's own site is absent. Haplogrep 3 calls the deeper node from the FASTA |
| HG01518 (FASTA, VCF) | J1c3a2 | J1c3: `EHCA`, `EHCS` | 9836C [1] | J1c3a: 9548A [9] | J1c3a2. 9836C is on no other branch of the tree. Haplogrep 3: J1c3a2 |
| HG02439 (FASTA, VCF, reads) | L2a1a2b | L2a1a: `EHCA`, `EHCS` | 3336C [4] | L2a1a2: 16286T [8] | L2a1a2b, less surely: the site for is rarer in the tree than the one missing. Haplogrep 3: L2a1a2b |
| HGDP00976 (reads) | B5a1c1 | B5a1: `EHCA`, `EHCS` | 10523G [1] | B5a1c: 10325A [8] | B5a1c1. Haplogrep 3: B5a1c1 |
| HG02837 (VCF) | L2b3c | L2b: `EHCA`, `EHCS` | not read by hand | | Haplogrep 3: L2b3c |
| NA20289, NA20341 (FASTA, VCF), HGDP00905 (reads, `rcrs`) | L1b1a4a | L1b1a: `EHCW` | 13194A [16], 8790A [11] | L1b1a1'4: 16114A [6] | L1b1a4a: two sites for, one against. On `rsrs` 8790A is on 9 branches and `EHCW` keeps HGDP00905 as L1b1a4a: the threshold of 10 decides. Haplogrep 3: L1b1a4a |
| HG00179 (FASTA, reads) | H10e | H10: `EHCS` | 16221T [4] | `H10+(16093)`: 16093C [97] | H10e. The node between is a hotspot placeholder |
| HG00614 (FASTA, reads) | Z3 | Z: `EHCS` | 10208C [1] | `Z+152`: 152C [276] | Z3 |
| HG00351 (reads) | U5a2a1e | U5a2a1: `EHCS` | 14198A [2] | `U5a2a1+152`: 152C [276] | U5a2a1e |
| HG01620 (FASTA) | V2b | V: `EHCS` | 14770T [2] | V2: 13105G [25] | V2b |
| NA12717 (FASTA) | H1b1 | `H1+16189`: `EHCS` | 3796G [7] | H1b: 16356C [18] | H1b1 |
| HG02031 (reads) | M7b1a1f | M7b1a1: `EHCS` | 8110C [2] | `M7b1a1+(16192)`: 16192T [35] | M7b1a1f |
| HGDP01207 (reads) | M11a'b | M11: `EHCS` | 13074G [2] | `M11+200`: 200G [46] | M11a'b; Haplogrep 3 is deeper still (M11a) |
| NA20801 (FASTA, golden) | HV1b2 | HV1b: `EHCS` | 3547G [2], 6023A [9] | own branch 16189C [111]; `HV1b+152`: 152C [276] | HV1b2: both sites against are hotspots |
| HG03971, NA21143 (FASTA) | M5c1 | M5: `EHCS` | 4851T [1], 6413C [5], 13368G [1]; M5c: 5319G [8] | own branch 150T [95], 13708A [55]; M5c: 575T [3]; M5b'c: 13368A [12] | M5c1: four for, and three of the four against are recurrent or undone below |
| HG01341, HG02256 (FASTA, reads) | C1d2, C1d1 | C1d: `EHCS` | 10834T [2]; 7697A [2] | `C1d+194`: 194T [23] | The deeper call. Haplogrep 3 has C, above both |
| NA19099 (FASTA) | L2a1m1a | L2a1m: `EHCS` | 8553T [2] | L2a1m1: the deletion at 8281 [23] | Open: the 9-base deletion is not shown as read from the ungapped FASTA. Haplogrep 3: L2a1m |
| HG03870 (FASTA) | M39b1 | M39'70: `EHCS` | 463T [3], 9374G [2]; M39b: 485C [6]; M39: 1811G [6], 15938T [1] | M39b: 153G [23]; M39: 66T [2] and three insertions or deletions at 55 to 65 | Open: five for and five against, four of the five against in one stretch the FASTA cannot show. Haplogrep 3: M39'70 |
| HG01747, NA12286 (FASTA, `rsrs`) | `H1+16311T!`, `H1+16278!` | H: `EHCS` | 16311C [138]; 16278T [49] | H1: 3010A [15] | H looks right, and no candidate but `EHCS` says so: the site against is recurrent, so A30 never refused these, before A42 or since. Haplogrep 3 calls the deeper node |

Of the calls `EHCA` takes back beyond `EHCAW`'s (HG01518, HG02439, HGDP00976, HG02837),
each read has a site for the deeper node that the tree changes on 1 to 4 branches, and
Haplogrep 3 calls the deeper node. The two people `EHCAW` moves each have one site for,
on 10 and on 138 branches, below a node whose own site is absent.

## `EHCAR`, measured fully (`3023d5a`)

On the owner's ruling R-227 ("measure the no-constant form fully, then decide") `EHCAR`
is built in the classifier at `3023d5a` in place of `EHCAW`, which stays in the harness.

The rule. On complete input, for a sample nearer the node its walk starts from than the
reference, a node A30 would refuse (it lies below an ancestor whose branch shows no
strong site for and a site against at a state on fewer than 10 branches) is refused only
where both hold: every strong site for on the node's own branch and the branches between
it and that ancestor is at a state on more branches of the tree than the least recurrent
of that ancestor's stable sites against; and over every branch from the node up to where
the walk would stop with A30 applied, the strong sites for are no more than the sites
against. With several sites the rarest site for is compared with the rarest stable site
against. A tie is not "more": a site for on as many branches as the site against keeps
the node. It has no number of its own, but A30's 10 still decides which ancestor counts
as contradicted, and the comparison is of two branch counts of the tree in use.

Against base `331e8ff`, on popmix-fast (the same sets and commands as the first pass,
`evehap classify` built with `EHCAR`; 327 commands, 3,953 s, 0 failed):

| | Calls | Differ from base |
|---|---|---|
| Simulation (1,623 s on 40 workers; control 0 differ; calls sha256 `1b624321c82de2bfceab579701fc92454e1f221e85a9a50290904219282883ab`) | 80,000 | 0; 0 on input that is not complete |
| Phase 3 FASTA, `rcrs` / `rsrs` / `rcrs17` | 2,534 each | 0 / 1 / 0 |
| Phase 3 VCF, `rcrs` / `rsrs` / `rcrs17` | 2,534 each | 0 / 1 / 0 |
| Golden set, three trees | 129 each | 0 |
| HGDP BAMs, `rcrs` / `rsrs` | 828 each | 0 / 1 |
| NYGC BAMs, `rcrs` / `rsrs` | 500 each | 0 / 0 |
| AADR BAMs, `rcrs` | 100 | 0 |
| Real data, total | 18,347 | 3 |

Every column but provenance; each of the 3 is a moved call, and the harness's `EHCAR`
equals the CLI's call in 18,347 of 18,347. The 3 (`moved_calls.3023d5a.tsv`, with the 31
of `EHCWR`) are `EHCAW`'s: HGDP01386 on `rsrs` (H3am 0.841 medium to H 0.841 medium,
toward Haplogrep 3's H) and HG04182 on `rsrs` from the FASTA and the VCF (`D4j+16311T!`
0.899 medium to D4 0.899 medium; away from the FASTA call, and for the VCF on `rsrs`
there is no valid comparison; on `rcrs` Haplogrep 3 calls HG04182 D4 from the FASTA and
from the VCF, as eveHap does). Of A42's 600 one-step moves 0 are taken back, of the 213
deeper ones 3, each fully. No quality label changes, no new no-call, 0 moves on input
that is not complete. Exact and less-specific counts against Haplogrep 3 are `EHCAW`'s
in the table above, set by set. HGDP01386 on `rcrs` is H 0.842 medium and HGDP01102 is
D4b2b2b 0.899 medium on both trees, as at base.

`EHCAR` beside `EHCAW`, the harness's rows of both in the same pass: 18,347 real calls, 0
differ; 80,000 simulated calls, 0 differ.

The four cases neither rule touches, on `rsrs` from the FASTA and the VCF, are unchanged
under `EHCAR`: HG01747 `H1+16311T!` 0.865 medium, NA12286 `H1+16278!` 0.895 medium,
HG01171 `A2+(64T) +16189T!` 0.899 medium, NA20808 H55b 0.895 medium. Their site against
is on 15 to 19 branches, so no ancestor is contradicted for A30, and the comparison is
never asked.

What it depends on. Two branch counts of the tree in use, and nothing else: a tree
update that adds or removes a branch with either state can move the call.

| Case | Site for, branches (`rcrs` / `rsrs` / `rcrs17`) | Site against | Under `EHCAR` | What would change it |
|---|---|---|---|---|
| HGDP01386 (`rsrs`) | 182T: 15 / 10 / 10 | 6776C: 3 / 3 / 3 | H | 182T on 3 branches or fewer, or 6776C on 10 or more |
| HG04182 (`rsrs`) | 16311C: 182 / 138 / 138 | 11696A: 6 / 6 / 6 | D4 | nothing near |
| A5a1b off A5a1 | 16160G: 1 / 1 / 1 | 14944T: 3 / 3 / 3 | A5a1b | 16160G on 4 branches |
| H3b off H3 | 2581G: 3 / 1 / 1 | 6776C: 3 / 3 / 3 | H3b | on `rcrs` a tie: one more branch with 2581G, or one fewer with 6776C, and it is H |
| L1b1a4a off L1b1a1'4 (NA20289, NA20341, HGDP00905) | 13194A: 16 / 11 / 11; 8790A: 11 / 9 / 9 | 16114A: 6 / 6 / 6 | L1b1a4a | not the counts: both sites for are commoner, and it is kept because two for outnumber one against |
| HG01518 J1c3a2, HGDP00976 B5a1c1, HG02439 L2a1a2b (`rcrs`) | 9836C: 1; 10523G: 1; 3336C: 4 | 9548A: 9; 10325A: 8; 16286T: 8 | kept | HG02439: 3336C on 9 branches |

`EHCAW` on the same cases turns on one comparison each, the site for against 10: 182T
on `rsrs` is on exactly 10 and is the only one on the edge; the next nearest is 8790A, on
9 of `rsrs`, which does not decide its call.

Where the two rules part. `EHCAR` refuses every node `EHCAW` refuses (a site against
that A30 counts is on fewer than 10 branches, so a site for on 10 or more is commoner)
and also a node whose site for is on fewer than 10 branches but more than the site
against. No real or simulated sample here has that. To see how much of the tree does,
every node's sequence was made with its parent's branch put back to the state before it
(5,635 on `rcrs`, 4,809 on `rsrs`; complete FASTA input, laptop, harness rows), and the
cases where `EHC`, `EHCAW` and `EHCAR` do not all agree were given to Haplogrep 3 (the
build on popmix-fast that the validation uses) on the same tree (`census_where_rules_part.tsv`):

| | `rcrs` | `rsrs` |
|---|---|---|
| Cases | 5,635 | 4,809 |
| The node is called: before A42 / `EHC` (base) | 1,476 / 3,564 | 1,081 / 2,866 |
| The node is called: `EHCAW` / `EHCAR` | 3,563 / 3,475 | 2,842 / 2,742 |
| `EHCAW` backs off where base does not | 1 | 25 |
| ... Haplogrep 3 calls the node / the shallower call / another | 1 / 0 / 0 | 11 / 13 / 1 |
| Only `EHCAR` backs off | 88 | 100 |
| ... Haplogrep 3 calls the node / the shallower call / another | 84 / 4 / 0 | 80 / 13 / 7 |
| ... of them decided by one branch (4 against 3, 2 against 1) | 62 | 70 |
| One site each side on the same number of branches, kept by the tie | 88 | 105 |

So where only `EHCAR` backs off, Haplogrep 3 calls the deeper node in 164 of 188 cases,
and 132 of the 188 turn on a difference of one branch between two rare states; another
193 are kept only because the two counts are equal. H1c2 without H1c's 477C is the
hand-made case in the tests: 12858T on 2 branches against 477C on 1, H1 under `EHCAR`,
H1c2 under `EHCAW`. These are made sequences, not people, and Haplogrep 3's call is
concordance; they show where each rule would act, not how often people have the pattern
(0 of 18,347 calls here).

## The full pass with `EHCAW` built (`5d9c27c`)

After the owner's choice the classifier was built with `EHCAW` again (`f9fb903`; the code
under `evehap/` is that of `92f4130`) and the lead ran the pass of the first section's
sets and the simulation on popmix-fast at `5d9c27c` on 2026-12-31, against base
`331e8ff`. The numbers here are as the lead read them from the job's log and its
comparison at 20:50Z. The result files stayed on the VM, in
`~/evehap/a42-cumulative-5d9c27c/`, and are not in this directory: no file here was made
by this pass.

- The job: BAM slices copied 18:58:11Z to 19:05:23Z (1,656 and 1,000 files, 0 missing);
  simulation 19:05:23Z to 19:35:29Z; real sets 19:35:29Z to 20:48:16Z, 327 commands, 0
  failed, the error log empty; the scratch copies deleted.
- Real sets, `evehap classify` at `5d9c27c` against `331e8ff`, every column but
  provenance: 18,347 calls, 3 differ, each a moved call.

  | Set | Tree | Calls | Differ |
  |---|---|---|---|
  | Phase 3 FASTA | `rcrs` / `rsrs` / `rcrs17` | 2,534 each | 0 / 1 / 0 |
  | Phase 3 VCF | `rcrs` / `rsrs` / `rcrs17` | 2,534 each | 0 / 1 / 0 |
  | Golden set | `rcrs` / `rsrs` / `rcrs17` | 129 each | 0 / 0 / 0 |
  | HGDP BAMs | `rcrs` / `rsrs` | 828 each | 0 / 1 |
  | NYGC BAMs | `rcrs` / `rsrs` | 500 each | 0 / 0 |
  | AADR BAMs | `rcrs` | 100 | 0 |

  The HGDP call is HGDP01386: `H3am` 0.841 medium to `H` 0.841 medium, Haplogrep 3's
  call. Control: the harness's walk of eveHap's rule differs from the CLI's call in 0 of
  18,347, and no row was flagged by the comparison.
- The harness's candidates on the same pass, calls differing from base of 18,347: `EHCS`
  181, `EHCA` 22, `EHCW` 8, `EHCAW` 3, `EHCWR` 31, `EHCAR` 3, as in the passes above.
- Simulation, 80,000 samples in 1,772 s on 40 workers: control 0 differ; eveHap at
  `5d9c27c` against eveHap at `331e8ff`, 80,000 calls, 0 differ; `EHCAW` 0; `EHCS` 7.
- Identity with the measurements above. The CLI's call at `5d9c27c` against the
  harness's `EHCAW` row recorded in the pass at `3023d5a`: 18,347 calls, 0 differ. The
  CLI's row at `5d9c27c` against the CLI's row at `11c6a18`, every column but provenance:
  15,591 rows (phase 3 FASTA and VCF and golden on three trees), 0 differ.

So the moved calls of this pass are the three `EHCAW` rows of `moved_calls.tsv` here
(HGDP01386 from reads on `rsrs`; HG04182 from the FASTA and from the VCF on `rsrs`), made
in the first pass and tied to this head by the identity check, not written again from it.

## What is not shown

- `EHCAW` rests on the number 10. 182T is on exactly 10 branches of the `rsrs` tree; on 9
  it would count as stable and HGDP01386 would be H3am again. A tree update can move it.
  `EHCAR` does not have that edge; it has the ties and one-branch margins of the section
  above.
- The same shape with the site against at a recurrent state (HG01747, NA12286, HG01171,
  NA20808 on `rsrs`) is untouched by `EHCA`, `EHCW` and `EHCAW`: A30 never applied there.
- HGDP01102 is untouched by all four.
- CRAM input and the mitoLeaf tree were not run. Haplogrep 3 was not run again; its calls
  are the stored ones.
