# A42: on complete input, the count test and the contradicted-ancestor rule

The proof lists for TASKS.md A42. Base `d38594e` (2.0.0rc2), with the measurement harness
at `c4d999e` (nothing under `evehap/` differs between the two). Built in two halves: the
count test at `1bb03c2`, the contradicted-ancestor rule (TASKS.md A30) at the commit after
it. Run on a Mac laptop on 2026-12-30, but for the simulation, which ran on the popmix-fast
VM. The whole of it was then run on that VM at `331e8ff`, the commit that holds both halves:
the simulation, every real input set base against branch, and the stored validation results
(the last section).

Agreement with Haplogrep 3 is concordance, not accuracy.

## What was built

The owner chose "e plus dropping" on 2026-12-30: on complete input a branch is supported
when more sites are for it than against (rule E), and the contradicted-ancestor rule
(TASKS.md A30) is not applied (rule H). E was built first, at `1bb03c2`. Without A30,
complete input a few variants from the reference is called a deep unrelated node: the rCRS
with 5459T is D4a1g, with 2759C L0a1a1 (with 10420G beside it too), with 5563A and 14106C
L0a1b2 (`pinned_cases.tsv`). Those are the cases A30 and A36 were written for. So A30 is
dropped with a guard.

The owner approved a guard the same day ("yes, build the guard"), put to her as a count:
on complete input keep A30 only when the sample's row at the reference's haplogroup would
list at most 3 private variants (`REFERENCE_FALLBACK_MAX_PRIVATE`). The harness measures
it as candidate `EHN`. It was built first and failed a pinned A36 test: the rCRS with
5563A, 14106C and two variants no node has (four private variants;
`tests/test_core/test_backoff_reference_cap.py`) must be no call and was L0a1b2, 0.514
`low`; the rCRS with 5459T and three more was D4a1g, with 2759C and three more L0a1a1.

**What is built is a comparison, which the owner accepted on 2026-12-30** (coord ruling
R-148: asked "Do you accept the comparison form of the guard? (On complete input the
contradicted-ancestor rule is kept when the sample differs from the reference sequence by
no more than it differs from the node the walk starts from; this replaces the 'at most 3
private variants' form approved in R-143.)", she answered "yes"). Her earlier rulings are
R-131 ("e plus dropping") and R-143 ("yes, build the guard"); on the quality labels of the
moved calls she ruled "as built" (R-145): no cap and no new warning. On complete
input A30 is applied to a sample that is no nearer the node the back-off starts from than
the reference: it has no more variants than it has differences from that node's expected
states (`evehap.core.backoff.nearer_reference`; candidate `EHC` in the harness). It has no
number of its own, and a tie keeps A30. A sample passes it only if it carries more than
half of what the node expects.

Complete input is at least 0.99 of the 16,569 positions shown and, for BAM or CRAM, a mean
read depth of at least 15 (`evehap/core/complete_input.py`).

## The two guards

| | Variants | Differences from the start node | Count form (`EHN`) | Comparison (`EHC`, built) |
|---|---|---|---|---|
| 27 `rcrs` and 24 `rsrs` rows A30 held back | 11 to 78 | 1 to 13 (smallest margin 9) | A30 dropped | A30 dropped |
| rCRS with 1 to 3 private variants, one a distant node's | 1 to 3 | 34 to 84 | A30 kept | A30 kept |
| the same with 4 or more | 4 or more | 37 to 86 | A30 dropped: D4a1g, L0a1a1, L0a1b2 | A30 kept: as before A42 |

A scan of 300 nodes a tree (seed 20261230), each as three whole sequences, every
candidate walked by the harness; a cell is the calls that differ from the rule before the
second half (`E`), `rcrs` / `rsrs`:

| Sequence | Sequences | `EHN` | `EHC` |
|---|---|---|---|
| rCRS with the node's own branch variants | 300 / 298 | 64 / 52 | 2 / 1 |
| rCRS with its and its parent's branch variants | 300 / 300 | 145 / 117 | 1 / 3 |
| the node's sequence, its parent's branch put back | 300 / 300 | 108 / 101 | 108 / 101 |

In the third row both equal A30 dropped (`EH`) in every sequence.

The 7 the comparison lets move are long branches near R of which the sample carries more
than half: R1a (15 variants, 14 differences from R1a*), R30b1 (21 and 13; 22 and 12 with
its parent's), P8 (17 and 13; 18 and 12), R1a1 (17 and 13), U2b2 (17 and 15). Each is
called the node, where the rule before gave R. That is the rule working as defined: the
rCRS with all 21 variants of R30b1's own branch is nearer R30b1 than the reference. Ties
(variants equal to differences) were 5 and 3 of the 900 and 898; one of them changes a
call: on `rsrs` the rCRS with R0b's 13 branch variants differs from R0b at 13 sites and
stays R0, where dropping A30 on a tie would make it R0b.

On the reference's own lineage, both trees: the rCRS is H2a2a1; with 263G H2a2a; with
8182T H2a2a1e, also with five private variants beside it; with 6632C and 16051G H2a2a1c.
The reference's haplogroup expects nothing on either tree, and the guard counts the
sample's variants against the reference sequence, so it does not depend on where H2a2a1
sits in the tree, nor on the tree holding it.

Not measured: real sequences near the reference with a contradicted ancestor (none among
the 2,534). The 80,000-sample simulation under `EHC` is in the last section.

## The pinned sequence that changed, and Haplogrep 3

H3b's sequence with 6776 put back to rCRS's T (off H3's branch, 6776C; H3b's own 2581G
shown) was pinned as H by `test_a_node_below_a_contradicted_ancestor_backs_off_above_it`;
on complete input it is now H3b (0.945 `high` on `rcrs`, 0.930 on `rsrs`). That test now
gives the sequence without 200 positions, which is not complete input, and still expects
H; the whole sequence is `test_h3b_without_h3s_site_is_h3b_on_complete_input`.

Haplogrep 3.3.2 on popmix-fast, 2026-12-30, rank 1, on the three hand-made sequences
(FASTA sha256 `2317924b3cff95e893e88a78fbe0da11569d80101cd19be67f57b5fba177b24d`; the
sequences are the same for both trees), trees
`evehap-bundled-rcrs@75fde97f82642daf1c7e619a643eaa94dd6b98ca` and
`evehap-bundled-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9`, as the lead reported it
(its output files are not here):

| Sequence | eveHap | Haplogrep 3, `rcrs` | Haplogrep 3, `rsrs` |
|---|---|---|---|
| H3b with 6776T | H3b | H3b 0.9447 | H3b 0.9676 |
| A5a1b with 14944C | A5a1b | A5a1b 0.9683 | A5a1b 0.9626 |
| B4i1 with 6302A | B4i1 | B4i1 0.9759 | B4i1 0.9667 |

## Files

- `moved_calls.tsv`: every call that moved from `d38594e` to this commit, A42 as a whole,
  with Haplogrep 3.3.2's stored call for the sample and where eveHap's call lies against
  it before and after (`validation.scoring`: `ancestor`, eveHap is less specific;
  `descendant`, more). `class` is the new call against Haplogrep 3's: `equal`, `nearer`,
  `deeper` or `other lineage`. `moved_by` is `count` (moved at `1bb03c2`), `a30` (moved by
  the second half) or `both` (moved by each, so the old and new calls here span the two).
  Sets `fasta.rcrs` and `fasta.rsrs` are the 2,534 sequences of the 1000 Genomes phase 3
  chrMT FASTA, ungapped as `../1kg-phase3/README.md` describes (sha256
  `6df01302aaa70a594c3c8e544529f3b5bd200839f82f32691815d833c1db07e4`, checked), each
  classified by `evehap classify --tree-type T --output-format tsv` at both commits and
  compared on every column. Sets `golden.*` are the 129 records of
  `tests/fixtures/golden` on `rcrs`, `rsrs` and `rcrs17`; they are among the 2,534.
- `a30_rows.tsv`: every call the second half moved, `1bb03c2` to this commit: the rows
  A30 held back. `indel_branch_between` names each branch between the two calls that
  changes an insertion or deletion, and how the sample was read there;
  `indel_expected_not_shown` each insertion or deletion the new call expects that the
  sample, as read from the FASTA, does not carry (`not read` for the golden rows, which
  are among the 2,534).
- `pinned_cases.tsv`: the cases the A30, A36 and A40 tests pin, as whole sequences (FASTA,
  or reads at 30x), under the rule before, the count test alone (`1bb03c2`), A30 not
  applied with the standing branch test (`H`), with the count test (`EH`), kept beside the
  reference by the count (`EHN`), and the rule as built (the comparison, `EHC`), which
  gives the same as `EHN` in all 24. Each cell is call, score, quality label, and
  `fallback` or `backed_off`. 22 of the 24 are as before A42; H3b with 6776T is H3b on
  both trees.
- `simulation_candidates.txt`: the truth simulation, 80,000 samples (seed 20261206), with
  every candidate's call recorded beside eveHap's own, at harness commit `0081f54`
  (2.0.0rc1) on popmix-fast, 2026-12-30, 1,540 s on 40 workers. `E` is the count test;
  `EH` and `EHN` were added to the harness afterwards and are not in that run; `H` (A30
  not applied, the branch test as it was) moved none of its 12,926 complete samples. The
  per-sample calls (`calls.tsv.gz`, 2.7 MB, sha256
  `bdf1b58041b95f3c805df6daf6a498a06e8e3d860bd6bba9b3d45518f38cc6db`) are not committed.
- `simulation_moved_expected.tsv`: the 25 samples of that run that rule E moved, read from
  its `calls.tsv.gz`: the rows of `tests/truth/simulation/results/` expected to differ when
  the simulation is run again at this commit. A run at `1bb03c2` with `EHN` recorded
  moved 0 samples against the rule built there (as the lead reported it; its files are
  not here), so the second half was expected to add none. The run at `331e8ff` moved
  exactly these 25 (the last section).
- `simulation_candidates.331e8ff.txt`: the same harness at `331e8ff`, on popmix-fast,
  2026-12-30, 1,402 s on 40 workers, with `before`, `E`, `EH`, `EHN` and `EHC` recorded
  beside `current`. Its per-sample calls (`calls.tsv.gz`, 3.7 MB, sha256
  `856a7409e1a966f1f3d05b74f3939829296ec13708106aa808b9a39e13eb5ebc`) are not committed.
- `moved_calls_vm.tsv`: every call that moved between `d38594e` and `331e8ff` in the runs
  on the VM, 813 rows: the phase 3 FASTA and VCF on `rcrs`, `rsrs` and `rcrs17`, and the
  NYGC and HGDP reads on `rcrs` and `rsrs`. Each row has the old and new call, score and
  quality, `direction` (the steps the new call lies below the old one, with the tree rooted
  at the most recent common ancestor, `evehap.core.ancestry.phylogenetic_parents`),
  `old_vs_new` (the old call against the new as `validation.scoring` reads the tree file),
  Haplogrep 3.3.2's stored call where there is one and both calls against it, the row's
  `coverage` and `depth`, whether the input is complete, the minor-haplotype fields, and the
  columns that differ. For the reads Haplogrep 3's call is from the VCF made of the same
  reads (HGDP, `rcrs`), their consensus FASTA (HGDP, `rsrs`) or the curated phase 3 FASTA
  (NYGC); for the VCF on `rsrs` it is not a valid comparison (`../1kg-phase3/README.md`).

## Counts

Rows compared on every column but provenance (`evehap_version`, `tree_sha256`,
`weights_sha256`, `reference_md5`, `options`); a row differs only where its call moved.
Between `d38594e` and this commit the golden runs read copies of the file at two paths, so
their `input` column is not compared there.

| Set | Calls | Moved at `1bb03c2` | Moved by the second half | By both | Moved, A42 as a whole | Differ with the same call |
|---|---|---|---|---|---|---|
| `fasta.rcrs` | 2,534 | 118 | 27 | 3 | 142 | 0 |
| `fasta.rsrs` | 2,534 | 81 | 24 | 3 | 102 | 0 |
| `golden.rcrs` | 129 | 10 | 4 | 2 | 12 | 0 |
| `golden.rsrs` | 129 | 6 | 3 | 2 | 7 | 0 |
| `golden.rcrs17` | 129 | 8 | 3 | 2 | 9 | 0 |

Every old call is an ancestor of the new one: each move is one or more steps deeper on
the same lineage. (On `rcrs17`, `validation.scoring` reads L3'4, NA18881's call at
`d38594e`, as on another lineage than L3f1b1a; that is how it reads that node of that tree
file, not a move between lineages.)

Where eveHap's call lies against Haplogrep 3's:

| Set | | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|
| `fasta.rcrs` | `d38594e` | 2,318 | 173 | 42 | 1 |
| | `1bb03c2` | 2,424 | 64 | 45 | 1 |
| | now | 2,451 | 37 | 45 | 1 |
| `fasta.rsrs` | `d38594e` | 2,295 | 159 | 72 | 8 |
| | `1bb03c2` | 2,372 | 82 | 72 | 8 |
| | now | 2,395 | 58 | 73 | 8 |

The moved calls by class against Haplogrep 3's call:

| Set | Half | Equal | Nearer | Deeper | Other lineage |
|---|---|---|---|---|---|
| `fasta.rcrs` | first, 118 | 109 | 3 | 5 | 1 (as before) |
| | second, 27 | 27 | 0 | 0 | 0 |
| | whole, 142 | 136 | 0 | 5 | 1 (as before) |
| `fasta.rsrs` | first, 81 | 77 | 3 | 1 | 0 |
| | second, 24 | 23 | 0 | 1 | 0 |
| | whole, 102 | 100 | 0 | 2 | 0 |

### The first half, `d38594e` to `1bb03c2`

- Deeper than Haplogrep 3, 5 on `rcrs` and 1 on `rsrs`. HG02600, HG03491 and HG03604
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
  L3'4 0.844 (`rsrs` 0.853) to L4 0.667. The second half moves each of them again, to
  Haplogrep 3's call (below). 82 of the 118 `rcrs` moves and 47 of the 81 `rsrs` ones
  went from `medium` to `high`.

### The second half, `1bb03c2` to this commit

27 calls on `rcrs` and 24 on `rsrs`, each to the sample's best-scoring node, which the
back-off had started from and A30 had refused (`a30_rows.tsv`).

- Equal to Haplogrep 3's call: all 27 on `rcrs`, 23 of 24 on `rsrs`.
- Deeper than Haplogrep 3, 1, on `rsrs`: HG01205 is `L3b1a+16124T!` (0.976 `high`; was L3
  0.899 `medium`), where Haplogrep 3 has L3b1a. The sample shows 16124T, that node's one
  site, with nothing against its branch. On `rcrs` the same node is written
  `L3b1a+@16124`, and there Haplogrep 3 calls it too, as eveHap now does.
- On another lineage: none. Nearer without being equal: none.
- A `!`- or `+`-named node: HG01205 as above; HG04182 on `rsrs` is `D4j+16311T!` (0.899
  `medium`, was D4 0.899 `medium`), equal to Haplogrep 3's call; on `rcrs` HG01205 is
  `L3b1a+@16124` and HG02309, HG03108 and HG03370 are `L3b1a+@16124*`, each equal to
  Haplogrep 3's call.
- Quality labels, `rcrs` / `rsrs`: `medium` to `high` 23 / 19; `low` to `high` 2 / 2
  (HG03238 N 0.600 to J1b8 0.920, `rsrs` 0.926; NA18881 L3 0.667 to L3f1b1a 0.966, `rsrs`
  0.960); `low` to `medium` 1 / 1 (NA19383 L4 0.667 to L4b1 0.844, `rsrs` 0.853);
  unchanged at `medium` 1 / 2 (HG02657 R0a to R0a2 on both; HG04182 on `rsrs`). No label
  went down.

### Insertions and deletions the FASTA does not show

The source FASTA cannot hold insertions, and both tools read it with its gaps removed
(`../1kg-phase3/README.md`). Of the rows the second half moved, 13 of 27 on `rcrs` and 12
of 24 on `rsrs` end below a node whose branch is one insertion or deletion and nothing
else, which the sample as read does not carry; that branch is the contradicted ancestor
A30 had stopped at:

| Branch | Change | `rcrs` | `rsrs` | Samples |
|---|---|---|---|---|
| L3b'f | 15944d | 5 | 5 | HG01205, HG02330, NA18881, NA19036, NA19119 |
| C4a'b'c | 2232.1A | 3 | 3 | HG00428, NA18547, NA18548 |
| L2b3 | 15944.1T | 3 | 2 | NA18870, NA19248; HG02804 (`rcrs` only) |
| R0a+60.1T | 60.1T | 2 | 2 | HG01781, HG02657 |

So each of those 25 calls names a haplogroup that expects an insertion or deletion the
input did not show: three insertions this FASTA cannot hold, and 15944d, which was not
read from the ungapped sequence. The row counts it as one conflicting site on the path
(`path_conflicting`) and no warning says so; 12 of the 13 `rcrs` rows and 11 of the 12
`rsrs` rows are `high`.
Haplogrep 3 gives the same call from the same input in all but HG01205 on `rsrs`. Whether
the people carry the change was not checked here (the phase 3 VCF or the 30x reads would
tell). Behaviour was not changed for it.

## The implementation against the harness

The harness walks each candidate over the scores eveHap computed, in code of its own
(`tests/truth/simulation/depth_rules.py`). eveHap's call at this commit against the
candidates recorded at `1bb03c2`, where eveHap's rule was the count test alone, against
`EHC` recorded at this commit, and against eveHap with the count-form guard (a snapshot
of the working tree before the comparison replaced it, every column but provenance):

| Set | Rows | Differ from `EHN` at `1bb03c2` | from `EH` at `1bb03c2` | from `EHC` | from the count-form build |
|---|---|---|---|---|---|
| `fasta.rcrs` | 2,534 | 0 | 0 | 0 | 0 |
| `fasta.rsrs` | 2,534 | 0 | 0 | 0 | 0 |
| `golden.rcrs`, `golden.rsrs`, `golden.rcrs17` | 129 each | 0 | 0 | 0 | 0 |

So on these sequences neither guard holds anything back: no sequence here is near the
reference and below a contradicted ancestor. At `1bb03c2` candidate `E` equalled eveHap's
call there in every row. At this commit the harness's control (`current`, eveHap's rule
walked by the harness) equals eveHap's own call and its `EHC` in every row of every set,
its `before` equals the call at `d38594e`, and its `E` the call at `1bb03c2`.

## Commands

```bash
# harness, at c4d999e, at 1bb03c2 and at this commit (one table per tree)
PYTHONPATH=. python -m tests.truth.simulation.depth_hg3 --fasta ungapped.fasta \
    --haplogrep3 validation/results/1kg-phase3/haplogrep3.fasta.rcrs.txt \
    --tree-type rcrs --workers 2 --out calls.rcrs.tsv
# eveHap's own rows, at d38594e, at 1bb03c2 and at this commit
python -m evehap.cli classify ungapped.fasta --tree-type rcrs -q --output-format tsv \
    --workers 2 -o plain.rcrs.tsv
```

Clock time on the laptop, 2 workers. First half: harness 138 s and 131 s (`rcrs`, `rsrs`)
at the base, 141 s and 150 s at `1bb03c2`; `evehap classify` 246 s and 233 s at the base,
247 s and 244 s at `1bb03c2`; the golden set about 19 s a tree for both. Second half:
`evehap classify` 233 s and 221 s at `1bb03c2`, 235 s and 222 s at this commit; harness
131 s and 123 s, then 133 s and 125 s; the golden set 19 to 20 s a tree at both. (Those
last are of the count-form build; the comparison as committed: 235 s and 229 s, harness
137 s and 134 s, golden 19 to 20 s.)

## The proof on the VM, at `331e8ff`

Run on popmix-fast (44 cores) on 2026-12-30, from `git archive` of `d38594e` (base) and
`331e8ff`, with the Python of the VM's shared environment and `PYTHONPATH` set to the tree:
the VM has no Rust toolchain, and nothing calls the extension module `evehap._core`. Rows are
compared on every column but provenance (`evehap_version`, `tree_sha256`, `weights_sha256`,
`reference_md5`, `options`).

### Simulation

| Run | Command | Seconds | Workers | Samples |
|---|---|---|---|---|
| Truth simulation | `python -m tests.truth.simulation --workers 40 --commit 331e8ff…` | 1,661 | 40 | 80,000 |
| Depth harness | `python -m tests.truth.simulation.depth_run --workers 40 --commit 331e8ff…` | 1,402 | 40 | 80,000 |

The truth simulation against the stored calls of `d38594e`
(`tests/truth/simulation/results/calls.tsv.gz`, of the run at `364d33e`): 80,000 calls, 25
differ, and they are the 25 rows of `simulation_moved_expected.tsv` with the old and new call,
quality and outcome that file gives: 23 from an ancestor to the exact node, 1 to a nearer
ancestor, 1 from no call to exact. Exact 54,965 → 54,989, ancestor 22,146 → 22,123, no call
2,716 → 2,715, wrong 173 → 173, wrong and `high` 11 → 11. Quality: `medium` to `high` 22,
`low` to `high` 1, `medium` unchanged 2. The new results are committed there.

The depth harness (`simulation_candidates.331e8ff.txt`): control, 80,000 samples, 0 where
`current`'s walk is not eveHap's own call; 12,926 samples are complete input. Calls that
differ, of 80,000:

| Candidate | From `current` | From `before` | Of them on input that is not complete |
|---|---|---|---|
| `EHC` (the rule as built) | 0 | 25 | 0 |
| `EHN` (the count-form guard) | 0 | 25 | 0 |
| `EH` (A30 not applied) | 0 | 25 | 0 |
| `E` (the count test, A30 on every sample) | 0 | 25 | 0 |
| `before` | 25 | 0 | 0 |

So on the simulation the second half moves nothing, with either guard or with none, and
`before` differs from `current` in the 25 rows above (23 exact to ancestor, 1 exact to no
call, 1 ancestor to a further ancestor, read from `current`).

### Real data, `d38594e` against `331e8ff`

The input sets of the proofs before this one (TASKS.md R6 and R7), 15,344 calls, each
classified by `evehap classify -q` at both commits, 118 commands, 40 at once, 520 s:

| Set | Input | Tree | Calls | Differ | Call moved | Complete input |
|---|---|---|---|---|---|---|
| 1000 Genomes phase 3, 14 parts | FASTA | `rcrs` | 2,534 | 142 | 142 | 2,534 |
| | | `rsrs` | 2,534 | 102 | 102 | 2,534 |
| | | `rcrs17` | 2,534 | 103 | 103 | 2,534 |
| 1000 Genomes phase 3, `--include-filtered` | VCF | `rcrs` | 2,534 | 147 | 147 | 2,534 |
| | | `rsrs` | 2,534 | 107 | 107 | 2,534 |
| | | `rcrs17` | 2,534 | 108 | 108 | 2,534 |
| AADR | BAM | `rcrs` | 100 | 0 | 0 | 9 |
| HGDP, the first 20 slices | BAM | `rcrs` | 20 | 0 | 0 | 20 |
| NYGC, the first 20 slices | BAM | `rcrs` | 20 | 0 | 0 | 20 |
| Total | | | 15,344 | 709 | 709 | |

Then every HGDP and NYGC slice on both trees, 532 commands of 10 BAMs each (14 to 42 at
once beside the validation runs, some made twice; about 12,480 s of clock time):

| Set | Input | Tree | Calls | Differ | Call moved | Complete input |
|---|---|---|---|---|---|---|
| HGDP, 828 slices | BAM | `rcrs` | 828 | 29 | 29 | 828 |
| | | `rsrs` | 828 | 24 | 24 | 828 |
| NYGC, 500 slices | BAM | `rcrs` | 500 | 28 | 28 | 500 |
| | | `rsrs` | 500 | 23 | 23 | 500 |
| Total | | | 2,656 | 104 | 104 | |

A plain VCF states no coverage and counts as complete. `moved_calls_vm.tsv` lists the 813
rows. Of them:

- **Every row that differs is a call that moved**, and every one is on complete input. No
  row differs with its call unchanged.
- **Every old call is an ancestor of the new one**, with the tree rooted at the most recent
  common ancestor: 600 one step deeper, 75 two, 48 three, 20 four, 26 five, 20 six, 12
  seven, 12 eight. None became shallower, moved to another lineage or became a no-call. On
  `rcrs17`, `validation.scoring` reads 3 samples' old calls (HG03238 `L3`, NA12815 `R`,
  NA18881 `L3'4`; FASTA and VCF) as on another lineage than the new ones (`J1b8`, `H27`,
  `L3f1b1a`): that tree file is rooted at the reference and has no node named for the most
  recent common ancestor, so its branches above the reference read reversed; rooted
  properly each old call is an ancestor.
- **No quality label went down**: 579 rows went from `medium` to `high` and 234 stayed
  `medium`. None of these rows was `low` at either commit: the three calls the first half
  alone left at `low` (above) are `high` or `medium` at `331e8ff`.
- **The minor-haplotype fields** (`minor_haplogroup`, `minor_verdict`): 0 rows changed in
  any set, of the 15,344 and the 2,656.
- **AADR**: 90 of the 100 rows show less than 99% of the genome and 1 more has a mean depth
  under 15; none of the 100 differs, the 9 complete ones included.
- **The FASTA rows** on `rcrs` and `rsrs` are the 142 and 102 of `moved_calls.tsv`, the
  same samples with the same old and new call, score and quality. The VCF moves them and 5
  more on each tree: HG00136, NA07000 and NA12763 (`T2` to `T2b`), NA11894 (`T1` to
  `T1a6`) and HG02837 (`L2b` to `L2b3c`), each now Haplogrep 3's call on `rcrs`.

Quality labels of the moved rows:

| Set | Tree | `medium` to `high` | `medium` unchanged |
|---|---|---|---|
| FASTA | `rcrs` / `rsrs` / `rcrs17` | 107 / 68 / 75 | 35 / 34 / 28 |
| VCF | `rcrs` / `rsrs` / `rcrs17` | 112 / 73 / 80 | 35 / 34 / 28 |
| HGDP BAM | `rcrs` / `rsrs` | 19 / 12 | 10 / 12 |
| NYGC BAM | `rcrs` / `rsrs` | 18 / 15 | 10 / 8 |

The reads that moved, where eveHap's call lies against Haplogrep 3's before and after:

| Set | Tree | Moved | Ancestor to exact | More specific, as before | Exact to more specific | Other lineage, as before |
|---|---|---|---|---|---|---|
| HGDP BAM | `rcrs` | 29 | 28 | 1 (HGDP00817 `B4a5`) | 0 | 0 |
| | `rsrs` | 24 | 22 | 0 | 2 | 0 |
| NYGC BAM | `rcrs` | 28 | 25 | 2 (NA18546 `B4a5`, NA18549 `B4k`) | 0 | 1 (HG00543 `B5a2`) |
| | `rsrs` | 23 | 22 | 1 (NA18549 `B4k`) | 0 | 0 |

The moved reads show 0.99934 to 0.99994 of the genome at a mean depth of 6,777 to 21,225;
every one of the 1,328 slices shows at least 0.9975 at a mean depth of at least 5,943. The
two reads that were Haplogrep 3's call and are now below it, both on `rsrs`: HGDP01102 is
`D4b2b2b` (0.899 `medium`, as before) where Haplogrep 3's call from the consensus FASTA is
`D4b2b2` (on `rcrs` both tools call `D4b2b2b`), and HGDP01386 is `H3am` (0.841 `medium`, was
`H` 0.841 `medium`) where Haplogrep 3 has `H`. `H3am` is the node DEVIATIONS.md D5 names
(`182T!!`); whether that call is right was not looked into here.

### Stored validation results

`../rerun.sh` at `331e8ff`, 14 workers, with the HGDP and NYGC work directories read from a
copy on the VM's disk (`~/evehap/a42-331e8ff/scratch`; the slices live in a bucket since
2026-12-29), as two runs side by side:

| Data sets | Seconds | Inputs |
|---|---|---|
| `1kg-phase3`, `1kg-nygc`, `nygc-vs-evehap` | 3,952 (208, 3,743, 1) | 2,534 records twice on 2 trees; 500 BAMs on 2 trees |
| `hgdp`, `aadr` | 9,526 (9,318, 208) | 828 BAMs on 2 trees; 100 BAMs on 2 trees, three option sets |

The machine was full throughout (the base-against-branch runs beside them), so these times
are not a measure of speed. The new files against the stored ones of `20131fb`, per sample,
on call, quality, warnings and outcome: 15,020 rows in 17 files, 693 differ, 682 of them a
moved call and 11 a row of `1kg-nygc/bam.*.vs-evehap-fasta.json` whose expected call (eveHap's
own from the FASTA) moved. The moved calls per file are those of the tables above (142, 102,
147, 107; 28 and 23; 29, 29 and 24; AADR 0 in all six files).

## Not run

The mitoLeaf tree. `../rc1/README.md` and `../benchmark` are of eveHap before A42.
