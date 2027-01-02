# A43: calls moved by reading a mitoLeaf motif's ambiguous symbol as either state

What moved when an ambiguous symbol in a mitoLeaf motif (`16093Y`, `965c`) stopped being read
as nothing and was read as either of the states it contains (TASKS.md A43,
`docs/design/motif-ambiguity.md`). **Agreement with Haplogrep 3, or with eveHap on another
tree, is concordance, not accuracy**: no sample here has a known true haplogroup.

Run on 2027-01-02 (UTC), twice. First on one Mac laptop, base `3545be0` against the build.
Then, after the build's review and the rebase onto the stack, on a Linux machine: base
`0ca4c01` against the change as it stands (`f2e2cdc`). Each as
`evehap classify INPUT --tree-type mitoleaf --workers 2 -q -o X.tsv --json-output X.json`
(the laptop run with `--workers 1`) with `EVEHAP_DATA_DIR` naming the directory of the
pinned tree, compared row by row on every field of the JSON rows but provenance (`input`,
`tree`, `provenance`). The numbers below are the second run's; the first gave the same for
every set it had.

The branch was rebased once more afterwards, onto `5118a81`, which differs from `0ca4c01`
in tests, documents and CI only: the package's diff from its base is the same, byte for
byte, and the runs were not repeated. The commits named on this page are now `c9312f8`
(the build, `8806e9d` here), `75bc75e` (the refactor, `96959bb`) and `6b80f9b` (the
change as it stands, `f2e2cdc`).

## The data

- **Tree.** The pinned mitoLeaf tree, sha256
  `bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452` (`evehap download`
  fetches and checks it). Its derived weights table is not changed by A43: sha256
  `9a7af58cd51ef60de9b186d63ce05b7a387a2169546c71c32a627231376c2acc` in every row, before
  and after.
- **1000 Genomes phase 3, 2,534 complete sequences**, as a FASTA (sha256 `6df01302...07e4`)
  and as the same sequences written as one HSD file (sha256 `e2122cd4...f7eb`, one token for each
  difference from the rCRS). Public; not in the repository.
- **3,000 GenBank records**, the sample of A35 (`validation/results/a35/`, sha256
  `454baeaf...395e`), as a FASTA. Public; not in the repository.
- **The golden set**, `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz`, 129 of those
  sequences.

## What moved

| Input | Rows | Calls moved | Same call, score moved | Same call, quality moved | Only `expected_mutations` differs |
|---|---|---|---|---|---|
| phase 3 FASTA, `mitoleaf` | 2,534 | 27 | 446 (438 up, 8 down) | 13 (12 up, 1 down) | 1,753 |
| phase 3 HSD, `mitoleaf` | 2,534 | 27, the same 27 | 446 | 13 | 1,753 |
| golden set, `mitoleaf` | 129 | 1 (one of the 27) | 22 (21 up, 1 down) | 1 (up) | 95 |
| GenBank FASTA, `mitoleaf` | 3,000 | 17 | 600 | 29 | not counted |
| phase 3 HSD on `rcrs`, `rsrs` and `rcrs17`, each scorer | 2,534 | 0 | 0 | 0 | 0: TSV and JSON the same bytes |
| first run only: phase 3 FASTA and the golden set on `rcrs`, `rsrs` and `rcrs17` | 2,534, 129 | 0 | 0 | 0 | 0: TSV and JSON the same bytes |

Every `mitoleaf` row differs in `expected_mutations`, which now lists the symbols on the
call's path, the top node's `16181M 16182M 16183M 16519Y` among them.

FASTA and HSD give the same call, score, quality and lists for all 2,534, before and after.
The Python scorer (`EVEHAP_SCORER=python`) gives the same bytes as the compiled one, TSV and
JSON, on the phase 3 HSD on all four trees (first run: on both phase 3 inputs on
`mitoleaf`); in the first run so did `--workers 4` and `--workers 1`.

### The 27 moved calls (`moved.tsv`)

| From | To | Calls | What the tree says |
|---|---|---|---|
| `A2` | `A2+(64)` | 12 | The branch is `64Y`; each sample has 64T |
| `M7b1a1` | `M7b1a1+(16192)` | 11 | The branch is `16192Y`; each sample has 16192T |
| `L1b1a` | `L1b1a4` | 2 | The branch is `8790A 16114R` after `16114A`; each sample has 8790A and 16114G |
| `D4j` | `D4j+(16286)` | 1 | The branch is `16286Y`; the sample has 16286T |
| `HV13` | `HV13a` | 1 | The branch is `72Y` and six firm states; the sample has 72C and three of the six |

Judged from the tree, all 27 are **better**; none is a toss-up or worse:

- 24 move from a parent to its one-symbol child on the state the symbol adds, which the
  old reading listed as private. For all 24 the `rcrs` tree, whose file writes that state
  firmly (`64T`, `16192T`, `16286T`), gives the same node, in eveHap at the base and in
  Haplogrep 3.3.2.
- The two `L1b1a4` carry every state of the branch. At `L1b1a` both states were listed as
  private. The `rcrs` tree writes L1b1a4 as `8790A` under `16114A` and does not allow
  16114G, so eveHap and Haplogrep 3 call `L1b1a` there: the symbol is what mitoLeaf adds.
- `HV13a` was already the best-scoring node and the call had backed off from it, its
  branch at three sites for and three against. With `72Y` carried it is four to three,
  which the count test for complete input accepts (TASKS.md A42). It is the narrowest of
  the 27; the `rcrs` tree gives `HV13a` too.

**21 of the 27 go from `high` to `medium`** (all but the three that were `medium`, and
`D4j+(16286)` and the two `L1b1a4`, which stay `high`): a call whose own branch is
supported only at a state the tree changes on 20 branches or more is capped at 0.899
(`docs/thresholds.md`), and 64T and 16192T are such states. The `rcrs` tree gives these
samples the same 0.899 `medium`. The call is deeper and its label says what it rests on.

### The 17 moved GenBank calls (`moved.tsv`, set `genbank.fasta`)

| From | To | Calls | What the tree says |
|---|---|---|---|
| `A2` | `A2+(64)` | 9 | The branch is `64Y`; each sample has 64T |
| `M7b1a1` | `M7b1a1+(16192)` | 5 | The branch is `16192Y`; each sample has 16192T |
| `H10` | `H10+(16093)` | 1 | The branch is `16093Y`; the sample has 16093C |
| `H24` | `H11a2` | 1 | JX171088.1: H11a2's path has `16092Y`, and the sample 16092C |
| `H2a2a` | `R` | 1 | KU686495.1: J1b1a1 writes `16222Y`, and the sample has 16222T |

All 17 are judged **better**, and for all 17 eveHap on the `rcrs` tree gives the new call
(Haplogrep 3 was not run on these records). 13 go from `high` to `medium` under the same
cap as above.

- The 15 to a one-symbol child are the same kind as the 24 of phase 3.
- **JX171088.1**, `H24` (0.835) to `H11a2` (0.845), both `medium`: H11a2 explains 195C,
  13759A, 14587G, 16092C and 16311C, which H24 left private. The sample lacks 961G and
  8448C of H11a2's path.
- **KU686495.1**, `H2a2a` (0.566) to `R` (0.570), both `low`, is the one call that is
  shallower, and it is not a defect. The record's control region is J1b1a1's (242T, 295T,
  16069T, 16126C, 16145A, 16172C, 16222T, 16261T) and its coding region reads as the
  rCRS. H2a2a explained one of its variants, 263G, and listed eleven as private. J1b1a1
  writes `16222Y`; the old reading gave 16222T no credit there. With it J1b1a1 rises from
  0.509 to 0.570 and passes H2a2a. J1b1a1's coding sites are against it (the row lists
  nine states missing at R already), so the call backs off to `R`, an ancestor of both J
  and H, as `resolved_to_ancestor` from J1b1a1. A call that says no more than the two
  halves of the record share is the better one.

### After the review: what the three added rules change

The review of the build added three rules (`docs/design/motif-ambiguity.md`, "On a
branch, in the count of differences, and at the root"). Build (`8806e9d`) against the
change as it stands, on `mitoleaf`:

| Input | Rows | Calls, scores or quality moved | Rows that differ |
|---|---|---|---|
| phase 3 FASTA | 2,534 | 0 | 45: only `path_observed`, `path_supporting` (30), `branch_observed`, `branch_supporting` (18) |
| phase 3 HSD, each scorer | 2,534 | 0 | the same 45 |
| GenBank FASTA | 3,000 | 0 | 41: the same four fields (28 and 15) |
| phase 3 HSD on `rcrs`, `rsrs`, `rcrs17`, each scorer | 2,534 | 0 | 0: the same bytes |

A state that fits both a node and its parent is no longer counted as observed on the
branch between them, which is all that differs in these sets. The calls the rules do
change were made for the review, from the tree:

- D4h1's motif with 11092G and without 13708A (D4h1b is `10398R 11092G 13708A` after
  `10398G`): base `D4h1` 0.899 medium, build `D4h1b` 0.993 high, now `D4h1` 0.899 medium.
- The bundled `RSRS.fasta`: base `mt-MRCA` 1.000 high, build 0.899 medium with
  `ROOT_PARTLY_SHOWN`, now 1.000 high.
- The root's motif with 33 transitions and 16181G (34 differences; the limit is 33) is
  refused as `ROOT_TOO_DISTANT`, as at the base; the build called it `mt-MRCA`
  (`tests/test_core/test_either_branches.py`).

The refactor commit between the two (`96959bb`, which moves code out of `core/scorer.py`
and `core/backoff.py`) against the build: 0 rows differ, the same bytes, on every input
and tree of this page (phase 3 HSD on four trees with each scorer, phase 3 FASTA and
GenBank on `mitoleaf`).

### After the review of the fixes: the rCRS's base beside the parent's state

One more line, from the review of the three rules: on a branch, the rCRS's base is not a
state that decides between a node and its parent (`docs/design/motif-ambiguity.md`; B23,
R-286). It matters only to an HSD line that writes two tokens at one of 30 positions of
the tree, and no real row here does. `c7e03d8` against that line, on a Linux machine,
2027-01-02, one process a run, each with the compiled and the Python scorer:

| Input | Trees | Rows | Rows that differ |
|---|---|---|---|
| phase 3 HSD | `rcrs`, `rsrs`, `rcrs17`, `mitoleaf` | 2,534 | 0 |
| phase 3 FASTA | the same four | 2,534 | 0 |
| golden set | the same four | 129 | 0 |
| GenBank FASTA | `rcrs`, `mitoleaf` | 3,000 | 0 |
| a VCF of the substitutions of the first 300 phase 3 rows | `rcrs`, `mitoleaf` | 300 | 0 |
| three read files of `tests/fixtures/`, with and without `--damage-filter` | `rcrs`, `mitoleaf` | 1 each | 0 |

56 pairs of outputs, TSV and JSON the same bytes in each; the two scorers give the same
TSV bytes in all 28 runs of each side. The read files are `ERR1341819.chrM.bam`,
`ERR1341839.chrM.bam` and `circularmapper/realigned.bam`. All 112 runs ended with exit
code 0.

What the line changes, on samples made from the tree (`tests/test_core/test_either_branches.py`):
L1c2a3's motif with 385G, 1048T, 7741C and `13485A 13485G` was `L1c2a3a` high and is
`L1c2a3` medium, as with 13485G alone; L0k1a1a's and L3i1a's whole branch with the rCRS's
base beside the parent's state was high and is medium, as without it.

### Rows whose call did not move

- 438 scores rise (by at most 0.087): a state the symbol adds is now found and expected
  and no longer private (473 rows list fewer `extra_mutations`). The 12 that become `high`
  are 8 `L3e2a1b1` (`499R`), 2 `M30b` (`13980R`), and `T2g` and `R6a2a`, whose scores
  cross 0.9.
- 8 scores fall (by at most 0.021; one `H1b1` goes from 0.920 `high` to 0.899 `medium`):
  each has a variant that no node expects as a firm state but some symbol contains, which
  now counts in the sample's informative weight at every node.
- One call keeps its node and changes `call_status`: HG02016, `M23'75`, was `called` and
  is now `resolved_to_ancestor` from `M23`, which carries `8188R` and so outscores it but
  has 7 of its 18 branch states.

## Time

Measured on the laptop at the build (base `3545be0`), before the review's rules. The same
interpreter and compiled module, base and change alternating, one process,
`--tree-type mitoleaf`, user CPU seconds (the laptop was shared and loaded, load average
about 40, so wall-clock time is not given):

| Input | Base | Change |
|---|---|---|
| phase 3 HSD, 4 rounds | 10.40, 10.61, 10.76, 10.49 | 11.02, 11.26, 10.82, 10.90 |
| phase 3 FASTA, 2 rounds | 27.29, 27.30 | 27.76, 27.80 |

About 0.45 s more for 2,534 samples on either input (4% of the HSD run, under 2% of the
FASTA run), 0.07 s of it at start-up: every node has one more state (`16181M`) in the
scorer's loop.

The Linux machine of the second run was shared (load average 9 to 20) and its times vary
twofold between runs of one command; none is given.

On a quiet Linux machine, in the review of the fixes (base `5118a81` against `c7e03d8`,
one process, order alternating, the median of 5 pairs): about 3% more on the phase 3 HSD
on `mitoleaf`, 0.6 to 0.7 s for 2,534 samples; on `rcrs` the pairs run from 0.4% faster
to 1.4% slower, so no cost separable from noise. This replaces the laptop's figure.

## Not run here

The truth simulation, VCF and read input, and the fast tier and whole suite: left for the
VM, as is the time on a quiet machine.
