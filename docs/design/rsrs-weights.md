# A44: two weights files for the `rsrs` tree

2027-01-01. The owner (coord ruling R-312): "In, complete input only": the narrow `rsrs`
weights go into 2.0.0 for VCF, FASTA, HSD and full-depth reads; low-coverage reads keep
today's weights, as ruled for the mitoLeaf weights (R-39: "ship weights only for complete,
high-coverage input and keep unweighted scoring for low-coverage reads").

## The fault

Haplogrep's `weights-rsrs.txt` weighs a poly by how often the tree writes it. The `rsrs` tree
reaches some states mostly through back mutations written another way: `16311C` is written
twice and reached on 138 branches (136 of them written `16311T!`), and weighs 8.8, a rare
change's weight. eveHap reads a sample against the rCRS, so `16311C` is a site of the sample
(deviation D6) and a common state counts as a rare one (TASKS.md A44).

## The weights

`weights-rsrs-branch-counts.txt` is `weights-rsrs.txt` with 8 lines replaced. A state that
has a plain line of its own in the file, and that the tree reaches on more branches than it
writes that poly, gets the weight of its branch count on the file's own scale:
`10 - 9 ln(n) / ln(196)`, half up to hundredths and then to tenths
(`evehap.core.derived_weights.weight_of`). The count is `branch_recurrence`
(`evehap/core/branch_evidence.py`), the one the depth rule uses: the nodes whose replayed
sequence has the state while their parent's has not, the root counting once for each state
in which the RSRS differs from the rCRS.

| State | Branches reaching it | Polys written | Haplogrep's file | New |
|---|---|---|---|---|
| 16311C | 138 | 2 | 8.8 | 1.6 |
| 195C | 113 | 2 | 8.8 | 1.9 |
| 16189C | 110 | 2 | 8.8 | 2.0 |
| 16278T | 49 | 3 | 8.1 | 3.4 |
| 10398G | 20 | 1 | 10.0 | 4.9 |
| 182T | 10 | 1 | 10.0 | 6.1 |
| 13650T | 4 | 1 | 10.0 | 7.6 |
| 103A | 4 | 3 | 8.1 | 7.6 |

Nothing else changes: not the states with only a `!` line or no line (the RSRS root's own
states, 40 more), which the wider candidates re-weighed and which raised nearly every score
(`validation/results/a44/README.md`).

The file is made by `scripts/make_rsrs_weights.py` from two bundled files, and a test makes
it again and compares the bytes:

| Input | sha256 |
|---|---|
| `evehap/data/phylotree/tree-rsrs.xml` | `6f517e79d3148abee3cb670017caa919f507d531d0493b6bd7f3f83140294de8` |
| `evehap/data/phylotree/weights-rsrs.txt` | `c58538f6cb76cf5359833336c46f7a973cb8600ee5eaf185fe016bf742686164` |
| Output, `weights-rsrs-branch-counts.txt` | `4bfe3fc781679b566aebfd69bec7c8f3627ed51f715b8709dd1c7620092af0ce` |

`weights-rsrs.txt` stays byte-identical to Haplogrep's, as `evehap/data/NOTICE` says of it.

## Which sample gets which file

The mechanism and the depth line are those of the mitoLeaf weights
(`docs/design/mitoleaf-weights.md`, "The read-depth floor"), not a second definition:

- A sample read from BAM or CRAM reads whose mean depth (the row's `depth`) is below 5
  (`WEIGHTS_MIN_READ_DEPTH`) is scored with `weights-rsrs.txt`, as before this change. Its
  row carries the warning `LOW_DEPTH_WEIGHTS` and that file's `weights_sha256`.
- Everything else (FASTA, HSD, VCF whatever DP it states
  ([a known limit](#known-limit-a-sparse-low-depth-vcf)), an array, reads at 5x and above)
  is scored with `weights-rsrs-branch-counts.txt`, and its row carries that file's
  `weights_sha256`, which is the run's.
- A row no score decided (`TOO_FEW_SITES`, `NO_MATCH`, no data) carries no such warning and
  the run's `weights_sha256`, as on a mitoLeaf tree.

The depth rule's "complete input" (`profile_is_complete`: 99% of positions and, for reads,
15x) is another test for another question, which branch evidence a call needs, and is not
used here: the ruling names the mitoLeaf weights' rule.

## What is new

The classifier already held two scorers of one tree and chose by read depth; the second was
always "every mutation weighing the same". Three things are new:

1. A second bundled weights file, and in `evehap/resources.py` the file that stands in for
   a bundled one below the floor (`LOW_DEPTH_WEIGHTS`). `TREE_TYPES["rsrs"]["weights"]`
   and `BUNDLED_TREE_WEIGHTS` name the new file, so `Phylotree.load` of the bundled tree,
   the command line and `validation/run_validation.py` all score with it.
2. `KulczynskiScorer.low_depth()`: the scorer of reads below the floor, or None. For
   derived weights it is the unweighted twin, as before; for a bundled weights file with a
   stand-in it is a twin that read the stand-in. The choice is by the weights file's path,
   so a custom XML `--tree` scored with `--tree-type rsrs` is treated as the bundled tree
   is, and a weights file given in Python is used at any depth, as before. Passing
   `weights-rsrs.txt` in Python scores everything with Haplogrep's file.
3. The warning `LOW_DEPTH_WEIGHTS`, by which `PreparedRun.named` gives the row the
   stand-in's sha256, as `UNWEIGHTED_LOW_DEPTH` empties it on a mitoLeaf tree.

## Alternatives not taken

- No warning, the row's `weights_sha256` alone saying which file scored it. A low-depth row
  would then be byte-identical to today's. It needs a channel from the classifier to the
  row that is not a warning, which does not exist; and on a mitoLeaf tree the row says it.
- Replacing `weights-rsrs.txt` in place and shipping Haplogrep's under a new name. The
  NOTICE, the review documents and the stored validation results all name
  `weights-rsrs.txt` as Haplogrep's file with its sha256.
- Editing the weights in the loader. A file can be hashed, read and handed to Haplogrep 3.

## What moves

With the floor in place, base `3545be0` against `940b52f` on the VM (2027-01-02,
`validation/results/a44/README.md`): 20 of 2,534 phase 3 calls from FASTA, HSD and VCF
alike, 2 of 828 HGDP and 3 of 500 NYGC read sets, 0 of 100 AADR (27 of them below 5x); on
the 40,000-sample `rsrs` simulation 12 VCF calls, all to the exact node (10 from wrong, 2
from an ancestor), and no read, HSD or FASTA call. Wrong calls 84 to 74, exact 27,243 to
27,255.

What the floor keeps as it was, from the measurement before the build with the new file
scoring every input: 17 read calls of the simulation, all in cells of nominal depth 0.1x
to 2x, where wrong calls went from 73 to 75, and 1 AADR call (I1723, mean depth 2.7).

`rcrs`, `rcrs17` and a mitoLeaf tree are untouched: none has a stand-in.

## Known limit: a sparse, low-depth VCF

As built, a VCF is scored with the new file whatever depth it states; only reads are asked
their depth, as for the mitoLeaf weights. The measurement does not cover a sparse VCF: every
simulated VCF cell (2,800 samples) is a whole sequence with at most three changes, and the
phase 3 VCF is of complete sequences. The challenger of the review made the nearest thing
(2027-01-01, its scratch, not in the repository): the base calls of the simulation's 0.5x,
1x and 2x `rsrs` BAMs (clean, 2% error, 30% damage; 200 nodes, 18 cells) written as VCFs
with DP, substitutions only, each scored with both files.

| 3,600 made VCFs | Calls moved | Better, worse, neither | Wrong, Haplogrep's file to the new | Exact |
|---|---|---|---|---|
| Covered positions given as `--callable-bed` | 7 | 0, 6, 1 | 50 to 54 | 2,635 to 2,631 |
| No BED, so unseen positions read as rCRS | 70 | 24, 31, 15 | 597 to 607 | 1,717 to 1,716 |

Wrong calls labelled high: 1 with either file, in both rows. So on sparse, error-prone VCFs
the new weights do slightly more harm than good, the direction seen in low-depth reads, and
the effect is small: about 1 call in 500 with a BED. No clean sample moved with a BED.
Without one the missing coverage does far more harm (597 wrong against 50) than either file.
These VCFs hold calls from single reads, which a variant caller would mostly not emit, so
this is not what a real caller's VCF would do.

The owner ruled on it (2027-01-02, coord ruling R-315: "Leave as built"): every VCF on the
`rsrs` tree is scored with the new file whatever depth it states, and there is no gate for
VCFs. A DP gate would also be unreliable: many VCFs state no DP, and one that lists only
variants states it only there.
