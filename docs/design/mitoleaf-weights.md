# A35, A37: weights derived from the mitoLeaf tree

2026-12-29. The owner (coord ruling R-26): "yes, build the mitoLeaf weights rule": score a
mitoLeaf tree with weights derived from the tree itself, list every call that moves, and leave
the score formula and the bundled trees as they are.

## The fault

A mitoLeaf JSON tree has no weights file, so every mutation weighed 5. The Kulczynski score is
the mean of two shares: the node's expected weight that the sample shows, and the sample's
weight that the node expects. With equal weights, and a sample that carries a private mutation
or two, a node that explains one mutation fewer and misses none scores above the node that
explains one more and misses one. The day's diagnosis found eight public GenBank records
called with high quality at a node other than mitoLeaf's own placement, the two scores 0.0004
to 0.010 apart (TASKS.md A35, A37). In five the node chosen reverses a control-region mutation
the record lacks (`A2+(64)+@16111`, `L3b1a+@16124`) or is a sister whose path the record
partly lacks (W4a), and the coding mutation that places the record (6308T, 9300A, 14097T) was
left in `extra_mutations`.

The bundled PhyloTree trees do not have the fault. Haplogrep's weights files give a mutation
found on many branches a low weight, so missing 16111T costs little and finding 6308T counts
for much.

## The rule

When a mitoLeaf tree is loaded without a weights file, each poly gets the weight

    w = 10 - 9 ln(n) / ln(n_max)

where `n` is the number of times the poly is written in the tree and `n_max` the count of the
most repeated one, rounded half up to hundredths and then to tenths. A poly written once
weighs 10; the most repeated one weighs 1. A tree that repeats no poly weighs each 10.

What is counted is the poly as written:

- A mutation and its reversal are two polys, each with its own count: `152C` and mitoLeaf's
  `T152` (PhyloTree's `152C!`). Only the forward one is ever looked up: a reversal leaves the
  reference base, which is not a state a node expects.
- A deletion, an insertion slot and a substitution are counted alike. mitoLeaf writes a
  deletion one position at a time (`8281-` to `8289-`); a JSON tree in PhyloTree notation may
  write a range (`522-523d`), which is counted for each position, because the scorer keeps a
  state for each. The positions of one event share one event's weight afterwards (A34).
- A poly that is never scored (`16519Y`, `315.1c`) is counted too, so it can be the most
  repeated. Haplogrep's files do the same (`573.XC` has a line). In the pinned tree the most
  repeated is `152C`, 273 times.
- Nothing is treated apart for being a hotspot: hotspots are left out of the sample before
  scoring, as before.

The table is keyed as a weights file is (`73G`, `8281d`, `573.1C`), which is how the scorer
looks a state's weight up.

## Is this Haplogrep's rule?

Haplogrep's weights files do not state how they were made, and nothing in this repository
does. The rule was checked against the three bundled files instead, counting the `<poly>`
elements of each bundled tree by their text (`tests/test_core/test_derived_weights.py` pins
these counts):

| File | Lines | Given exactly | One rounding only | Not given |
|---|---|---|---|---|
| `weights-rcrs.txt` (tree-rcrs.xml, `n_max` 275) | 5,270 | 5,269 (99.98%) | 5,262 | 1 |
| `weights-rcrs17.txt` (tree-rcrs17.xml, `n_max` 197) | 4,560 | 4,560 (100%) | 4,462 | 0 |
| `weights-rsrs.txt` (tree-rsrs.xml, `n_max` 196) | 4,588 | 4,555 (99.28%) | 4,554 | 33 |

- The rcrs and rcrs17 files carry the count in a column of their own. It equals the number of
  polys of that text in the tree on every line but one: `2232.2A`, which the rcrs tree writes
  once and the file counts twice (weight 8.9, the rule's value for two).
- Counting a mutation and its reversal together fits far worse: 3,920 of 5,270 on rcrs.
- Rounding once to tenths misses the lines whose value ends in 45 to 49 hundredths (a count of
  22 of 275 gives 5.0471 and the file says 5.1). Rounding to hundredths first gives every one
  of them, so that is the rounding used.
- The rsrs file's 33 other lines are the RSRS tree's renamed polys: 15 name a poly the tree
  does not write (`152C!`), and 18 carry a weight no count of theirs gives (`152T!`, written
  196 times, weighs 5.5). The file looks made from the rCRS tree's and renamed, not counted
  from the RSRS tree. eveHap scores the RSRS tree with that file as before.

So the rule is Haplogrep's as far as its files show, and a mitoLeaf tree's weights are made as
the bundled trees' were.

## Where it is done

- At load (`Phylotree.load_mitoleaf`, kept in `Phylotree.derived_weights`). No file can be
  shipped: the tree is downloaded, and it may be any version. Loading the pinned tree
  (18,114 polys) takes 0.12 s where it took 0.09 s; a one-sample run takes 1.1 to 1.3 s on
  the laptop either way (21 runs each: median 1.28 s before and after).
- Only for a JSON tree loaded without a weights file. A weights file given in Python
  (`Phylotree.load(tree, weights_path)`, `Classifier(..., weights_path=...)`) wins. The
  command line has no weights option.
- The bundled trees, and an XML `--tree` file, are scored as before: with their weights file.
  An XML tree loaded without one in Python is still unweighted and still warns.

## What the row records

`weights_sha256` was empty for a mitoLeaf tree. It is now the sha256 of the derived table as
text: a first line naming the rule (`# evehap derived weights 1: ...`), then `MUTATION<tab>WEIGHT`
with one decimal for each poly, sorted by code point, each line ended by a line feed
(`evehap.core.derived_weights.weights_text`). The same tree and rule give the same value on
any machine; a change to the rule changes the first line, so two rules never share a value.
The pinned tree's is `9a7af58cd51ef60de9b186d63ce05b7a387a2169546c71c32a627231376c2acc`.
A fixed label was the other choice; a hash was taken because the column already holds one
and it names the table, not only the rule.

The "Tree:" line on stderr says `(a mitoLeaf tree, weighted by its own branch counts; reads
below 5x mean depth are scored unweighted)`. A row scored unweighted has an empty
`weights_sha256` ([the read-depth floor](#the-read-depth-floor)).

## What moves

Only calls on a mitoLeaf tree. Measured on the pinned tree, base `f1f312c` against the change
(`validation/results/a35/README.md` lists every call):

| Set | Rows | Calls moved | Rows differing in any field |
|---|---|---|---|
| The report's 19 records and 4 no-calls | 23 | 6 | 19 |
| 3,000 GenBank records | 3,000 | 70 | 2,999 |
| Golden set, mitoLeaf tree | 129 | 3 | 129 |
| Golden set, the three bundled trees | 387 | 0 | 0 |

Of the 70, 55 moved to mitoLeaf's own placement, 7 away from it and 8 between two other
nodes; calls that are mitoLeaf's placement went from 2,768 to 2,816 of 3,000. Agreement with
mitoLeaf's placement is concordance, not accuracy. Nearly every row on a mitoLeaf tree changes
in its score and in the alternatives listed.

## What it does not fix

- MZ387642.1: K1a36 now scores best, but its branch has two sites for and one against, and a
  branch with a conflict needs three (`MIN_SUPPORT_WITH_CONFLICT`), so the call backs off to
  K1a+195, quality medium. That gate is unchanged.
- MZ920407.1 stays X2m'n (mitoLeaf: X2c2).
- JQ044839.1 stays `L2a1+143+@16309`: its uninterrupted C-tract is spelled `16189d`, so
  `16189C` reads as not carried (TASKS.md A38). Weights do not bear on it.
- The FASTA aligner's `309.1CT` beside `310C` (TASKS.md A39) is unchanged.
- One scored state of the pinned tree's 5,105 has no derived weight and weighs 5:
  `15946.1C`, which the tree writes `15944.1C` and eveHap keys at its 3' placement. The
  bundled rcrs tree has the same state and its weights file the same gap.
- A poly counted in a small tree, or a tree fragment, gets a weight from that tree's counts:
  the weights of the 56-node test fragment are not those of the whole tree.
- A record whose call rested on a reversal alone can still do so: the rule changes what a
  missed or found mutation weighs, not which nodes exist.
- It has a cost. A mutation written once weighs 10 when it is missed, too: JX171088.1 has
  five mutations of the H11a2 path and lacks two written once, and is now called H24 by one
  control-region site. One more thing counts against H11a2 there: its own `16092Y` is an
  ambiguity code, which eveHap does not score (TASKS.md A9), so the record's 16092C adds
  nothing. Haplogrep 3's adaptation of the tree writes it `16092C` and keeps H11a2. And
  weights of one decimal can tie two nodes exactly (PV621636.1: 5.2 + 1.0 against 6.2), which
  reports their common ancestor. Seven of 3,000 calls left mitoLeaf's placement, four of them
  for an ancestor of it.
- High-quality calls on another branch from mitoLeaf's placement (neither its ancestor nor
  its descendant) rose from 2 to 12 of the 3,000, while those at the placement rose from
  2,087 to 2,219 and those at an ancestor fell from 37 to 28. Six of the new ones are J1c3
  records that also carry J1c2's 188G: J1c at medium before, J1c2 at high now, 0.0015 above
  J1c3, and probably wrong (`validation/results/a35/README.md`). The bundled trees call the
  same records the same way at high, so the weighted score does this on every tree. Whether
  a call should keep the label high when a node on another branch scores almost the same is
  a separate question; it was measured on the 80,000-sample simulation and a cap was
  rejected ([the read-depth floor](#the-read-depth-floor)).
- A small tree of the user's own gets the weights its own counts give. With no poly
  repeated (`n_max` of 1) every mutation weighs 10. With few polys repeated, a mutation
  written twice can be the most repeated and weigh 1, a tenth of one written once.

## The read-depth floor

Added the same day, after the truth simulation was run on the pinned mitoLeaf tree (40,000
samples, each scored with the derived weights and with every mutation weighing the same; VM,
harness of branch `sim-margin` on `9cee2b4`). The owner (coord ruling R-39): "ship weights
only for complete, high-coverage input and keep unweighted scoring for low-coverage reads."

What the simulation showed:

| Scoring | Exact | Ancestor | NA | Wrong | Wrong and high |
|---|---|---|---|---|---|
| Every mutation weighing the same | 27,969 | 10,678 | 1,310 | 43 | 1 |
| Derived weights | 27,999 | 10,624 | 1,304 | 73 | 4 |
| Derived weights but for reads of nominal depth below 5x | 27,992 | 10,657 | 1,310 | 41 | 1 |

Derived minus unweighted, by the cell's nominal depth:

| Input | Samples | Exact | Wrong | Wrong and high |
|---|---|---|---|---|
| Reads, 0.1x | 5,600 | +1 | +13 | 0 |
| Reads, 0.5x | 5,600 | 0 | +11 | 0 |
| Reads, 1x | 5,600 | +3 | +5 | +2 |
| Reads, 2x | 5,600 | +3 | +3 | +1 |
| Reads, 5x | 5,600 | +1 | 0 | 0 |
| Reads, 10x, 20x and 30x | 5,600 | 0 | 0 | 0 |
| Not reads (FASTA, HSD, VCF, array) | 6,400 | +22 | -2 | 0 |

The weights help where the sample is whole and hurt where one wrong base in a shallow read
is a mutation "found": a rare mutation weighs up to 10, so a sequencing error or a damaged
base at a rare site outweighs the sample's real, common mutations.

The rule: on a tree whose weights are derived from it, a sample read from BAM or CRAM reads
whose mean depth is below 5 (`WEIGHTS_MIN_READ_DEPTH`, `evehap/core/classifier.py`) is scored
with every mutation weighing the same, as before the derived weights. Everything else is
scored with them.

- The depth is the row's `depth` (`AlleleProfile.mean_depth`): the mean, over the positions
  observed, of the reads at each, taken from the profile as it is scored. No new figure. It
  is a mean over the positions seen, not over the genome, so a sample at a nominal 0.1x has
  a depth a little above 1 and one at a nominal 5x a depth a little above 5. The outputs
  print it rounded down, so a printed depth below 5.00 is a row scored unweighted. It is the
  mean over the positions that pass `--min-depth`, so `--min-depth 5` or higher makes every
  read sample weighted; measured on 1,500 simulated samples at a true depth of 2 to 4 read
  with `--min-depth 5`, 0 calls differ between the two scorings.
- Exactly 5 is scored with the weights: the floor is "below 5".
- Only reads. Input with no depth (FASTA, HSD, array, a VCF without DP) is scored with the
  weights, and so is a VCF that states a low DP, in a single-sample or a multi-sample file:
  the simulation has no low-depth VCF, so nothing measured says a VCF's DP should switch
  the weights off, and the ruling names reads.
- No gate on the share of the genome covered. The simulation's partial inputs that are not
  reads (HSD ranges of 2% to 50% of positions, HVS-I, HVS-I+II, the coding region, an
  array's sites: 2,800 samples) have the same outcome counts scored either way.
- A weights file given in Python is used at any depth, and the bundled trees and XML trees
  are untouched: they have no derived weights and no second scorer.
- One choice for a sample: the minor haplotype is scored by the scorer its sample's call
  used, whatever its own depth, and a `--damage-filter` run is classified once, from the
  filtered reads, at their depth.
- The classifier holds two scorers of one tree. The unweighted one is a copy that shares the
  weighted one's replayed states and keeps its own weighted tables, so neither reads the
  other's. Pickled for `--workers`, the classifier of the pinned tree is 1,796,391 bytes
  with both and 1,796,273 with one.
- The row says which it was: an unweighted row carries `UNWEIGHTED_LOW_DEPTH` and an empty
  `weights_sha256`; any other row of the run carries the derived table's sha256. The "Tree:"
  line says `weighted by its own branch counts; reads below 5x mean depth are scored
  unweighted`.

What the floor does not address:

- The J1c3 records with 188G called J1c2 at high are finished sequences (FASTA), scored with
  the weights as before.
- A cap on "high" for a call nearly tied with a node on another branch was measured and
  rejected. On the 80,000 samples of the bundled trees a cap at a margin of 0.005 caught 0
  of the 11 wrong calls labelled high and demoted 11 correct ones; at 0.02 it caught 4 and
  demoted 3,516.
- Reads at 5x and above are scored with the weights whatever their damage or error rate.
  The simulation's deepest damaged cells (10x and 20x) show no difference.

## Supporting evidence from the review

Measured on 2026-12-29 by the reviewer of this change and its challenger, not by the author:

- Rounding: with the weights left unrounded, 1 of the 3,000 calls changes (PV621636.1).
  Records with two or more nodes tied for the best score fell from 102 with every mutation
  weighing the same to 35 with the derived weights.
- Haplogrep 3's adaptation of the mitoLeaf tree publishes weights of its own. With the
  tree's ambiguity codes rewritten as the adaptation writes them, the derived weights equal
  the published ones for 5,117 of 5,134 shared mutations; as the tree stands, for 4,879 of
  5,124.
