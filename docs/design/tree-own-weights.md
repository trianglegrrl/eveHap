# H12: a tree scored with its own weights

2027-01-02. The owner's ruling R-300: it stays in 2.0.0. Left open by H11: an XML `--tree` is
scored with the weights of its `--tree-type`, which were made for another tree, and a warning
says so; the `weights.txt` that Haplogrep 3 tree packages ship beside `tree.xml` is not read.

Nothing changes for a run without `--weights` on a bundled tree, a mitoLeaf tree, or a tree
file that has no manifest recording weights: the same files are read and the rows are the
same bytes.

## 1. The surface

**`evehap classify --tree TREE --weights PATH`** scores the tree with the file at `PATH`, a
weights file in Haplogrep's format. **`--weights none`** scores it with every mutation
weighing the same (a file of that name is given as `./none`). `evehap.classify(path,
tree=..., weights=...)` is the same option.

**`evehap download --url .../package.zip`** also saves the `weights.txt` that lies in the
archive beside the tree member read, as `<tree name without .xml>.weights.txt`, and the
tree's manifest records it (`weights_file`, `weights_member`, `weights_sha256`). `classify
--tree` on such a tree, by name or by path, is scored with those weights without being told.
This is the one automatic pick-up, and it is pinned: the file must have the sha256 the
manifest records, else the run exits 3 and says how to go on (`--weights PATH` to use the
file as it is, `download --force` to fetch it again). The file's name is worked out from the
tree's, never read from the manifest, so a manifest cannot point elsewhere.

A `weights.txt` that merely lies beside a `--tree PATH` is **not** picked up: nothing says it
belongs to that tree, and a command that works today would change its calls. The warning of
H11 (scored with the weights of `--tree-type`) now names that file and `--weights`.

Refused (exit 2; `ValueError` from Python):

- `--weights` without `--tree`: a bundled tree has its weights. (A bundled tree is not
  offered another file or none; `Phylotree.load(tree, weights_path)` does that from Python.)
- `--weights` with a mitoLeaf JSON tree, which is weighted by its own branch counts (A35).
- an empty `--weights`.

## 2. Precedence

1. `--weights PATH` or `--weights none`.
2. The weights the tree's manifest records.
3. As before: the weights of `--tree-type` for an XML tree (with the H11 warning unless the
   file is that type's bundled tree), derived weights for a mitoLeaf tree.

With 1 or 2, `--tree-type` still says how the tree is read and is still recorded in
`options`, but none of its weights are used and the H11 warning is not made.

## 3. The file is untrusted input

Read once and checked whole before the tree is scored (`evehap/tree_weights.py`); any
failure is exit 3 naming the file, the line and what to do. The bundled files are read as
before, by the lenient reader: this check is for a file someone gives.

**One read.** The file is opened once, and at most 16 MiB and one byte of it are read. From
those bytes come the comparison with a download's pin, the check, the row's
`weights_sha256`, and the table of weights the scorer is given (`Classifier(...,
weights=...)`): the scorer reads no file. So what was checked is what scores, and the
sha256 recorded is that of what scored. (As first built, the check and the scorer each read
the file, and differently: a file whose lines ended in a form feed or U+2028 passed the
check with all its weights and was scored with none, in silence, and a file replaced while
the run started was scored under the other file's sha256. Found by the review.)

- A regular file of at most 16 MiB (the bundled ones are 130 to 150 KB), UTF-8 text.
- Each line that is not blank and does not start with `#`: a mutation, a tab, a weight, and
  any further columns (Haplogrep's files have five weight columns; the first is used).
- The mutation is spelled as a weights file spells one: a position from 1 to 16569, then
  `.N` or `.X` for an insertion, letters, and `!` marks (`73G`, `8281d`, `573.XC`,
  `455.1T`, `152C!`, and Haplogrep's bare `523`).
- The weight is a number from 1 to 10, Haplogrep's scale: `nan`, `inf`, 0, a negative
  number and 11 are refused. A mutation without a line weighs 5.0, which means something
  only on that scale.
- A mutation on two lines with two weights is refused; the same weight twice is read once.
- At least one line.

Against the tree, once it has loaded:

- If no line names a mutation of the tree, the file is for something else: exit 3.
- Mutations of the tree without a line (they weigh 5.0), and lines that name no mutation of
  the tree (they do nothing), are counted and said in one warning on stderr, under `-q` too,
  with the first five of each. A tree's own file has none of the first kind: each bundled
  tree with its own file gives 0 and 0 (rsrs: 15 lines of back mutations the tree writes
  otherwise), and with another bundled tree's file 3 to 658 and 5 to 869.

## 4. What the output records

- `weights_sha256`: the sha256 of the bytes read, the one time the file is read, which are
  the bytes that score; empty with `--weights none`.
- `options`: `weights=PATH` as given, `weights=none`, or for recorded weights the path
  read. No `weights` entry on any run that has one today, so no byte of them moves.
- `tree`, `tree_sha256`, `tree_type`: as before.
- Unless `-q`, the `Tree:` line says which weights score the tree.

## 5. Low-depth reads: no floor (owner's ruling R-325)

R-325 (2027-01-02, her words: "Score every row (Recommended)"): a weights file the user
supplies, or that a downloaded tree package brings, scores all input, low-depth reads
included; the 5x floor does not apply.

A file given with `--weights`, or recorded by a download, scores every row, reads below 5x
mean depth included. The 5x floor (`WEIGHTS_MIN_READ_DEPTH`) is a measured rule for two sets
of weights eveHap makes itself: those derived from a mitoLeaf tree (R-39, 32 wrong calls
added below 5x in 40,000) and the branch-count file for rsrs, whose stand-in is Haplogrep's file
(R-312). Haplogrep's own files for the bundled trees score reads of any depth. Nothing is
measured for a file eveHap has never seen, and Mitotree cannot be measured before its authors
approve. So the user's file is used as given, which is also what `Phylotree.load(tree,
weights_path)` has always done, and `--weights none` gives the other behaviour for a run of
low-depth reads.

The other reading of R-39 ("ship weights only for complete, high-coverage input") would put
any weights that are not a bundled tree's under the floor: such reads scored unweighted, with
`UNWEIGHTED_LOW_DEPTH` and an empty `weights_sha256`. R-325 rules it out. A follow-up that
needs no Mitotree file, from the review: rcrs17 with its own weights against none on the
low-depth cells of the simulation.

## 6. The scorers, workers and the hand-over

A weights file someone gives is read once, in the parent, when the weights are chosen, and
its checked table is handed to the classifier (`weights=`), which builds the scorer's tables
from it; the Python and the compiled engine both read those (R12), and a worker is handed
the classifier with the table in it (R29), so no worker, and no later step of the parent,
opens the weights file. A scorer given a table has no weights path, so it has no low-depth
stand-in either (A44). Proved by the
same rows from both engines and the same bytes from 1 and 4 workers.

## 7. Python

`evehap.classify(path, tree=..., weights=...)`. `Phylotree.load(tree, weights_path)` and
`Classifier(..., weights_path=...)` are unchanged and do not check the file: they read it
leniently, as they read the bundled ones. `evehap.tree_weights.checked_weights(path)` is the
check, for a caller who wants it, and `Classifier(phylotree, weights=checked.weights)` and
`KulczynskiScorer(phylotree, weights=...)` score with its table without reading a file.

## 8. Not done

- `rules.csv` (Haplogrep's rules for reading a sample's variants) is not read: eveHap's own
  reading of indels and heteroplasmy stands. A separate task if it is ever wanted.
- The hotspot list of a tree's yaml is not read: every XML tree leaves out Haplogrep's list
  for PhyloTree 17 (`core/hotspots.py`, A20). Hotspots for a custom tree are a separate task;
  for Mitotree the list in its yaml should be compared with that one first.
- `--weights NAME` looked up in the data directory: a downloaded tree finds its own weights.
- The Nextflow and Snakemake pipelines take no weights parameter.
- No Mitotree file was downloaded, and nothing made from one is committed, bundled or in a
  test (GOAL.md decision 3). The tests use a tree and weights written by hand, and the
  bundled Build 17 rCRS tree and weights, which are Haplogrep 3's `phylotree-rcrs` package
  files byte for byte (MIT, `evehap/data/NOTICE`), copied out as `tree.xml` and `weights.txt`.
- Whether Mitotree's `weights.txt` passes the check of section 3 (its range, its spellings)
  is not known.
