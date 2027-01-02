# Python API

The agent skill's [python-api.md](../evehap/skill/python-api.md) is the short form of this page.

`evehap.classify` classifies every sample of one input file and returns the rows
`evehap classify FILE -q` writes, as `HaplogroupResult`s: the same calls, scores, warnings,
`tree` and `provenance`. The command and the function share the steps that check the
options, load the tree and read the input, so their rows cannot differ. This code
classifies one BAM file with the bundled rCRS tree:

```python
import evehap

for result in evehap.classify("sample.bam"):
    print(f"Haplogroup: {result.haplogroup}")
    print(f"Score: {result.confidence:.3f}")  # not a probability
    print(f"Quality: {result.quality}")
```

## `evehap.classify`

```
evehap.classify(path, *, tree_type=None, input_format="auto", tree=None, root=None,
                damage_filter=False, library_type=None, method="auto", min_depth=None,
                min_major_fraction=None, top_n=None, sample_id=None,
                include_filtered=False, callable_bed=None,
                notation=None, weights=None) -> list[HaplogroupResult]
```

Each keyword is the `evehap classify` option of its name (`input_format` is `--format`),
with the same default; [cli.md](cli.md) says what each does. `tree_type=None` is
`--tree-type` not given: `rcrs`, or `mitoleaf` for a `.json` `tree`. As on the command line,
`tree_type="mitoleaf"` without `tree` reads the pinned mitoLeaf tree in the data directory, and a
`tree` that is a bare file name, not an existing path, is looked for there. For example,
`evehap.classify("ancient.bam", tree_type="rsrs", damage_filter=True)` is
`evehap classify ancient.bam --tree-type rsrs --damage-filter -q`.

- One row per sample, in file order. A sample or file that cannot be read gets a row with
  `status` `error` and the reason in `error`, as on the command line.
- Warnings and errors are printed on stderr, as under `-q`; there are no progress lines.
- It raises `FileNotFoundError` when there is no file at `path` and `PermissionError` when
  it cannot be read, as the command refuses them; `ValueError` for a keyword the command
  line refuses (it exits 2 there), such as `sample_id` with a BAM file, `min_depth=1.5` or
  `top_n="3"`; and
  `evehap.errors.ReferenceDataError`, with the command's message, when the tree, its
  weights or the reference cannot be loaded (it exits 3 there).
- `top_n` needs no output format, unlike `--top-n`, which needs JSON: the rows keep the
  alternatives it asks for.
- The output options have no keyword: the rows are
  returned, and `evehap.cli.format_output(rows, "tsv")` or `"json"` gives the text the
  command writes.

## Below `evehap.classify`

The command line loads the tree, its weights and the reference, then reads each input with
an adapter (`evehap.adapters`) into an `AlleleProfile` and classifies it with a
`Classifier`. Build these yourself to classify your own profiles; the skill's
[python-api.md](../evehap/skill/python-api.md) lists every class and keyword.

Weights:

- A bundled tree loaded without a weights file gets its own. The `rsrs` tree's is
  `weights-rsrs-branch-counts.txt`, but for BAM or CRAM reads below 5x mean depth, which are
  scored with Haplogrep's `weights-rsrs.txt` (`LOW_DEPTH_WEIGHTS`,
  [method.md](method.md#scoring-and-back-off)). Pass `weights-rsrs.txt` yourself to score
  every sample with Haplogrep's file.
- Any other XML tree is unweighted unless you pass its weights file, and says so with an
  `UnweightedTreeWarning`. `evehap classify --tree` uses the weights of the `--tree-type`
  unless the tree has its own: `evehap.classify(path, tree=..., weights=...)` is
  `--weights`, a weights file's path or `"none"` ([cli.md](cli.md)), and checks the file as
  the command does. `Phylotree.load(tree, weights_path)` and `Classifier(...,
  weights_path=...)` do not check a file: they read it as they read the bundled ones,
  skipping a line they cannot read. `evehap.tree_weights.checked_weights(path)` is the
  check, and raises `WeightsRefused` (a `ValueError`) naming the line; its `.weights` is
  the table, and `Classifier(phylotree, reference=..., weights=table)` scores with it
  without reading a file, which is what the command does. Weights given so, or as a file,
  score reads of any depth: the 5x floor is for the weights eveHap derives.
- A mitoLeaf JSON tree has no weights file: loaded without one, it is scored with weights
  derived from its own branch counts (`Phylotree.derived_weights`,
  [method.md](method.md#scoring-and-back-off)), but for BAM or CRAM reads below 5x mean
  depth, which are scored unweighted (`UNWEIGHTED_LOW_DEPTH`). A weights file you pass is
  used instead, at any depth.

Scoring with another tree's weights file, or with a classifier that has no `reference`, gives
results that differ from `evehap classify`. `evehap.classify` takes care of both.

A profile built by hand (`AlleleProfile`) with `source_format` `"VCF"` gets the minor-allele
summary only when `profile.metadata["measures_allele_shares"]` is True. `VCFAdapter` sets it
for a sample with allele shares (`AD`, or a known caller's `AF`) on a record it reads; without
it, `minor_verdict` is `not_measured`, as for FASTA and HSD.
