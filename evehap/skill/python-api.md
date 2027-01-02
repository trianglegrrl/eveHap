# eveHap Python API

`import evehap` exposes the names below (`evehap.__all__`). `evehap.classify(path)` is the
entry point: the rows `evehap classify PATH -q` writes. The command line is built on the
rest: a tree (`Phylotree`), a sample's observations (`AlleleProfile`, made by an input
adapter), and a `Classifier` that turns a profile into a `HaplogroupResult`.

## Public names

| Name | What it is |
|------|------------|
| `classify` | `classify(path, *, tree_type=None, ...)`: every sample of one input file classified as `evehap classify` does; a list of `HaplogroupResult`. |
| `Phylotree` | A haplogroup tree, loaded from PhyloTree XML or mitoLeaf JSON, with its mutation weights. |
| `PhyloNode` | One haplogroup of a tree: its name, parent, children and defining mutations. |
| `Mutation` | One mutation on a tree branch, or one variant reported for a sample. |
| `AlleleProfile` | Everything observed in one sample: alleles by position, coverage, insertions. |
| `AlleleObservation` | The alleles observed at one position, with depth and quality. |
| `Classifier` | Scores a profile against a tree (Kulczynski similarity) and applies the back-off rule. |
| `HaplogroupResult` | The call for one sample: one row of `evehap classify`. |
| `__version__` | The package version, a string such as `"2.0.0rc2"`. |

## `classify`

`evehap.classify(path, *, tree_type=None, input_format="auto", tree=None, root=None,
damage_filter=False, library_type=None, method="auto", min_depth=None,
min_major_fraction=None, top_n=None, sample_id=None, include_filtered=False,
callable_bed=None, notation=None, weights=None)` returns the rows `evehap classify PATH -q`
writes for one input file,
as `HaplogroupResult`s, `tree` and `provenance` included: the command and the function
share the steps that check the options, load the tree and read the input. Each keyword is
the option of its name (`input_format` is `--format`), with its default; `tree_type=None`
is `--tree-type` not given: `rcrs`, or `mitoleaf` for a `.json` `tree`. As on the command
line, `tree_type="mitoleaf"` without `tree` reads the pinned mitoLeaf tree in the data
directory, and a `tree` that is a bare file name is looked for there. A sample or file
that cannot be read gets a row with `status` `error`. Warnings and errors go to stderr, as
under `-q`. It raises `FileNotFoundError` for no file at `path`, `PermissionError` for one
it cannot read, `ValueError` for a keyword the command line refuses (exit 2 there, as for
`min_depth=1.5` or `top_n="3"`), and `evehap.errors.ReferenceDataError`
with the command's message when the tree, its weights or the reference cannot be loaded
(exit 3 there). `top_n` is taken without an output format (`--top-n` needs JSON).
`evehap.cli.format_output(rows, "tsv")` (or `"json"`, `"text"`) gives the
text the command writes.

```python
# runs
import contextlib
import io

import evehap
from evehap.cli import format_output, main

rows = evehap.classify("ERR1341839.chrM.bam", tree_type="rsrs")
print(rows[0].haplogroup, rows[0].quality, rows[0].warnings)

# The same file through the command line: the same text
out = io.StringIO()
with contextlib.redirect_stdout(out):
    args = ["classify", "ERR1341839.chrM.bam", "--tree-type", "rsrs", "-q"]
    main(args, standalone_mode=False)
assert format_output(rows, "tsv") + "\n" == out.getvalue()
```

## The same call as the command line

`evehap.classify` does what follows. To build it yourself: `evehap classify` loads the
tree with its own weights file and passes the reference sequence to the classifier;
leaving either out gives different results. For the RSRS tree use `tree-rsrs.xml` and
`weights-rsrs-branch-counts.txt` (reads below 5x mean depth are then scored with Haplogrep's
`weights-rsrs.txt`, and their rows carry `LOW_DEPTH_WEIGHTS`).

The input adapters are in `evehap.adapters`: `BAMAdapter`, `VCFAdapter`, `FASTAAdapter`,
`HSDAdapter`, `MicroarrayAdapter`. `extract_profile(path)` returns the `AlleleProfile` of
a one-sample file. `extract_profiles(path)` yields one `SampleProfile` per sample (from
`evehap.adapters.base`): `sample_id`; `profile`, the `AlleleProfile`, or None when the
sample could not be read; `error`, why not; `notes`, warnings about the file for stderr.

Each adapter's keywords, with their defaults; those the command line does not set are
reached only from Python:

- `BAMAdapter(reference_path=None, min_base_quality=20, min_mapping_quality=20,
  min_depth=1, min_major_fraction=0.9)`.
  `reference_path` is the FASTA a CRAM is decoded with, which must hold the CRAM's contig
  by name (by default, and on the command line, the bundled rCRS under the CRAM's contig
  name). Reference bases are always the bundled rCRS's. Bases and reads below `min_base_quality` and `min_mapping_quality` are not counted
  (the command line keeps Q20). `min_depth` and `min_major_fraction` are `--min-depth` and
  `--min-major-fraction`. `--damage-filter` drops the bases damage could have changed, and a
  site's minority bases that are a damage-type change from its majority.
- `VCFAdapter(reference_path, sample_id=None, mt_contig="MT", include_filtered=False,
  callable_bed=None, callable_positions=None)`.
  `reference_path` must exist. `mt_contig` is the contig tried first; the other mtDNA
  names (`chrM`, `chrMT`, ...) follow. `sample_id` and `include_filtered` are `--sample-id`
  and `--include-filtered`. `callable_bed` is `--callable-bed`, a BED path; a bad BED raises
  `InputError` here. `callable_positions`, a frozenset of 1-based positions (as
  `evehap.adapters.vcf_coverage.read_callable_bed` returns), is used in place of the path,
  so one BED is read once for many files; giving both, an empty set, or a position that is
  not an integer or is outside 1-16569 raises `InputError`. A gVCF's reference blocks are
  read without either.
- `FASTAAdapter(reference_path, sequence_index=0, force_alignment=False, sample_id=None)`.
  `reference_path` must exist and hold the rCRS (reading raises `InputError` if it
  does not); sequences are aligned to the bundled rCRS, as every input is read against
  it. `sequence_index` is the sequence `extract_profile` reads.
  `force_alignment` aligns a 16,569-base sequence too, which is otherwise compared base by
  base when it differs from rCRS at few positions. `sample_id` is `--sample-id`: the one
  sequence `extract_profiles` reads.
- `HSDAdapter(sample_id=None, notation=None)`: an HSD line lists its differences from rCRS
  within its range, so no reference is read. `sample_id` is `--sample-id`. `notation` is
  `--notation`: `phylotree`, `empop` or None (eveHap's default reading, with a warning
  where the conventions differ); any other value raises `ValueError`.
- `MicroarrayAdapter(format_type="auto")`. `format_type` is `23andme` or `ancestry` to take
  the file as that export without detecting it, or `auto`; the layout is still read from
  each row's column count.

`--damage-filter` is the BAM adapter's `damage_filter` keyword:
`extract_profile(path, damage_filter=DamageFilter(library="single-stranded"))`, with
`DamageFilter` from `evehap.core.damage` (`library` is `double-stranded` by default). The
command line also measures which library type the damage fits and adds `LIBRARY_MISMATCH`
when it is the other one (`evehap.inputs.warn_on_library_mismatch`); `Classifier` does
not. Without `--damage-filter`, the steps below give the command line's call, as the
example checks.

```python
# runs
import contextlib
import io
import json
from pathlib import Path

import evehap
from evehap import Classifier, Phylotree
from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from evehap.core.roots import rcrs_sequence

data = Path(evehap.__file__).parent / "data"
tree_file = data / "phylotree" / "tree-rcrs.xml"
weights_file = data / "phylotree" / "weights-rcrs.txt"
reference_file = data / "reference" / "rCRS.fasta"

phylotree = Phylotree.load(str(tree_file), str(weights_file))
reference = rcrs_sequence()  # the bundled rCRS, which every input is read against

profile = BAMAdapter(reference_path=str(reference_file)).extract_profile("ERR1341839.chrM.bam")
classifier = Classifier(phylotree, reference=reference, weights_path=str(weights_file))
result = classifier.classify(profile)
print(result.haplogroup, result.quality, result.warnings)

# The same file through the command line
out = io.StringIO()
with contextlib.redirect_stdout(out):
    args = ["classify", "ERR1341839.chrM.bam", "-q", "--output-format", "json"]
    main(args, standalone_mode=False)
row = json.loads(out.getvalue())[0]
assert result.haplogroup == row["haplogroup"]
assert f"{result.confidence:.3f}" == f"{row['score']:.3f}"
assert result.warnings == row["warnings"]
```

## Classes

### `Phylotree`

Load with `Phylotree.load(tree_path, weights_path=None, root_sequence=None)`; a tree
without weights warns `UnweightedTreeWarning` (a mitoLeaf JSON tree loaded without a
weights file is scored with weights derived from its own branch counts, kept in
`derived_weights`, and does not warn; reads below 5x mean depth are scored unweighted and
their rows carry `UNWEIGHTED_LOW_DEPTH`). Attributes: `root`, `nodes` (haplogroup name to
`PhyloNode`), `mutations` (position to mutations), `polarity`,
`unresolved_back_mutations`, `derived_weights`.

- `load(tree_path, weights_path=None, root_sequence=None)`: classmethod; reads XML or
  JSON by extension.
- `load_xml(tree_path, weights_path=None, root_sequence=None)`: classmethod; a PhyloTree
  (Haplogrep 3) XML tree.
- `load_mitoleaf(tree_path)`: classmethod; a mitoLeaf JSON tree.
- `require_polys(missing)`: raise if no haplogroup defines a mutation (`missing` says what
  the file lacked).
- `get_haplogroup(name)`: the `PhyloNode` of that name, or None.
- `get_root()`: the root node, or None for an empty tree.
- `expected_mutations(node)`: the states a sample of that haplogroup carries.
- `sequence_mutations(node)`: the same, with insertions placed as a sequence spells them.
- `expected_and_sequence_mutations(node)`: both of those as a pair, from one replay of the
  node's path.
- `get_defining_positions()`: every position some haplogroup is defined at.
- `get_mutations_at(position)`: the tree's mutations at a position.
- `poly_counts()`: a `Counter` of defining mutations by kind (`Mutation.label`).
- `unscored_poly_count()`: defining mutations never scored (an insertion of unknown length,
  an ambiguity code of a PhyloTree XML tree, and the like).

### `PhyloNode`

A frozen dataclass; build a changed copy with `dataclasses.replace`. Its list fields are
still filled in place.

- `haplogroup`: its name.
- `parent`: the parent node, None at the root.
- `children`: the child nodes.
- `defining_mutations`: the `Mutation`s on its own branch.
- `get_path_from_root()`: the nodes from the root down to this one.
- `get_all_expected_mutations()`: the mutations expected for it, cumulative from the root.

### `Mutation`

A dataclass.

- `position`: rCRS position.
- `ancestral`, `derived`: the states before and after.
- `is_backmutation`: True for a back mutation (`!` in PhyloTree).
- `kind`: `substitution`, `insertion`, `deletion`, `either` (a mitoLeaf motif's ambiguity
  code, `16093Y`: a sample with either state fits it; `derived` is the code) or an unscored
  kind.
- `insertion_index`: for an insertion, which inserted base (`.1`, `.2`, ...).
- `end`: for a deletion range, its last position.
- `notation`: the mutation as the tree wrote it.
- `is_scored`: property; False for notations that state no definite change.
- `label`: property; the kind, prefixed `back_` for a back mutation.
- `state`: property; the state it writes, typed (for a back mutation, the letter written): a
  `Substitution`, `Deletion` or `Insertion` (`evehap.core.polys`), None for a notation that
  states none.
- `state_key`: property; what a sample must carry, such as `G`, `-` or `.1A`.
- `canonical`: property; one notation for output: `73G`, `8281d`, `315.1C`.
- `matches(profile)`: whether an `AlleleProfile` carries it; None if not observed.

### `AlleleObservation`

A dataclass.

- `position`: rCRS position.
- `ref_allele`: the reference base there.
- `alleles`: allele to frequency (or count).
- `depth`: read depth, None when the input has none.
- `quality`: a quality, None when the input has none.
- `source`: the format it came from.
- `read_end_distance`: distance of the base from its read's end, for damage handling.
- `other_states`: the other states an HSD line wrote at the position beside this one
  (`152C 152A`); empty for every other input.
- `major_allele`: property; the commonest allele.
- `is_variant`: property; True if the major allele is not the reference.
- `is_heteroplasmic`: property; True if several alleles are above the heteroplasmy
  threshold (10%).
- `allele_frequency(allele)`: the allele's frequency, 0.0 if absent.

### `AlleleProfile`

`AlleleProfile(sample_id, source_format, assumes_full_coverage=False)`. Adapters build
profiles; build one by hand to classify your own observations. Attributes: `sample_id`,
`source_format`, `assumes_full_coverage` (positions not listed are read as the
reference, as for a VCF), `observations` (position to `AlleleObservation`),
`covered_positions`, `unobserved_positions`, `heteroplasmic_sites`, `metadata` (a dict of
what the adapter noted). The minor-allele summary of a profile whose `source_format` is
`"VCF"` runs only when `metadata["measures_allele_shares"]` is True, as `VCFAdapter` sets it
for a sample with allele shares (`AD`, or a known caller's `AF`) on a record it reads; a
hand-built VCF profile without it has `minor_verdict` `not_measured`.

- `add_observation(obs)`: record an `AlleleObservation`.
- `mark_unobserved(position)`: the input has a site here but no usable call.
- `add_heteroplasmic_site(obs, positions)`: record a mixed site; its positions become
  unobserved.
- `add_insertion(anchor, bases)`: bases inserted after `anchor`.
- `add_unknown_insertion(anchor, bases)`: an insertion that is not all A, C, G or T.
- `inserted_bases(anchor)`: the bases inserted after `anchor`, `""` if none, None if the
  input cannot tell.
- `has_insertion(anchor, index, bases)`: whether `bases` are inserted there.
- `get_allele(position)`: the major allele, None if not covered.
- `called_allele(position, reference)`: the allele the sample is scored as.
- `get_observation(position)`: the `AlleleObservation`, or None.
- `is_derived(position, derived_allele)`: whether the position carries that allele; None
  if not observed.
- `coverage_fraction()`: share of the 16,569 positions covered.
- `covered_count()`: how many positions `coverage_fraction()` counts.
- `reported_coverage()`: `coverage_fraction()`, or None when coverage is not measured
  (a plain VCF without `callable_bed`).
- `has_data()`: whether any position is observed or assumed to be the reference.
- `mean_depth()`: mean read depth over covered positions, None without depth.
- `get_variants()`: `(position, ref, alt)` for each difference from the reference.
- `copy_with(**changes)`: a new profile with the given attributes changed.

### `Classifier`

`Classifier(phylotree, method="auto", reference=None, weights_path=None, top_n=4,
weights=None)`. `weights` is a ready table of mutation weights (a `dict`, such as
`evehap.tree_weights.checked_weights(path).weights`) used in place of any file. `method`
is `kulczynski` or `auto` (the same); `traversal` raises `ValueError`. Pass the reference
sequence (a string) and the weights path, as the command line does. `top_n` is how many
`alternative_haplogroups` a result lists (`classify --top-n`); below 1 raises `ValueError`.

- `classify(profile)`: the `HaplogroupResult` for an `AlleleProfile`.
- `read_in_tree_notation(profile)`: the profile with sequences the tree writes another way
  (indels in repeats) read in the tree's notation; `classify` does this itself.
- `read_length_variants(profile)`: a FASTA's profile with its length-variant regions (the
  C tracts, the AC repeat and eight more) spelled as the published alignment; any other
  profile as it is. `classify` does this itself, before `read_in_tree_notation`.
- `spellings()`: what the tree writes (the states of its nodes, its hotspots), made once;
  used to find an HSD line's insertion or deletion that the tree writes another way
  (`HSD_UNALIGNED_INDEL`).

### `HaplogroupResult`

A frozen dataclass; build a changed copy with `dataclasses.replace`. One row of
`evehap classify`. The fields are those of the TSV and JSON output (see [classify](commands/classify.md)), under these names:

- `sample_id`, `input`, `tree`: which sample, file and tree.
- `haplogroup`: the call, `NA` for none.
- `confidence`: the score in [0, 1] (printed as `score`); not a probability.
- `quality`: `high`, `medium` or `low`.
- `method`: `kulczynski`, or `none` for a no-call.
- `expected_mutations`, `found_mutations`, `missing_mutations`, `extra_mutations`: lists of
  `Mutation`: expected for the call, found, expected but not found, found but not
  expected (private mutations: substitutions, each deleted position, and inserted bases as
  `10000.1C`; none from microarray input or where the inserted bases are unknown).
- `alternative_haplogroups`: other candidates, as `(name, score)`.
- `coverage_fraction`: share of positions covered, None if not measured.
- `mean_depth`: mean read depth, None without depth.
- `warnings`: the warning codes.
- `damage_filtered`, `damage_masked_bases`: whether the damage filter ran and the bases it
  ignored.
- `backed_off_from`, `best_haplogroups`, `backed_off_to`: where a back-off started, the
  haplogroups tied for the best score, and the root when the back-off reached it (`NA`).
- `status`, `error`: `ok` or `error`, and why.
- `mixed_sites`, `unresolved_mixed_sites`, `low_depth_positions`: counts of mixed and
  shallow sites.
- `call_status`: `called`, `resolved_to_ancestor` or `no_call`.
- `mixed_site_list`: the mixed sites (`MixedSite`: `position`, `alleles`, `fractions`,
  `depth`, and the property `minor`), None on a failed row.
- `minor_haplogroup`, `minor_support`, `minor_conflict`, `minor_verdict`: the minor alleles
  read as one haplotype, its call, the minor alleles it carries and does not, and whether
  they form a second haplotype (`second_haplotype`, `not_shown`, `too_few_sites`,
  `not_measured`; `error` when the summary itself failed, the call standing).
- `damage_removed_mixed_sites`: with the damage filter, the sites it stopped being mixed.
- `evidence`: the `path_*` and `branch_*` counts of the call, None for a no-call.
- `tied_nodes`: how many haplogroups tied for the best score.
- `provenance`: version, file hashes and options of the run.
- `to_dict()`: the JSON object of the row.
- `to_tsv_row()`: the TSV line of the row.
- `tsv_header()`: staticmethod; the TSV header line.
- `failed(sample_id, error)`: classmethod; the row of a sample that could not be read.
- `no_call(sample_id, warning, coverage_fraction=0.0)`: classmethod; an `NA` row with one
  warning code.
