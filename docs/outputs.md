# Output Formats

## TSV (default)

```
input	sample_id	haplogroup	score	quality	coverage	depth	method	tree	warnings	status	error	mixed_sites	unresolved_mixed_sites	low_depth_positions	damage_filtered	damage_masked_bases	call_status	path_sites	path_observed	path_supporting	path_conflicting	branch_sites	branch_observed	branch_supporting	branch_conflicting	tied_nodes	evehap_version	tree_sha256	weights_sha256	reference	reference_sequence	reference_md5	options	minor_haplogroup	minor_support	minor_conflict	minor_verdict	damage_removed_mixed_sites
ERR1341839.chrM.bam	ERR1341839	L3'4'6	0.178	low	0.07731	1.20	kulczynski	rcrs	LOW_COVERAGE;LOW_DEPTH;BACKED_OFF	ok		0	8	1281	false		resolved_to_ancestor	27	2	2	0	2	1	1	0	3	2.0.0rc2	07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be	5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23	rcrs	rCRS	c68f52674c9fb33aef52dcf399755519	format=auto;method=kulczynski;damage_filter=off;library_type=;min_depth=1;min_major_fraction=0.9;include_filtered=off				too_few_sites	
```

This row is `ERR1341839.chrM.bam` from the test fixtures, as are the JSON and text examples. The
agent skill's [classify.md](../evehap/skill/commands/classify.md) explains how to read a row in
short.

`input` is the file as given on the command line. A file that eveHap cannot read at all has one
row, with an empty `sample_id`, status `error` and the reason in `error`.

`tree` names the tree the row was classified with. That is `rcrs`, `rsrs` or `rcrs17` for a bundled
tree (`--tree-type`), or the path of a `--tree` file as given on the command line. Every row has it,
failed rows included. `method` names the scoring method, not the tree.

### Printing

Every field is one line. In TSV, and in the text format's `Input:`, `Sample:`, `Tree:` and
`Error:` lines, a tab or line break in a path, a sample id or an error becomes a space. JSON keeps
it.

eveHap writes a `'` before a TSV field that a spreadsheet would run as a formula, so that it shows
as text. That is a field that:

- starts with `=` or `@`, such as a sample id or path `=1+1`; or
- starts with `+` or `-`, is not a plain number, and holds `(`, `!`, `|`, `=` or `@`, such as
  `+cmd|'/C calc'!A0`.

`-1`, `-x` and `+ctrl` are written as they are. JSON and text output add no `'`.

Every format prints the same numbers:

- the score to three decimals;
- the coverage to five, enough to tell every number of positions apart;
- the mean depth to two, rounded down.

### Coverage

`coverage` (JSON `coverage_fraction`) is the share of the 16,569 rCRS positions for which the
input, as eveHap read it, gives a base or a deletion:

- BAM/CRAM: the positions with at least `--min-depth` reads and a called base. A mixed site left
  out is not counted.
- FASTA: the aligned bases that are not N or an ambiguity code.
- HSD: the range, plus any listed polymorphism outside it.
- Array: the probed positions with a call.

A plain VCF lists variants and never says which positions were sequenced, so its coverage is
empty (JSON `null`). eveHap still reads its unlisted positions as the reference when scoring.

`path_observed / path_sites` says how much of the call itself was seen. For a plain VCF, it counts
the positions assumed to be the reference.

Two inputs say which positions a VCF observes: a gVCF's reference blocks, and a BED given with
`--callable-bed`. With either, eveHap measures the coverage, and a position not observed is
unobserved, not the reference. See
[VCF coverage: gVCF and callable regions](inputs.md#vcf-coverage-gvcf-and-callable-regions).

### Score and quality

`score` is in [0, 1] and is **not a probability**:

- For a call at a best-scoring haplogroup, it is the weighted Kulczynski similarity between the
  sample and the haplogroup.
- For a call backed off to an ancestor, it is the share of the ancestor's own observed branch
  sites seen as expected, at most the best haplogroup's score.

Below 50% coverage, eveHap scales either score down: by 0.7 from 25%, 0.5 from 10%, and 0.3 below.
The score has not been calibrated against how often calls are right. It ranks calls, and does not
say how likely one is to be correct. JSON also gives it as `confidence`, its name before 1.0.0.

`quality` is read from the printed score: `high` at 0.9 or more, `medium` at 0.7 or more, `low`
below. eveHap caps the score at 0.899, so the quality is at most `medium`, for:

- a call backed off to an ancestor (`BACKED_OFF`);
- a root partly shown (`ROOT_PARTLY_SHOWN`);
- the reference's own haplogroup, called after the back-off placed nothing for a sample at
  most three private variants from it (`REFERENCE_HAPLOGROUP_FALLBACK`; its score is about
  0.5, so it is `low`);
- a call whose own branch is supported only at hotspot sites.

An `NA` row scores 0 and is `low`. Score and quality never disagree.

An `NA` row carries the warning that says why there is no call, and the input's own warnings,
such as `POOLED_SAMPLES` or `ARRAY_COORDINATES_SHIFTED`. It does not carry `LOW_COVERAGE` or
`LOW_DEPTH`.

### Counts and provenance

The columns after `error`, and the JSON keys of the same names, count what the row rests on and
then record what the run was made with. The counts are empty on a failed row. eveHap fills the
provenance columns on every row, so rows merged from several runs keep theirs. In JSON they are an
object under `provenance`. eveHap hashes the tree, weights and reference files once, before it
reads any input. A file that cannot be read stops the run with exit code 3.

**Columns**

Every column, in the order written. A failed row (status `error`) has only `input`,
`sample_id`, `tree`, `status`, `error` and the provenance columns filled.

| Field | Meaning |
|-------|---------|
| `input` | The input file, as given on the command line. |
| `sample_id` | The sample's id; empty on the row of a file that could not be read at all. |
| `haplogroup` | The call; `NA` when no haplogroup was called. |
| `score` | How well the sample matches the call, in [0, 1], to three decimals; not a probability (see below). JSON: `score` and `confidence`. |
| `quality` | `high`, `medium` or `low`, read from the printed score (see below). |
| `coverage` | Share of the 16,569 rCRS positions the input gives a base or deletion for, to five decimals; empty for a VCF (see below). JSON: `coverage_fraction`. |
| `depth` | Mean read depth over the observed positions, to two decimals, rounded down; empty for input without read depth. JSON: `mean_depth`. |
| `method` | The scoring method: `kulczynski`, or `none` on an `NA` row. |
| `tree` | The tree used: `rcrs`, `rsrs`, `rcrs17`, or the `--tree` path as given. A tree found by name in the data directory is its full path there. |
| `warnings` | The row's warning codes, separated by `;` (see [Warning codes](#warning-codes)). |
| `status` | `ok` when the sample was classified (an `NA` call included), `error` when it could not be. |
| `error` | Why the row failed; empty on an `ok` row. |
| `mixed_sites` | Sites behind `HETEROPLASMY` or `AMBIGUOUS_BASE`: sites left out of scoring because the input shows two alleles, and called sites, scored on their major allele, whose minor allele is listed at 10% or more. |
| `unresolved_mixed_sites` | BAM/CRAM only (0 otherwise): sites left out of scoring because the reads disagree, but too shallow or with too few minor-allele reads to call heteroplasmy. |
| `low_depth_positions` | Observed positions read by fewer than 10 reads; empty for input without read depth (FASTA, HSD, arrays, a VCF without `DP`). |
| `damage_filtered` | `true` when `--damage-filter` ran on the sample's reads, else `false`. |
| `damage_masked_bases` | Read bases `--damage-filter` ignored; empty when it did not run. The text format prints it as a `Damage filter:` line. |
| `call_status` | `called` (a best-scoring haplogroup, or the reference's own haplogroup with the warning `REFERENCE_HAPLOGROUP_FALLBACK`), `resolved_to_ancestor` (the back-off settled on an ancestor, warning `BACKED_OFF`) or `no_call` (`NA`). |
| `path_sites` | States that set the call apart from the root (mt-MRCA, or mtMRCA on the RSRS tree): where the call differs from it, net of changes reverted on the way (back mutations). For a call at the root, the root's own differences from rCRS. An insertion or deletion of several bases is one state, though the mutation lists name each base (`8281d` to `8289d`). Empty for `NA`. |
| `path_observed` | Of `path_sites`, those the input shows. `path_observed / path_sites` is the share of the call's defining sites observed. |
| `path_supporting` | Of `path_observed`, those observed as the call expects. |
| `path_conflicting` | Of `path_observed`, those observed otherwise. |
| `branch_sites`, `branch_observed`, `branch_supporting`, `branch_conflicting` | The same for the call's own branch: the states it changes from its parent. |
| `tied_nodes` | Haplogroups tied for the best score; 1 when one scored best. Empty when no haplogroup was scored, as with `NO_DATA` or `TOO_FEW_SITES`. |
| `evehap_version` | The eveHap version that wrote the row. |
| `tree_sha256` | sha256 of the tree file read (the bundled trees' are in `evehap/data/NOTICE`). The pinned mitoLeaf tree's is `bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452`; a mitoLeaf tree of another version is saved as `mitoleaf_tree.<commit>.json` and has another sha256, which its manifest (`<file>.manifest.json`) records with the commit. |
| `weights_sha256` | sha256 of the mutation weights file read (the bundled files' are in `evehap/data/NOTICE`). For a `--tree` scored with weights of its own it is that of the `--weights` file, or of the weights downloaded with the tree, and empty with `--weights none`. On the `rsrs` tree it is that of `weights-rsrs-branch-counts.txt` (`4bfe3fc7...`), and on a row of reads below 5x mean depth (`LOW_DEPTH_WEIGHTS`) that of Haplogrep's `weights-rsrs.txt` (`c58538f6...`), which scored it. A mitoLeaf tree has no weights file: there it is empty on a row scored without weights (reads below 5x mean depth, `UNWEIGHTED_LOW_DEPTH`) and on every other row, one that was not scored among them (`TOO_FEW_SITES`, `NO_DATA`), the sha256 of the weights eveHap derived from the tree ([method.md](method.md#scoring-and-back-off)), written as text: a first line naming the rule, then a line of mutation, tab and weight with one decimal for each mutation, sorted by code point, each line ended by a line feed. `evehap.core.derived_weights.weights_text(Phylotree.load(tree).derived_weights)` gives that text. The same tree file and rule give the same value; the pinned mitoLeaf tree's is `9a7af58cd51ef60de9b186d63ce05b7a387a2169546c71c32a627231376c2acc`. |
| `reference` | `rcrs`, the bundled rCRS. Before 2.0 a `--reference` path could stand here. |
| `reference_sequence` | The name of the rCRS sequence in the bundled reference FASTA, `rCRS`. |
| `reference_md5` | md5 of the rCRS every input was read against, upper case as a SAM `@SQ M5`: always the bundled rCRS's, `c68f52674c9fb33aef52dcf399755519`. |
| `options` | The options that can change a call, with the values used, as `name=value` pairs separated by `;`. `weights=` is there only for a `--tree` scored with weights of its own: the path of the file read (given with `--weights`, or saved with the tree by `evehap download`), or `none`. |
| `minor_haplogroup` | The call of the mixed sites' minor alleles read as one haplotype (see [Mixed sites and a second haplotype](method.md#mixed-sites-and-a-second-haplotype)); empty when it was not classified. |
| `minor_support` | Of the minor alleles, those `minor_haplogroup` carries; empty when not classified. |
| `minor_conflict` | Of the minor alleles, those it does not carry; empty when not classified. |
| `minor_verdict` | `second_haplotype`, `not_shown`, `too_few_sites` or `not_measured` (see [method.md](method.md#mixed-sites-and-a-second-haplotype)), or `error` when the summary itself failed (a bug; stderr says so, and the call and every other field stand); empty on a failed row. |
| `damage_removed_mixed_sites` | With `--damage-filter`: sites that would have been mixed sites but for the damage-type minority bases the filter left out (see [method.md, Minority bases](method.md#minority-bases)); empty without the filter. |

Details:

- `mixed_sites`: for reads, a site counts only when it is at least 10 reads deep and at least 3
  reads show the minor allele. Any VCF genotype with two alleles, array call with two bases or
  ambiguity code counts.
- `path_observed`: a damage-like base on few reads against a state counts as not shown, as the
  back-off counts it.
- `options`: the defaults are filled in. The pairs are `format`, `method`, `damage_filter`,
  `library_type`, `min_depth`, `min_major_fraction` and `include_filtered`. `tree_type`, the
  type a `--tree` file was read as and whose weights scored it (`mitoleaf`: weights derived from
  the tree), follows when `--tree` is given;
  `root` and `callable_bed`, with the paths as given, follow when `--root` or `--callable-bed` is
  given; `notation` follows when `--notation` is given.

## JSON

A list with one object per row. This row is `ERR1341839.chrM.bam` from the test fixtures, with
its mutation lists cut to three entries and its alternatives to two:

```json
[
  {
    "input": "ERR1341839.chrM.bam",
    "sample_id": "ERR1341839",
    "haplogroup": "L3'4'6",
    "score": 0.178,
    "confidence": 0.178,
    "quality": "low",
    "method": "kulczynski",
    "tree": "rcrs",
    "coverage_fraction": 0.07731,
    "mean_depth": 1.2,
    "expected_mutations": ["73G", "182T", "263G"],
    "found_mutations": [],
    "missing_mutations": [],
    "extra_mutations": ["664A", "3171T", "3310T"],
    "alternative_haplogroups": [
      [
        "H5a2a",
        0.5925925925925926
      ],
      [
        "L4b1",
        0.5925925925925926
      ]
    ],
    "warnings": ["LOW_COVERAGE", "LOW_DEPTH", "BACKED_OFF"],
    "backed_off_from": "L3'4",
    "best_haplogroups": ["H5a2a", "L4b1", "K1a1b1*2"],
    "backed_off_to": null,
    "damage_filtered": false,
    "damage_masked_bases": null,
    "status": "ok",
    "error": null,
    "mixed_sites": 0,
    "unresolved_mixed_sites": 8,
    "low_depth_positions": 1281,
    "call_status": "resolved_to_ancestor",
    "path_sites": 27,
    "path_observed": 2,
    "path_supporting": 2,
    "path_conflicting": 0,
    "branch_sites": 2,
    "branch_observed": 1,
    "branch_supporting": 1,
    "branch_conflicting": 0,
    "tied_nodes": 3,
    "mixed_site_list": [],
    "minor_haplogroup": null,
    "minor_support": null,
    "minor_conflict": null,
    "minor_verdict": "too_few_sites",
    "damage_removed_mixed_sites": null,
    "provenance": {
      "evehap_version": "2.0.0rc2",
      "tree_sha256": "07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be",
      "weights_sha256": "5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23",
      "reference": "rcrs",
      "reference_sequence": "rCRS",
      "reference_md5": "c68f52674c9fb33aef52dcf399755519",
      "options": "format=auto;method=kulczynski;damage_filter=off;library_type=;min_depth=1;min_major_fraction=0.9;include_filtered=off"
    }
  }
]
```

JSON has every TSV column under the same name, except three:

- `coverage` is `coverage_fraction`;
- `depth` is `mean_depth`;
- the provenance columns are keys of `provenance`.

A count that is empty in TSV is `null`. On a failed row, every field is `null` except `input`,
`sample_id`, `tree`, `status`, `error` and `provenance`, and `warnings` is an empty list.
`sample_id` is `null` too when the whole file failed. The columns' numbers carry the same
decimals as in TSV.

**Keys that are not TSV columns**

| Key | Meaning |
|-----|---------|
| `confidence` | The same number as `score`, under its name before 1.0.0. |
| `expected_mutations` | The states the tree gives the called haplogroup, as changes from rCRS, by position. On a mitoLeaf tree a state can be an ambiguity code as the tree writes it (`16093Y`, `965c`): either of the states it contains. |
| `found_mutations` | Of `expected_mutations`, those the sample shows. An ambiguity code is found when the sample shows a state of it that is not rCRS's (`16093Y` with 16093C), and that variant is then not in `extra_mutations`; with rCRS's base it is neither found nor missing. |
| `missing_mutations` | Of `expected_mutations`, those the sample shows otherwise. Neither found nor missing: not observed. One base of an insertion or deletion of several bases can be listed here while the event counts for the call (`docs/thresholds.md`). |
| `extra_mutations` | The sample's differences from rCRS that the call does not expect (private variants): substitutions, deleted positions (one entry for each position: `8281d`, `8282d`) and inserted bases, written as an expected insertion is, at their 3'-most anchor (`10000.1C`, `10000.1CA`). Of an insertion longer than the one expected, the bases past it (`2156.2A` beside a found `2156.1A`). No insertion is listed from microarray input, where the inserted bases are unknown (an `N` or ambiguity code, an anchor too few reads span), or for a hotspot (`315.1C`; `HOTSPOT_VARIANT`). |
| `alternative_haplogroups` | The best-scoring haplogroups other than the call, best first: 4, or `--top-n`; fewer when fewer nodes score above 0. Each is `[name, score]`. |
| `backed_off_from` | When the call backed off (`BACKED_OFF`), or an `NA` row stopped at the root: where the back-off started. Else `null`. |
| `best_haplogroups` | When the call is not itself a best-scoring haplogroup (`BACKED_OFF`, `REFERENCE_HAPLOGROUP_FALLBACK`, or an `NA` row stopped at the root): every haplogroup tied for the best score. Else empty. |
| `backed_off_to` | When the back-off reached the root and the row is `NA` (`NO_SUPPORTED_NODE` or `ROOT_TOO_DISTANT`): the root. Else `null`. |
| `mixed_site_list` | The sites `mixed_sites` counts, by position. Each is an object: `position`, `alleles` (commonest first where measured), `major` and `minor` (the commonest two; both `null` when they are tied), `fractions` (each allele's share, in the order of `alleles`, to four decimals) and `depth` (reads; for a VCF, the allele depths `AD` summed, or `DP`; `null` without either). `major`, `minor` and `fractions` are `null` where the input only says which alleles are present: FASTA, HSD, arrays, and a VCF genotype without `AD` or a known caller's `AF`. An allele is a base, `-` for reads that delete the position, or for a VCF indel the record's allele as written (`A` and `AC` at 302), which is never read into the minor haplotype. `null` on a failed row. |
| `provenance` | An object holding the provenance columns: `evehap_version`, `tree_sha256`, `weights_sha256`, `reference`, `reference_sequence`, `reference_md5`, `options`. |

In `alternative_haplogroups`, the score is the Kulczynski similarity, unrounded and not scaled for
coverage. Scores within 1e-9 count as tied, and eveHap orders tied nodes by evidence, then path
length, then name.

## Text

```
Input: ERR1341839.chrM.bam
Sample: ERR1341839
  Haplogroup: L3'4'6
  Backed off from: L3'4
  Best-scoring: H5a2a, L4b1, K1a1b1*2
  Score: 0.178
  Quality: low
  Method: kulczynski
  Tree: rcrs
  Coverage: 0.07731
  Warnings: LOW_COVERAGE, LOW_DEPTH, BACKED_OFF
```

A blank line follows each row. Some lines appear only on some rows:

- `Backed off from:`, `Best-scoring:`: only when the JSON has `backed_off_from` or
  `best_haplogroups`.
- `Back-off stopped at: <root> (not confirmed)`: only when the JSON has `backed_off_to`. With
  `ROOT_TOO_DISTANT` the line ends `(confirmed, but the sample is too far from it)` instead.
- `Coverage: not measured for VCF input` for a plain VCF without `--callable-bed`.
- `Damage filter: <n> damage-type read bases ignored`: only when `--damage-filter` ran.
- `Second haplotype: <haplogroup> (carries <n> of <m> minor alleles)`: only when
  `minor_verdict` is `second_haplotype`.
- `Warnings:`: only when the row has a warning.
- A failed row has `Input:`, `Sample:` when known, `Tree:`, `Status: error` and `Error:`, and
  nothing else.

## Warning codes

The `warnings` field lists the codes below. TSV separates them by `;`, the text format's
`Warnings:` line by `, `, and JSON gives a list. A row can carry several. Each meaning is the
program's own message, word for word, so some are long.

For `HSD_SKIPPED_POLYS`, a warning on stderr names the skipped polymorphisms of each sample (the
first five, then how many more) and how to write one.

For `HSD_TWO_BASES`, a warning on stderr names the tokens of each sample (those of the first
five positions, then how many more positions), says what was done with them and links the
section of [notation.md](notation.md#two-tokens) that explains it.

For `HSD_UNALIGNED_INDEL`, a warning on stderr names, for each such place of a sample, the
tokens that were read and the tokens the tree writes for the same bases, says that the line
was not re-aligned, and links [notation.md](notation.md#unaligned-indels). The row's call is
the one made from the line as written.

For `HSD_LOWER_CASE`, a warning on stderr says once for the file how a lower-case base was
read, and links [notation.md](notation.md#lower-case). For `HSD_CAPITAL_D` it says once for
the file that `D` was read as a deletion, and links [notation.md](notation.md#d-and-d). Neither
is carried or said under `--notation`. With `--notation empop`, a warning says once for the
file how it was read and that the output is not an EMPOP profile, and links
[notation.md](notation.md#empop).

| Code | Meaning |
|------|---------|
| `LOW_COVERAGE` | Coverage below 50% - the score is scaled down. |
| `LOW_DEPTH` | Mean read depth over the observed positions below 10x - single reads may be errors; `low_depth_positions` counts the positions read by fewer than 10 reads. |
| `HETEROPLASMY` | Sites where the reads disagree or a genotype has two alleles: a site not called was left out of classification, a called one with a minor allele was scored on its major allele. For reads, only sites at least 10 reads deep with at least 3 reads of the minor allele count (`mixed_sites`; shallower sites not called are `unresolved_mixed_sites`). |
| `AMBIGUOUS_BASE` | Ambiguity codes (R, Y and the other two- and three-base codes) in the sequence were left out of classification. |
| `HOTSPOT_VARIANT` | Polys at recurrent hotspots (Haplogrep's list: 309.1C, 315.1C, 16519C and others) were left out of classification. |
| `NO_DATA` | No mtDNA position observed - no haplogroup called. |
| `NO_CALLED_RECORDS` | The VCF has no called mtDNA record (with --callable-bed, none in the BED) - no haplogroup called. A sample identical to rCRS produces the same file; supply an all-sites VCF or gVCF to call it (a callable-regions BED does not: it says where calls can be trusted, not that the sample was sequenced). |
| `NO_MATCH` | No haplogroup in the tree matched the observed positions - no haplogroup called. |
| `OUT_OF_RANGE_RECORDS` | VCF records outside rCRS positions 1-16569 were skipped. |
| `REVERSE_COMPLEMENTED` | The FASTA record is the reverse complement of the genome; it was read turned. |
| `CODING_REGION_IS_REFERENCE` | Every position of the FASTA record's coding region (577-16023) was read and is the reference's (rCRS), with no base inserted or deleted. Nothing about the call is changed: it is right for the sequence as written. Such a record is more often a copy of the reference, a consensus filled in from the reference, or a control-region sequence padded with it, than a genome of the reference's own haplogroup (H2a2a1), which it may still be: check how the sequence was made before relying on the call. |
| `ROTATED` | The FASTA record starts elsewhere than rCRS position 1 and runs past 16569; it was read around the origin. |
| `FRAGMENT_ENDS_ONLY` | No base of the FASTA record was far enough from its ends to be read: a fragment's ends are not read up to the first 40 bases in a row aligned without a gap (their alignment is uncertain), so nothing was left to classify. |
| `BACKED_OFF` | The best-scoring haplogroup's own defining sites were not observed (or were tied with other branches); the call is the deepest ancestor the data supports. |
| `HSD_NO_RANGE` | The HSD line gives no range: only its listed polymorphisms are read as observed. |
| `POOLED_SAMPLES` | The BAM/CRAM read groups name several samples: their reads were classified together as one, named after the file. |
| `SAMPLE_NAME_IS_FILE_NAME` | The BAM/CRAM read groups' sample name (SM) is a file name: it ends, in any case, in .fastq or .fq (alone or with .gz, .bz2 or .zst), .bam, .sam or .cram. `sample_id` is that name, as the file gives it; to report the sample, set SM in the read groups (samtools addreplacerg) and classify again, or rename `sample_id` in the output. |
| `ARRAY_SKIPPED_ROWS` | Array rows on the mtDNA chromosome whose position is not a number or lies outside 1-16569 were skipped (stderr says how many). |
| `ARRAY_HALF_CALLS` | Array genotypes with one base and one missing allele (A-, AN, G and 0) were read as the one base (stderr says how many). |
| `ARRAY_COORDINATES_SHIFTED` | The array export's mtDNA positions fit another sequence than rCRS (the Yoruba sequence of hg18 and hg19 chrM, in older exports) and were moved to rCRS (stderr names the table and the share of bases that match rCRS under each). |
| `ARRAY_COORDINATES_UNKNOWN` | The array export has too few mtDNA bases to tell whether its positions are on rCRS or the Yoruba sequence, and some lie at 310 or above, where the two differ: they were read as rCRS. |
| `ARRAY_REFERENCE_MISMATCH` | Fewer than 80% of the array export's mtDNA bases match rCRS under any known coordinate table: its positions or alleles may be on another reference or strand. |
| `HSD_LOWER_CASE` | A lower-case base in the HSD line was read by eveHap's default: unclear and not scored unless it is a transversion; --notation phylotree or empop reads one way. |
| `HSD_CAPITAL_D` | A capital D in the HSD line was read as a deletion; ISFG and EMPOP mean A, G or T by it; --notation phylotree or empop reads one way. |
| `HSD_TWO_BASES` | Two different tokens at one position of the HSD line were both kept: a state the called haplogroup expects counts for it; any other is listed as private, unless it is the rCRS base or an excluded hotspot. |
| `HSD_UNALIGNED_INDEL` | An insertion or deletion of the HSD line is written another way than the tree writes the same bases; the line is not re-aligned, so a mutation of the tree may go unmatched and the call be shallower. |
| `HSD_SKIPPED_POLYS` | HSD polymorphisms that could not be read, or lie outside 1-16569, were skipped. |
| `TOO_FEW_SITES` | Too few informative tree positions observed - no haplogroup called. |
| `UNWEIGHTED_LOW_DEPTH` | Reads with a mean depth below 5x on a mitoLeaf tree: scored with every mutation weighing the same, not with the weights derived from the tree; `weights_sha256` is empty on this row. A row no score decided (`TOO_FEW_SITES`, no data) does not carry it. |
| `LOW_DEPTH_WEIGHTS` | Reads with a mean depth below 5x on the rsrs tree: scored with Haplogrep's weights file as it is distributed (weights-rsrs.txt), not with the weights that follow the tree's branch counts; `weights_sha256` on this row is that file's. A row no score decided (`TOO_FEW_SITES`, no data) does not carry it. |
| `ROOT_ASSUMED` | The tree has no node equal to the RSRS, so it was rooted at its top node; ancestors and back-off follow the file's own rooting. |
| `LIBRARY_MISMATCH` | With --damage-filter: the read-end damage fits the other library type than --library-type (see evehap damage); the filter used --library-type as given. |
| `ROOT_TOO_DISTANT` | The sample is on neither branch just below the root, but differs from the root, for the share of the genome it shows, at more sites than any branch of the tree changes: it is unlike any lineage the tree knows (an outgroup or archaic sequence, another species, a mixture) - no haplogroup called. |
| `DAMAGE_SUSPECTED` | Refused as too far from the root (ROOT_TOO_DISTANT), but at least 80% of the read sample's differences from the root are C>T or G>A, the changes ancient-DNA damage makes, and the run did not use --damage-filter: rerun with --damage-filter (and the matching --library-type). |
| `ROOT_PARTLY_SHOWN` | The call is the root, but only some of the sites that confirm it (sites of the branches just below it that their descendants keep) were observed: its score and quality are capped below high, as for a backed-off call. |
| `REFERENCE_HAPLOGROUP_FALLBACK` | The sample is the reference (rCRS) but for at most three private variants (`extra_mutations`), so the call is the reference's own haplogroup (H2a2a1), which expects no mutation: the best-scoring haplogroup and every ancestor of it were unsupported, and the reference's haplogroup passed the back-off's tests. Its score is about a half and its quality is never high; `best_haplogroups` names the haplogroups that ranked first. It means the input shows almost nothing but the reference: true of a sample near rCRS, and also of a partial sequence filled in with rCRS or a variant-only VCF of a few regions, which should be given `--callable-bed` so that only the positions it covers are read. |
| `NO_SUPPORTED_NODE` | No haplogroup on the best-scoring path has an observed defining site, or the path reached the root and it is not confirmed (fewer than two sites of a branch just below it, among those the branch's descendants keep, were observed in the root's state) - no haplogroup called. |
