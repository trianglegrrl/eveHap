# eveHap

**Universal mtDNA Haplogroup Classifier**

eveHap is a Python implementation of mtDNA haplogroup classification, inspired by and building upon 
[Haplogrep 3](https://haplogrep.readthedocs.io/). It brings haplogroup classification into the Python 
ecosystem with support for modern high-coverage sequencing data as well as ancient DNA with damage filtering.

## Features

- **Pipeline-Friendly**: Explicit file paths required - no hidden auto-downloads
- **Offline-Ready**: Bundled `rsrs` and `rcrs` resources work without internet
- **Multiple Input Formats**: BAM, CRAM, VCF, FASTA, HSD, and consumer genotyping files (23andMe, AncestryDNA)
- **Kulczynski scoring** as in Haplogrep 3; with incomplete data the call backs off to the
  deepest ancestor the data supports, or `NA`
- **mitoLeaf Phylotree**: Optionally download the complete mitoLeaf phylotree (6400+ haplogroups)
- **Ancient DNA Support**: Damage pattern detection and filtering for C→T/G→A substitutions
- **Quality Metrics**: A score and quality label per call, the evidence behind it, coverage statistics, and QC warnings
- **Flexible Output**: TSV, JSON, or human-readable text

## Installation

```bash
cd evehap
pip install -e .
```

## Quick Start

```bash
# Classify using bundled resources (offline-ready, no download required; the rCRS tree)
evehap classify sample.bam

# The same with the bundled RSRS-rooted tree
evehap classify sample.bam --tree-type rsrs

# Classify a VCF file with specific sample
evehap classify samples.vcf.gz --sample-id HG00096

# Classify multiple files with output to TSV
evehap classify *.bam -o results.tsv

# Classify ancient DNA with damage filtering
evehap classify ancient.bam --tree-type rsrs --damage-filter

# Download mitoLeaf tree (more haplogroups) and use it
evehap download --outdir ./evehap_data/
evehap classify sample.bam --tree ./evehap_data/mitoleaf_tree.json --reference ./evehap_data/rCRS.fasta

# Estimate ancient DNA damage rates
evehap damage ancient.bam

# Show version and bundled resources
evehap version
```

## Usage

### classify

Classify mtDNA haplogroup from input files.

```bash
evehap classify [OPTIONS] INPUT_FILES...

Options:
  --tree-type [rcrs|rsrs]         Bundled phylotree: rcrs (rCRS-rooted, matches Haplogrep3) or rsrs
                                  (RSRS-rooted, for ancient DNA studies)  [default: rcrs]
  --format [auto|bam|vcf|fasta|hsd|microarray]
                                  Input format; auto reads a .txt, .csv or unknown extension to
                                  tell its format
  -o, --output FILE               Output file (default: stdout); its directory must exist and be
                                  writable
  --output-format [json|tsv|text]
                                  Output format
  --tree TEXT                     Override phylotree file path (default: auto-select based on
                                  --tree-type)
  --reference TEXT                Override reference FASTA path (default: bundled rCRS)
  --damage-filter                 BAM/CRAM only: ignore read bases within 3 of a read end that may
                                  be ancient DNA deamination, in the read's own orientation: a T at
                                  the 5' end and an A at the 3' end (double-stranded library, the
                                  default), or a T at either end (--library-type single-stranded).
                                  Distances from a read end count soft-clipped bases as part of the
                                  read
  --library-type [double-stranded|single-stranded]
                                  With --damage-filter: double-stranded (default; T at a read's 5'
                                  end, A at its 3' end) or single-stranded (T near both ends of the
                                  read as sequenced)
  --method TEXT                   Classification method: kulczynski (auto means the same; traversal
                                  was removed in 1.0.0)
  --min-depth INTEGER RANGE       BAM/CRAM only: reads needed to call a position (default 1)  [x>=1]
  --min-major-fraction FLOAT RANGE
                                  BAM/CRAM only: share of the reads the commonest base needs for a
                                  call (default 0.9). Below 1.0, one read disagreeing with all the
                                  others is also tolerated from 4 reads up, whatever the share; at
                                  1.0 every read must agree. A site not called (a tie, or more
                                  discordant reads than this allows) is not scored; it is
                                  HETEROPLASMY when at least 10 reads deep with 3 reads of the minor
                                  allele, else counted in unresolved_mixed_sites  [0.5<x<=1.0]
  --top-n INTEGER RANGE           Number of alternatives to report  [default: 5; x>=1]
  --sample-id TEXT                Classify only this sample of a multi-sample VCF, HSD or FASTA
                                  (default: every sample, one row each, in file order); refused for
                                  BAM/CRAM and microarray input
  --include-filtered              VCF: also read records whose FILTER is not PASS (skipped by
                                  default)
  -q, --quiet                     Suppress progress output
  --help                          Show this message and exit.
```

**Tree Options:**

| Option | Description | Haplogroups | Requires Download |
|------|-------------|-------------|-------------------|
| `--tree-type rcrs` (the default) | Bundled rCRS-based XML tree | 6,380 | No (bundled) |
| `--tree-type rsrs` | Bundled RSRS-based XML tree | 5,435 | No (bundled) |
| `--tree mitoleaf_tree.json` | mitoLeaf JSON tree (with the rcrs weights unless `--tree-type rsrs`) | ~6400 | Yes |

```bash
# Use bundled rCRS tree (the default; offline-ready)
evehap classify sample.bam

# Use bundled RSRS tree (offline-ready)
evehap classify sample.bam --tree-type rsrs

# Download and use mitoLeaf tree (most comprehensive)
evehap download --outdir ./evehap_data/
evehap classify sample.bam --tree ./evehap_data/mitoleaf_tree.json --reference ./evehap_data/rCRS.fasta
```

An error is one line on stderr that names the file. `--debug`, given before the command, also
prints each error's traceback, for a bug report:

```bash
evehap --debug classify sample.bam
```

### download

Download phylotree and reference resources.

```bash
evehap download --outdir ./evehap_data/

Options:
  -o, --outdir PATH               REQUIRED: Directory to save downloaded files
  --category [all|reference|phylotree]
                                  Category to download (default: all)
  --resource TEXT                 Specific resource(s) to download
  --force                         Overwrite existing files
  --check-updates                 Check for updates without downloading
  --list                          List available resources
```

```bash
# Download all resources
evehap download --outdir ./evehap_data/

# List available resources
evehap download --outdir ./evehap_data/ --list

# Download only the mitoLeaf tree
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree

# Check for updates
evehap download --outdir ./evehap_data/ --check-updates
```

Each file is checked before it is saved: a reply that is cut short, empty, or not the
file's format (an HTML error page, say) is refused and leaves no file. A failed resource
does not stop the others; `download` then names the ones that failed and exits 1.

### info

Show information about an input file.

```bash
evehap info sample.bam
```

### damage

Estimate ancient DNA damage rates from BAM file.

```bash
evehap damage ancient.bam
```

### download

Download reference sequences and phylotree resources.

```bash
evehap download [OPTIONS]

Options:
  -o, --outdir PATH                     REQUIRED: Directory to save downloaded files
  --category [all|reference|phylotree]  Category of resources (default: all)
  --resource TEXT                       Specific resource(s) to download
  --force                               Overwrite existing files
  --check-updates                       Check for updates without downloading
  --list                                List available resources
```

**Available Resources:**

| Resource | Source | Description |
|----------|--------|-------------|
| **Reference Sequences** | | |
| `rsrs` | [phylotree.org](https://www.phylotree.org/resources/RSRS.fasta) | Reconstructed Sapiens Reference Sequence |
| `rcrs` | [phylotree.org](https://www.phylotree.org/resources/rCRS.fasta) | Revised Cambridge Reference Sequence |
| **mitoLeaf Phylotree Data** | | |
| `mitoleaf-tree` | [forensicgenomics.github.io](https://forensicgenomics.github.io/mitoLeaf/data/tree.json) | Complete phylotree in JSON format (~15MB) |
| `mitoleaf-motifs` | [forensicgenomics.github.io](https://forensicgenomics.github.io/mitoLeaf/data/hgmotifs.json) | Haplogroup defining mutations |
| `mitoleaf-representatives` | [forensicgenomics.github.io](https://forensicgenomics.github.io/mitoLeaf/data/mito_representatives.csv) | Representative sequences per haplogroup |

**Examples:**

```bash
# Download all resources
evehap download --outdir ./evehap_data/

# Download only reference sequences
evehap download --outdir ./evehap_data/ --category reference

# Download only phylotree data
evehap download --outdir ./evehap_data/ --category phylotree

# Download specific resource
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree

# Check for updates to installed resources
evehap download --outdir ./evehap_data/ --check-updates

# Force re-download (update all)
evehap download --outdir ./evehap_data/ --force

# List all available resources
evehap download --outdir ./evehap_data/ --list
```

### version

Show version information and installed resources.

```bash
evehap version
```

Output shows:
- Package version and directory
- Bundled phylotrees and reference with sizes
- The source of each bundled data file (full notices in `evehap/data/NOTICE`)
- Downloadable resources, and example commands

**Example:**

```bash
$ evehap version
eveHap v<version>
Package directory: /path/to/evehap

Bundled resources (offline-ready):

  Phylotrees:
    ✓ --tree-type rsrs  (tree-rsrs.xml, 1837.7 KB)
    ✓ --tree-type rcrs  (tree-rcrs.xml, 2369.2 KB)

  References:
    ✓ --reference rcrs  (rCRS.fasta, 16.7 KB)

  Sources (full notices: evehap/data/NOTICE):
    Source: tree-rcrs.xml  https://github.com/genepi/phylotree-fu-rcrs/...  (commit 75fde97...; MIT ...)
    ...

Downloadable resources:
    rsrs: Reconstructed Sapiens Reference Sequence
    rcrs: Revised Cambridge Reference Sequence
    mitoleaf-tree: Complete phylotree (JSON format, ~15MB)
    mitoleaf-motifs: Haplogroup defining mutations
    mitoleaf-representatives: Representative sequences per haplogroup

Example usage:
  # Using bundled resources (offline-ready):
  evehap classify sample.bam

  # Download and use mitoLeaf (6400+ haplogroups):
  evehap download --outdir ./evehap_data/
  evehap classify sample.bam --tree ./evehap_data/mitoleaf_tree.json --reference ./evehap_data/rCRS.fasta
```

## Python API

```python
from evehap.adapters.bam import BAMAdapter
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree

# Load phylotree (mitoLeaf JSON or Haplogrep XML - auto-detected)
phylotree = Phylotree.load("data/phylotree/mitoleaf/tree.json")

# Extract profile from BAM
adapter = BAMAdapter(reference_path="data/reference/rCRS.fasta")
profile = adapter.extract_profile("sample.bam")

# Classify
classifier = Classifier(phylotree)
result = classifier.classify(profile)

print(f"Haplogroup: {result.haplogroup}")
print(f"Score: {result.confidence:.3f}")  # not a probability
print(f"Quality: {result.quality}")
```

## Supported Input Formats

| Format | Extensions | Description |
|--------|-----------|-------------|
| BAM/CRAM | `.bam`, `.cram` | Aligned sequencing reads |
| VCF | `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf` | Variant call format |
| FASTA | `.fasta`, `.fa`, `.fna`, `.fas`, `.fsa` | Consensus sequences |
| HSD | `.hsd` | Haplogrep polymorphism format |
| Microarray | `.txt`, `.csv` | 23andMe, AncestryDNA raw data |

A `.txt` or `.csv` file, or one with another extension, is read to tell its format: an HSD,
FASTA or VCF saved as `.txt` is read as one, and a file that is none of these is refused. A SAM
file is refused with how to convert it to an indexed BAM.

In an HSD file, a line starting with `#` is a comment and is skipped, so a sample whose id
starts with `#` is not read.

## Classification Methods

### Kulczynski Scoring

Uses the Kulczynski similarity measure to score each haplogroup based on the proportion of expected mutations present in the sample.

The reported haplogroup must have an observed defining site on its own branch. When the best-scoring haplogroup's own sites were not observed (or several branches tie), the call backs off to the deepest ancestor the data supports and the row carries the warning `BACKED_OFF` (JSON: `backed_off_from`). In BAM or CRAM input, a haplogroup whose parent's own sites were none of them observed needs two observed sites of its own (one wrong base on one read is otherwise enough at low depth). Nor is a haplogroup reported below an ancestor whose own sites observed are all against it, with one of them a site the tree changes on fewer than 10 branches: the call backs off above that ancestor. With fewer than 20 informative tree positions observed, or no supported ancestor, the row is `NA` (`TOO_FEW_SITES`, `NO_SUPPORTED_NODE`). The root (mt-MRCA on the rCRS tree, mtMRCA on the RSRS tree) is reported only when each branch just below it (L0, L1'2'3'4'5'6) has two sites observed in the root's state, among the sites that branch's descendants keep (182, 146, 11914, 263 and 12720 do not count: many descendants carry them back in the root's state), and none in its own; a back-off that reaches an unconfirmed root is `NA` with `NO_SUPPORTED_NODE`, and the JSON names the root in `backed_off_to`. A confirmed root that differs from the sample at more than 33 sites per whole genome shown (more than the longest branch of the tree changes; 33 times the share shown, to the nearest whole site: 33 for a full sequence, 17 for one with half its positions called) is `NA` with `ROOT_TOO_DISTANT`: an outgroup-like sequence. A BAM or CRAM sample refused this way when the run did not use `--damage-filter`, at least 80% of whose differences from the root are C>T or G>A (the changes ancient-DNA damage makes), also carries `DAMAGE_SUSPECTED`: unfiltered damage can push a true root sample over the limit, so rerun it with `--damage-filter`. A root shown at only some of those branches' kept sites is at most "medium", with the warning `ROOT_PARTLY_SHOWN`. A call whose own sites observed are all hotspots (sites the tree changes on 20 or more branches, such as 16311C, 16189C or, on the rCRS tree, H1's 3010A) is at most "medium" too: one wrong base there moves the call to such a twig with full confidence.

The tree-traversal method (`--method traversal`) was removed in 1.0.0: it returned wrong haplogroups on error-free data.

## Reference Sequences

eveHap supports two mtDNA reference sequences:

### RSRS (Reconstructed Sapiens Reference Sequence)

The ancestral human mtDNA sequence reconstructed from phylogenetic analysis. The RSRS-based phylotree has the complete haplogroup structure starting from mtMRCA (mitochondrial Most Recent Common Ancestor).

- **Use for**: Phylotree structure, haplogroup classification
- **Source**: [phylotree.org/resources/RSRS.fasta](https://www.phylotree.org/resources/RSRS.fasta)

### rCRS (Revised Cambridge Reference Sequence)

The standard reference for modern mtDNA sequencing. Most BAM/VCF files are aligned to rCRS. It represents haplogroup H2a2a1 (a European lineage).

- **Use for**: Sequence alignment, variant calling
- **Source**: [phylotree.org/resources/rCRS.fasta](https://www.phylotree.org/resources/rCRS.fasta)

**Note**: eveHap automatically handles the translation between rCRS-aligned input files and the RSRS-based phylotree.

## Ancient DNA Damage Filtering

Ancient DNA exhibits characteristic damage patterns:
- C→T substitutions at 5' read ends
- G→A substitutions at 3' read ends

Use `--damage-filter` to automatically detect and filter potentially damaged bases.

## Output Formats

### TSV (default)

```
input	sample_id	haplogroup	score	quality	coverage	depth	method	tree	warnings	status	error	mixed_sites	unresolved_mixed_sites	low_depth_positions	damage_filtered	damage_masked_bases	call_status	path_sites	path_observed	path_supporting	path_conflicting	branch_sites	branch_observed	branch_supporting	branch_conflicting	tied_nodes	evehap_version	tree_sha256	weights_sha256	reference	reference_sha256	options
sample.fasta	J1c2f_sample	J1c2f	1.000	high	0.99988		kulczynski	rcrs	AMBIGUOUS_BASE	ok		1	0		false		called	53	53	53	0	1	1	1	0	1	1.0.0.dev0	07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be	5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23	rcrs	56272590b334e9ae7ff46c5f5501568fdfba302c4f989d5e845da091aa2d01d5	format=auto;method=kulczynski;damage_filter=off;library_type=;min_depth=1;min_major_fraction=0.9;include_filtered=off
```

`input` is the file as given on the command line. A file that cannot be read at all has
one row with an empty `sample_id`, status `error` and the reason in `error`.

`tree` names the tree the row was classified with: `rcrs` or `rsrs` for a bundled tree
(`--tree-type`), or the path of a `--tree` file as given on the command line. Every row
has it, failed rows too. `method` names the scoring method, not the tree.

Every field is one line: a tab or line break in a path, a sample id or an error becomes
a space in TSV, and in the text format's `Input:`, `Sample:`, `Tree:` and `Error:` lines (JSON
keeps them as they are).

A TSV field a spreadsheet would run as a formula is written with a `'` before it, so it
shows as text: one that starts with `=` or `@` (a sample id or path such as `=1+1`), and
one that starts with `+` or `-`, is not a plain number and holds `(`, `!`, `|`, `=` or `@`
(`+cmd|'/C calc'!A0`). `-1`, `-x` and `+ctrl` are written as they are. JSON and text keep
every field as it is.

Every format prints the same numbers: the score to three decimals, the coverage to five, which tells every number of positions apart,
and the mean depth to two, rounded down.

`coverage` (JSON `coverage_fraction`) is the share of the 16,569 rCRS positions the input
gives a base or a deletion for, as eveHap read it, whatever the input: for BAM/CRAM the
positions with at least `--min-depth` reads and a called base (a mixed site left out is not
counted); for FASTA the aligned bases that are not N or an ambiguity code; for HSD the
range, plus any listed polymorphism outside it; for an array the probed positions with a
call. A VCF lists variants and never says which positions were sequenced, so its coverage
is empty (JSON `null`); its unlisted positions are still read as the reference when
scoring. How much of the call itself was seen is `path_observed / path_sites` (for a VCF,
counting the positions assumed to be the reference).

`score` is in [0, 1] and is **not a probability**. For a call at a best-scoring
haplogroup it is the weighted Kulczynski similarity between the sample and the haplogroup;
for a call backed off to an ancestor, the share of its own branch's observed sites seen as
expected, at most the best haplogroup's score. Either is scaled down below 50% coverage
(by 0.7 from 25%, 0.5 from 10%, 0.3 below). It has not been calibrated against how often
calls are right, so it ranks calls; it does not say how likely one is to be correct. JSON
also has it as `confidence`, its name before 1.0.0. `quality` is read from the printed
score by fixed thresholds: `high` at 0.9 or more, `medium` at 0.7 or more, `low` below.
A call backed off to an ancestor (`BACKED_OFF`), a root partly shown (`ROOT_PARTLY_SHOWN`)
or a call whose own branch is supported only at hotspot sites has its score capped at
0.899, so it is at most `medium`; an `NA` row scores 0 and is `low`. The two never
disagree.

The columns after `error` (in JSON, keys of the same names) count what the row rests on,
then record what the run was made with. The counts are empty on a failed row; the
provenance columns are filled on every row, so rows merged from several runs keep theirs.
In JSON the provenance fields are an object under `provenance`. The files are hashed once,
before any input is read; a file that cannot be read stops the run with exit code 3.

| Field | Meaning |
|-------|---------|
| `mixed_sites` | Sites behind `HETEROPLASMY` or `AMBIGUOUS_BASE`: sites left out of scoring because the input shows two alleles, and called sites whose minor allele is listed at 10% or more (scored on their major allele). For reads, a site counts only when it is at least 10 reads deep and at least 3 reads show the minor allele; any VCF genotype with two alleles, array call with two bases or ambiguity code counts. |
| `unresolved_mixed_sites` | BAM/CRAM only (0 otherwise): sites left out of scoring because the reads disagree, but too shallow or with too few minor-allele reads to call heteroplasmy. |
| `low_depth_positions` | Observed positions read by fewer than 10 reads; empty for input without read depth (FASTA, HSD, arrays, a VCF without `DP`). |
| `damage_filtered` | `true` when `--damage-filter` ran on the sample's reads, else `false`. |
| `damage_masked_bases` | Read bases `--damage-filter` ignored; empty when it did not run. The text format prints it as a `Damage filter:` line. |
| `call_status` | `called` (a best-scoring haplogroup), `resolved_to_ancestor` (the back-off settled on an ancestor, warning `BACKED_OFF`) or `no_call` (`NA`). |
| `path_sites` | States that set the call apart from the root (mt-MRCA, or mtMRCA on the RSRS tree): where the call differs from it, net of changes reverted on the way (back mutations). For a call at the root, the root's own differences from rCRS. Empty for `NA`. |
| `path_observed` | Of `path_sites`, those the input shows (a damage-like base on few reads against a state counts as not shown, as the back-off counts it). `path_observed / path_sites` is the share of the call's defining sites observed. |
| `path_supporting` | Of `path_observed`, those observed as the call expects. |
| `path_conflicting` | Of `path_observed`, those observed otherwise. |
| `branch_sites`, `branch_observed`, `branch_supporting`, `branch_conflicting` | The same for the call's own branch: the states it changes from its parent. |
| `tied_nodes` | Haplogroups tied for the best score (1 when one scored best); empty when no haplogroup was scored (`NO_DATA`, `TOO_FEW_SITES` and the like). |
| `evehap_version` | The eveHap version that wrote the row. |
| `tree_sha256` | sha256 of the tree file read (the bundled trees' are in `evehap/data/NOTICE`). |
| `weights_sha256` | sha256 of the mutation weights file read; empty when the tree is scored without one. |
| `reference` | `rcrs` for the bundled rCRS, else the `--reference` path as given. |
| `reference_sha256` | sha256 of the reference FASTA read. |
| `options` | The options that can change a call, with the values used (defaults filled in): `format`, `method`, `damage_filter`, `library_type`, `min_depth`, `min_major_fraction`, `include_filtered`, as `name=value` pairs separated by `;`. |

### JSON

A list with one object per row (this row is `ERR1341839.chrM.bam` from the test fixtures;
its mutation lists are cut to three entries and its alternatives to two):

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
    "provenance": {
      "evehap_version": "1.0.0.dev0",
      "tree_sha256": "07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be",
      "weights_sha256": "5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23",
      "reference": "rcrs",
      "reference_sha256": "56272590b334e9ae7ff46c5f5501568fdfba302c4f989d5e845da091aa2d01d5",
      "options": "format=auto;method=kulczynski;damage_filter=off;library_type=;min_depth=1;min_major_fraction=0.9;include_filtered=off"
    }
  }
]
```

### Text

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

### Warning codes

The `warnings` field lists the codes below: separated by `;` in TSV, by `, ` on the text
format's `Warnings:` line, and as a list in JSON. A row can carry several.

| Code | Meaning |
|------|---------|
| `LOW_COVERAGE` | Coverage below 50% - the score is scaled down. |
| `LOW_DEPTH` | Mean read depth over the observed positions below 10x - single reads may be errors; `low_depth_positions` counts the positions read by fewer than 10 reads. |
| `HETEROPLASMY` | Sites where the reads disagree or a genotype has two alleles: a site not called was left out of classification, a called one with a minor allele was scored on its major allele. For reads, only sites at least 10 reads deep with at least 3 reads of the minor allele count (`mixed_sites`; shallower sites not called are `unresolved_mixed_sites`). |
| `AMBIGUOUS_BASE` | Ambiguity codes (R, Y and the other two- and three-base codes) in the sequence were left out of classification. |
| `HOTSPOT_VARIANT` | Polys at recurrent hotspots (Haplogrep's list: 309.1C, 315.1C, 16519C and others) were left out of classification. |
| `NO_DATA` | No mtDNA position observed - no haplogroup called. |
| `NO_CALLED_RECORDS` | The VCF has no called mtDNA record - no haplogroup called. A sample identical to rCRS produces the same file; supply an all-sites VCF or gVCF to call it. |
| `NO_MATCH` | No haplogroup in the tree matched the observed positions - no haplogroup called. |
| `OUT_OF_RANGE_RECORDS` | VCF records outside rCRS positions 1-16569 were skipped. |
| `REVERSE_COMPLEMENTED` | The FASTA record is the reverse complement of the genome; it was read turned. |
| `ROTATED` | The FASTA record starts elsewhere than rCRS position 1 and runs past 16569; it was read around the origin. |
| `FRAGMENT_ENDS_ONLY` | No base of the FASTA record was far enough from its ends to be read: a fragment's ends are not read up to the first 40 bases in a row aligned without a gap (their alignment is uncertain), so nothing was left to classify. |
| `BACKED_OFF` | The best-scoring haplogroup's own defining sites were not observed (or were tied with other branches); the call is the deepest ancestor the data supports. |
| `HSD_NO_RANGE` | The HSD line gives no range: only its listed polymorphisms are read as observed. |
| `POOLED_SAMPLES` | The BAM/CRAM read groups name several samples: their reads were classified together as one, named after the file. |
| `ARRAY_SKIPPED_ROWS` | Array rows on the mtDNA chromosome whose position is not a number or lies outside 1-16569 were skipped; stderr says how many. |
| `HSD_SKIPPED_POLYS` | HSD polymorphisms that could not be read, or lie outside 1-16569, were skipped. |
| `TOO_FEW_SITES` | Too few informative tree positions observed - no haplogroup called. |
| `ROOT_ASSUMED` | The tree has no node equal to the RSRS, so it was rooted at its top node; ancestors and back-off follow the file's own rooting. |
| `LIBRARY_MISMATCH` | With --damage-filter: the read-end damage fits the other library type than --library-type (see evehap damage); the filter used --library-type as given. |
| `ROOT_TOO_DISTANT` | The sample is on neither branch just below the root, but differs from the root, for the share of the genome it shows, at more sites than any branch of the tree changes: it is unlike any lineage the tree knows (an outgroup or archaic sequence, another species, a mixture) - no haplogroup called. |
| `DAMAGE_SUSPECTED` | Refused as too far from the root (ROOT_TOO_DISTANT), but at least 80% of the read sample's differences from the root are C>T or G>A, the changes ancient-DNA damage makes, and the run did not use --damage-filter: rerun with --damage-filter (and the matching --library-type). |
| `ROOT_PARTLY_SHOWN` | The call is the root, but only some of the sites that confirm it (sites of the branches just below it that their descendants keep) were observed: its score and quality are capped below high, as for a backed-off call. |
| `NO_SUPPORTED_NODE` | No haplogroup on the best-scoring path has an observed defining site, or the path reached the root and it is not confirmed (fewer than two sites of a branch just below it, among those the branch's descendants keep, were observed in the root's state) - no haplogroup called. |

## Pipeline Integration

eveHap is designed to be pipeline-friendly for batch processing on HPC and cloud environments. All resource paths must be explicitly specified - no hidden auto-downloads.

### Using Bundled Resources (Offline-Ready)

```bash
# Bundled resources work without internet access (the rCRS tree; --tree-type rsrs for RSRS)
evehap classify sample.bam
```

### Using Downloaded Resources

```bash
# Download resources to a directory
evehap download --outdir ./evehap_data/

# Use downloaded files explicitly
evehap classify sample.bam \
    --tree ./evehap_data/mitoleaf_tree.json \
    --reference ./evehap_data/rCRS.fasta
```

### Nextflow

```bash
# Using bundled resources (the rCRS tree; --tree_type rsrs for the RSRS tree)
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --outdir results/

# Using downloaded resources
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --tree ./evehap_data/mitoleaf_tree.json \
    --reference ./evehap_data/rCRS.fasta \
    --outdir results/

# SLURM cluster, RSRS tree
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --tree_type rsrs \
    -profile slurm
```

### Snakemake

```bash
cd pipelines/snakemake

# Using bundled resources (the rCRS tree; tree_type=rsrs for the RSRS tree)
snakemake --cores 4 --config input_dir=../../samples

# SLURM cluster, RSRS tree
snakemake --profile profiles/slurm --config tree_type=rsrs
```

See `pipelines/README.md` for complete documentation.

## Testing

```bash
# Run all tests
pytest tests/

# Run fast tests only (exclude slow benchmarks)
pytest tests/ -m "not slow"

# Run with verbose output
pytest tests/ -v
```

## Project Structure

```
evehap/
├── evehap/
│   ├── adapters/       # Input format adapters
│   │   ├── bam.py      # BAM/CRAM adapter
│   │   ├── vcf.py      # VCF adapter
│   │   ├── fasta.py    # FASTA adapter
│   │   ├── hsd.py      # HSD adapter
│   │   └── microarray.py  # 23andMe/Ancestry adapter
│   ├── core/           # Core classification logic
│   │   ├── classifier.py  # Classifier algorithms
│   │   ├── damage.py   # Ancient DNA damage filtering
│   │   ├── phylotree.py   # Phylotree parser
│   │   └── profile.py  # AlleleProfile data structures
│   ├── output/         # Output formatting
│   │   ├── report.py   # Report generation
│   │   └── result.py   # Result data structures
│   └── cli.py          # Command-line interface
├── data/
│   ├── phylotree/      # Phylotree data files
│   │   ├── tree-rsrs.xml  # RSRS-based tree (default, complete phylogeny)
│   │   ├── tree.xml       # rCRS-based tree
│   │   └── mitoleaf/      # mitoLeaf data (downloaded)
│   │       ├── tree.json          # Complete phylotree (JSON)
│   │       ├── hgmotifs.json      # Haplogroup motifs
│   │       └── mito_representatives.csv
│   └── reference/      # Reference sequences (downloaded)
│       ├── RSRS.fasta  # Reconstructed Sapiens Reference Sequence
│       └── rCRS.fasta  # Revised Cambridge Reference Sequence
└── tests/              # Test suite
```

## Requirements

- Python 3.10+
- pysam
- click
- numpy

## License

MIT. See [LICENSE](LICENSE). The bundled phylotrees and weights are MIT-licensed work of the Institute of Genetic Epidemiology; their notice, and the source of every bundled data file, are in [evehap/data/NOTICE](evehap/data/NOTICE).

Releases up to 0.1.2 were published under the PolyForm Noncommercial License 1.0.0; 1.0.0 and later are MIT.

## Citation

If you use eveHap in your research, please cite both eveHap and the foundational Haplogrep 3 work:

**Haplogrep 3** (classification methodology and phylotree data):
> Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3 - an interactive 
> haplogroup classification and analysis platform. Nucleic Acids Res. 2023. 
> https://doi.org/10.1093/nar/gkad284

**eveHap** (this implementation):
> eveHap: Universal mtDNA Haplogroup Classifier
> https://doi.org/10.5281/zenodo.18305868

## Acknowledgments

eveHap implements haplogroup classification algorithms originally developed by the Haplogrep team 
at the Medical University of Innsbruck. We are grateful for their foundational work in making 
mtDNA haplogroup classification accessible and rigorous.

