# eveHap

**Universal mtDNA Haplogroup Classifier**

eveHap classifies mitochondrial DNA (mtDNA) haplogroups. It is a Python program modelled on
[Haplogrep 3](https://haplogrep.readthedocs.io/) and uses Haplogrep 3's phylogenetic trees and
weights. It reads modern and ancient DNA, low-depth BAM files included, and says how much of each
call the data support.

## Features

- Inputs: BAM, CRAM, VCF, FASTA, HSD, and consumer genotyping exports (23andMe, AncestryDNA).
- Scoring: Kulczynski, as in Haplogrep 3. When the data are incomplete, the call backs off to the
  deepest ancestor the data support, or is `NA`. Every place where a call can differ from
  Haplogrep 3's by design is listed, with its reason and tests, in [DEVIATIONS.md](DEVIATIONS.md).
- Offline: the `rcrs` and `rsrs` trees and the rCRS and RSRS sequences are bundled. Nothing is downloaded
  unless you run `evehap download`, and a downloaded file is always given by its path.
- The mitoLeaf tree is an optional download (`evehap download`).
- Ancient DNA: `evehap damage` measures deamination, and `--damage-filter` ignores likely damaged
  bases at read ends.
- Each call has a score, a quality label, the counts of evidence behind it, coverage, depth and
  warnings.
- Output as TSV, JSON or text.

## Installation

From PyPI:

```bash
pip install evehap
```

From Bioconda, once the 1.1.0 package is built there:

```bash
conda install -c bioconda evehap
```

From source:

```bash
git clone https://github.com/trianglegrrl/eveHap
cd eveHap
pip install -e .
```

eveHap needs Python 3.11 or later.

## Quick Start

```bash
# Classify with the bundled rCRS tree (the default; no download needed)
evehap classify sample.bam

# The same with the bundled RSRS tree
evehap classify sample.bam --tree-type rsrs

# One sample of a multi-sample VCF
evehap classify samples.vcf.gz --sample-id HG00096

# Several files, written to one TSV file
evehap classify *.bam -o results.tsv

# Ancient DNA, ignoring likely damaged bases at read ends
evehap classify ancient.bam --tree-type rsrs --damage-filter

# Download the mitoLeaf tree and the other resources
evehap download --outdir ./evehap_data/

# Measure ancient DNA damage
evehap damage ancient.bam

# Show the version and the bundled resources
evehap version
```

## Usage

### classify

Classify the samples in one or more input files.

```bash
evehap classify [OPTIONS] INPUT_FILES...

Options:
  --tree-type [rcrs|rsrs|mitoleaf]
                                  Tree: rcrs (rCRS-rooted, as in Haplogrep 3), rsrs (RSRS-rooted) or
                                  mitoleaf (a downloaded tree, given with --tree)  [default: rcrs]
  --format [auto|bam|vcf|fasta|hsd|microarray]
                                  Input format. auto goes by the extension, and reads a .txt, .csv
                                  or unknown file to tell its format. A FASTA may be compressed with
                                  gzip or bgzip  [default: auto]
  -o, --output FILE               Output file; its directory must exist  [default: standard output]
  --output-format [json|tsv|text]
                                  Output format  [default: tsv]
  --tree TEXT                     Tree file to use in place of the bundled one: PhyloTree XML, or
                                  mitoLeaf JSON
  --reference TEXT                Deprecated, to be removed in 2.0: it changes nothing, as every
                                  input is read, and a CRAM decoded, with the bundled rCRS. A FASTA
                                  given must hold the rCRS (alone, among other sequences as chrM or
                                  MT, or elongated as CircularMapper writes it), else exit 2. rcrs
                                  names the bundled rCRS  [default: rcrs]
  --root [rcrs|rsrs]              With an XML --tree: the root its polys are written against
                                  (default: inferred from the tree; a tree that does not show it is
                                  refused)
  --damage-filter                 BAM/CRAM only: ignore read bases within 3 of a read end that may
                                  be ancient DNA damage. In the read's own orientation that is a T
                                  at the 5' end or an A at the 3' end (double-stranded library), or
                                  a T at either end (--library-type single-stranded). Soft-clipped
                                  bases count towards the distance. At any distance from the end, a
                                  site's minority bases that are a damage-type change from its
                                  majority base are not counted either: C>T or G>A in the read's
                                  orientation (single-stranded: C>T only). Use only on damaged
                                  libraries (see evehap damage).
  --library-type [double-stranded|single-stranded]
                                  With --damage-filter: the library it assumes, double-stranded or
                                  single-stranded  [default: double-stranded]
  --method TEXT                   Classification method: kulczynski, or auto, which is the same
                                  [default: auto]
  --min-depth INTEGER RANGE       BAM/CRAM only: reads needed to call a position  [default: 1]
                                  [x>=1]
  --min-major-fraction FLOAT RANGE
                                  BAM/CRAM only: share of the reads the commonest base needs for a
                                  call. Below 1.0, one read disagreeing with all the others is also
                                  tolerated from 4 reads up; at 1.0 every read must agree. A site
                                  not called is not scored: it is HETEROPLASMY when 10 or more reads
                                  deep with 3 or more minor-allele reads, else counted in
                                  unresolved_mixed_sites  [default: 0.9]  [0.5<x<=1.0]
  --top-n INTEGER RANGE           JSON output only: how many alternative haplogroups a row lists,
                                  the best-scoring nodes other than the call  [default: 4]  [x>=1]
  --sample-id TEXT                Classify only this sample of a multi-sample VCF, HSD or FASTA;
                                  refused for BAM/CRAM and microarray input  [default: every sample,
                                  in file order]
  --include-filtered              VCF: also read records whose FILTER is not PASS (skipped by
                                  default)
  -q, --quiet                     Print no progress lines (errors and warnings are still printed)
  --help                          Show this message and exit.
```

`--top-n` sets how many alternatives a JSON row lists (`alternative_haplogroups`): the
best-scoring nodes other than the call, best first. TSV and text output list none, so `--top-n`
with them exits 2.

`--tree-type` chooses the tree: `rcrs` (the default) and `rsrs` are bundled, and `mitoleaf`
reads the downloaded mitoLeaf tree given with `--tree`. A `.json` `--tree` is read as mitoLeaf when
`--tree-type` is not given. [Phylogenetic trees](#phylogenetic-trees) describes each tree and the
names it produces.

An error is one line on stderr that names the file. `--debug`, given before the command, also
prints each error's traceback, for a bug report:

```bash
evehap --debug classify sample.bam
```

### download

Download the mitoLeaf tree and its tables. The reference sequences are bundled, not downloaded.

```bash
evehap download [OPTIONS]

Options:
  -o, --outdir PATH               Directory to save the files in; created if missing  [required]
  --category [all|reference|phylotree]
                                  Download only the resources of this category; reference is
                                  refused: the reference sequences are bundled  [default: all]
  --resource TEXT                 Download only this resource (repeat for more; --list names them)
  --force                         Download again a file that is already there
  --check-updates                 Say which files in --outdir are missing or not the pinned ones,
                                  and whether upstream serves a different file; download nothing.
                                  Exits 1 if upstream cannot be checked
  --list                          List the resources, marking those already in --outdir
  --help                          Show this message and exit.
```

The rCRS and RSRS reference sequences are bundled (`evehap version` prints where), so `download`
fetches neither: `--category reference`, `--resource rcrs` and `--resource rsrs` are usage errors
(exit 2) that name the bundled files.

`download` checks each file before it saves it. Every resource comes from a fixed URL, and the
file must have the sha256 and size eveHap records for it. A reply that is cut short, empty, not in
the file's format (an HTML error page, say), or not the recorded file is refused and leaves no file;
the refusal names the resource and both sha256s. A failed resource does not stop the others;
`download` then names the ones that failed and exits 1. A file already in `--outdir` that is not
the recorded one is downloaded again.

`--check-updates` says whether each file in `--outdir` is the pinned one, and compares the pin with
what mitoLeaf serves today (forensicgenomics.github.io/mitoLeaf): `the same file`,
or `a different file (sha256 ...)`, which eveHap does not download until a release pins it. When
mitoLeaf cannot be reached, answers with an HTTP error or sends a body that is not the file, it says
it could not check, and why, and exits 1.

**Resources**

| Resource | Source | Description |
|----------|--------|-------------|
| `mitoleaf-tree` | [github.com/forensicgenomics/mitoLeaf](https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/25b60760d4a58e6f13172d4cf1b01c9750104d01/docs/data/tree.json), at commit 25b6076 | Complete phylotree in JSON format (~15MB) |
| `mitoleaf-motifs` | [github.com/forensicgenomics/mitoLeaf](https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/25b60760d4a58e6f13172d4cf1b01c9750104d01/docs/data/hgmotifs.json), at commit 25b6076 | Haplogroup defining mutations |
| `mitoleaf-representatives` | [github.com/forensicgenomics/mitoLeaf](https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/25b60760d4a58e6f13172d4cf1b01c9750104d01/docs/data/mito_representatives.csv), at commit 25b6076 | Representative sequences per haplogroup |

```bash
# Download all resources
evehap download --outdir ./evehap_data/

# Download only phylotree data
evehap download --outdir ./evehap_data/ --category phylotree

# Download the mitoLeaf tree only
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree

# Check the files are the pinned ones, and whether upstream serves different ones
evehap download --outdir ./evehap_data/ --check-updates

# Download everything again, replacing the files
evehap download --outdir ./evehap_data/ --force

# List the resources
evehap download --outdir ./evehap_data/ --list
```

### info

Show an input file's format, sample count, coverage, depth and differences from rCRS. Given a
tree file, it shows the tree's haplogroup and poly counts and its root; `--root rcrs` or
`--root rsrs` states the root of a PhyloTree XML tree whose root cannot be inferred.

```bash
evehap info sample.bam
```

### damage

Estimate ancient DNA damage from a BAM or CRAM file aligned to rCRS.

```bash
evehap damage [OPTIONS] BAM_FILE

Options:
  --library-type [double-stranded|single-stranded]
                                  Library the rates are reported for. double-stranded: C->T at the
                                  5' end, G->A at the 3' end; single-stranded: C->T at both ends
                                  [default: double-stranded]
  --output-format [text|json]     json also gives both library models, the library fit and the
                                  classify options it suggests  [default: text]
  --help                          Show this message and exit.
```

`damage` counts C to T changes at the 5' end of reads and, at the 3' end, G to A changes
(double-stranded library) or C to T changes (single-stranded library). It subtracts the rate
inside reads, the background of true variants and errors. For each of the first five positions
from each end it prints the rate, a 95% interval and the counts, then a verdict:

- `damage patterns suggest ANCIENT DNA`: the excess at either end is above 3% with 95% confidence.
- `no terminal damage detected`: it is below 3% at every end with at least 50 bases measured. A UDG-treated ancient library shows none either.
- `too few reads, or rates too uncertain, to decide`: otherwise.

It also says which library type the damage fits, from the changes only one type makes, or
"cannot tell"; this never changes `--library-type`. `--output-format json` gives both library
models and the `classify` options `damage` suggests. `damage` exits 1 if nothing could be
measured.

### version

Show the version, the package directory, the bundled trees and references with their sizes, the
source of each bundled data file (the full notices are in `evehap/data/NOTICE`), the
downloadable resources, and example commands.

```
$ evehap version
eveHap v<version>
Package directory: /path/to/evehap

Bundled resources (offline-ready):

  Phylotrees:
    ✓ --tree-type rsrs  (tree-rsrs.xml, 1837.7 KB)
    ✓ --tree-type rcrs  (tree-rcrs.xml, 2369.2 KB)

  References:
    ✓ rCRS.fasta  (the rCRS every input is read against, 16.7 KB)
    ✓ RSRS.fasta  (/path/to/evehap/data/reference/RSRS.fasta, 16.7 KB)

  Sources (full notices: evehap/data/NOTICE):
    Source: phylotree/tree-rcrs.xml  https://github.com/genepi/phylotree-fu-rcrs/blob/75fde97.../src/tree.xml  (commit 75fde97; MIT)
    ...

Downloadable resources:
    rsrs: Reconstructed Sapiens Reference Sequence
    rcrs: Revised Cambridge Reference Sequence
    mitoleaf-tree: Complete phylotree (JSON format, ~15MB)
    mitoleaf-motifs: Haplogroup defining mutations
    mitoleaf-representatives: Representative sequences per haplogroup

Example usage:
  ...
```

## Agent skill

eveHap ships a skill for Claude Code and other agents ([evehap/skill/](evehap/skill/)):
which command answers which question, every option with its default, how to read the
output and its warning codes, examples and caveats, and the Python API. Its examples run
in the test suite, and a test fails when a command or option is missing from it.

```bash
evehap install-skill          # into ~/.claude/skills/evehap
evehap install-skill --force  # after upgrading eveHap
```

## Python API

The command line loads the tree, its weights and the reference, then classifies each input. This
code does the same for one BAM file with the bundled rCRS tree:

```python
from pathlib import Path

import pysam

import evehap
from evehap import Classifier, Phylotree
from evehap.adapters.bam import BAMAdapter

data = Path(evehap.__file__).parent / "data"
tree_file = data / "phylotree" / "tree-rcrs.xml"
weights_file = data / "phylotree" / "weights-rcrs.txt"
reference_file = data / "reference" / "rCRS.fasta"

# Load the tree with its own weights, as the command line does
phylotree = Phylotree.load(str(tree_file), str(weights_file))
with pysam.FastaFile(str(reference_file)) as fasta:
    reference = fasta.fetch(fasta.references[0])

# Read the BAM file into a profile of the bases seen at each position
profile = BAMAdapter(reference_path=str(reference_file)).extract_profile("sample.bam")

# Classify
classifier = Classifier(phylotree, reference=reference, weights_path=str(weights_file))
result = classifier.classify(profile)

print(f"Haplogroup: {result.haplogroup}")
print(f"Score: {result.confidence:.3f}")  # not a probability
print(f"Quality: {result.quality}")
```

For the RSRS tree use `tree-rsrs.xml` and `weights-rsrs.txt`. A bundled tree loaded without a
weights file gets its own. Any other XML tree is unweighted unless you pass its weights file, and
says so with an `UnweightedTreeWarning` (`evehap classify --tree` uses the weights of the
`--tree-type`); a mitoLeaf JSON tree has no weights. Scoring with another tree's weights file, or
a classifier without `reference`, gives results that differ from `evehap classify`. The other
adapters (`VCFAdapter`, `FASTAAdapter`, `HSDAdapter`, `MicroarrayAdapter`) are in
`evehap.adapters`.

## Supported Input Formats

| Format | Extensions | Description |
|--------|-----------|-------------|
| BAM/CRAM | `.bam`, `.cram` | Aligned sequencing reads |
| VCF | `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf` | Variant call format |
| FASTA | `.fasta`, `.fa`, `.fna`, `.fas`, `.fsa`, each also gzipped or bgzipped (`.fasta.gz`, `.fa.gz`, ...) | Consensus sequences |
| HSD | `.hsd` | Haplogrep polymorphism format |
| Microarray | `.txt`, `.csv` | 23andMe, AncestryDNA raw data |

eveHap reads a `.txt` or `.csv` file, or one with another extension, to tell its format: an HSD,
FASTA or VCF saved as `.txt` is read as such, and a file that is none of these is refused. A SAM
file is refused with the commands that convert it to an indexed BAM. A FASTA compressed with gzip
or bgzip is read as the plain file is, with the same calls, rows and warnings; one named `.gz` or
with another extension is told by its decompressed content.

A consumer-array export may be tab- or comma-separated, with the mtDNA chromosome named `MT`, `M`,
`chrM`, `chrMT` or `26` (AncestryDNA's number for mtDNA). Every probe is used, `i*` ids included,
except indel probes (genotype `I` or `D`). Its positions are placed on rCRS by the coordinate
table most of its bases fit: rCRS, the Yoruba sequence (hg18 and hg19 chrM) that older 23andMe
exports use, or the old 23andMe build-36 shift. When rows are skipped or half-called, stderr
reports the rows read, used and skipped (by reason). When the positions fit another table, match
rCRS poorly, or are too few to tell, it reports the share of bases that match rCRS under each
table.

In an HSD file, a line starting with `#` is a comment and is skipped, so a sample whose id
starts with `#` is not read.

## Classification Methods

### Scoring and back-off

Each haplogroup is scored by the Kulczynski measure, as in Haplogrep 3: the mean of two weighted
shares, the share of the haplogroup's expected mutations the sample shows and the share of the
sample's mutations the haplogroup expects. Each mutation is weighted by the tree's weights file
(rare mutations weigh more). A mitoLeaf tree has no weights file, so there every mutation weighs
the same.

The best-scoring haplogroup is not always the call. These rules decide what is reported:

- A haplogroup is reported only when a defining site of its own branch was observed. When the
  best-scoring haplogroup's own sites were not observed, or several branches tie, the call backs
  off to the deepest ancestor the data support. The row then carries the warning `BACKED_OFF`, and
  the JSON names the haplogroup it started from in `backed_off_from`.
- In BAM or CRAM input, a haplogroup whose parent's own sites were all unobserved needs two
  observed sites of its own. At low depth, one wrong base on one read would otherwise be enough.
- No haplogroup is reported below an ancestor whose own observed sites are all against it, when
  one of those sites changes on fewer than 10 branches of the tree. The call backs off above that
  ancestor.
- With fewer than 20 informative tree positions observed, the row is `NA` with `TOO_FEW_SITES`.
  With no supported ancestor, it is `NA` with `NO_SUPPORTED_NODE`.
- The root (mt-MRCA on the rCRS tree, mtMRCA on the RSRS tree) is reported only when each branch
  just below it (L0, L1'2'3'4'5'6) has two sites observed in the root's state and none in its own.
  Only the sites the branch's descendants keep count: 182, 146, 11914, 263 and 12720 do not, since
  many descendants carry them back in the root's state. A back-off that reaches an unconfirmed
  root gives `NA` with `NO_SUPPORTED_NODE`, and the JSON names the root in `backed_off_to`.
- A confirmed root that differs from the sample at more than 33 sites per whole genome shown is
  `NA` with `ROOT_TOO_DISTANT`: the sample is an outgroup-like sequence. 33 is the most that any
  branch of either tree changes (31 on the rCRS tree, 33 on the RSRS tree). The limit scales
  with the share of the genome shown, to the nearest whole site: 33 for a full sequence, 17 for
  one with half its positions called.
- A BAM or CRAM sample refused as too distant also carries `DAMAGE_SUSPECTED` when the run did not
  use `--damage-filter` and at least 80% of its differences from the root are C>T or G>A, the
  changes ancient-DNA damage makes. Unfiltered damage can push a true root sample over the limit;
  rerun it with `--damage-filter`.
- A root shown at only some of those kept sites is at most "medium", with the warning
  `ROOT_PARTLY_SHOWN`.
- A call whose own branch is supported only at hotspots (sites the tree changes on 20 or more
  branches, such as 16311C, 16189C, or H1's 3010A on the rCRS tree) is at most "medium" too. One
  wrong base at such a site moves the call to a twig that scores near 1.

`--method traversal` was removed in 1.0.0: it returned wrong haplogroups on error-free data.

## Expected accuracy

### Simulation

These figures come from simulated inputs, not real samples. For each tree, 400 nodes were chosen
across the tree, and each sample was built from a node's haplotype. A cell (one condition, depth
and read length) holds 800 samples, 400 per tree. The full table is
`tests/truth/simulation/results/table.txt`; `python -m tests.truth.simulation --workers 20`
reruns it (about 50 minutes on 20 workers). Each call is one of:

- **Exact**: the node itself.
- **Less specific**: an ancestor of the node. Right, but not as deep as the truth.
- **Wrong**: neither the node nor an ancestor.
- **NA**: no haplogroup called.

**BAM input by depth** (150- and 50-base reads, the seven conditions of the next table mixed; 11,200 samples per depth)

| Mean depth | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| 0.1x | 8.2% | 71.6% | 0.46% | 19.7% |
| 0.5x | 44.1% | 55.2% | 0.49% | 0.2% |
| 1x | 68.5% | 31.2% | 0.26% | 0.1% |
| 2x | 88.7% | 11.1% | 0.17% | 0.1% |
| 5x | 98.9% | 1.1% | 0.04% | 0.0% |

**BAM input by condition** (all five depths, 0.1x to 5x; 8,000 samples per row)

| Reads | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| No errors, no damage | 63.3% | 33.4% | 0.00% | 3.4% |
| 0.5% sequencing error | 62.7% | 33.3% | 0.26% | 3.7% |
| 2% sequencing error | 60.4% | 34.7% | 0.89% | 4.1% |
| Damage 10% at the first base, no filter | 63.3% | 32.8% | 0.31% | 3.6% |
| The same, with `--damage-filter` | 60.0% | 34.9% | 0.00% | 5.1% |
| Damage 30% at the first base, no filter | 62.3% | 33.8% | 0.51% | 3.4% |
| The same, with `--damage-filter` | 59.6% | 35.3% | 0.03% | 5.0% |

Damage falls by a factor of 0.7 for each base inward. If you suspect damage, use
`--damage-filter`: it gives up some exact calls for far fewer wrong ones.

**BAM input at 10x and 20x** (50-base reads; 1,600 samples per row, 800 at 10x and 800 at 20x,
except the mixtures, 800 at 20x)

| Reads | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| No errors, no damage, at 10x and 20x | 100.0% | 0.0% | 0.00% | 0.0% |
| Damage 30% at the first base, at 10x and 20x, no filter | 99.1% | 0.9% | 0.00% | 0.0% |
| The same, with `--damage-filter` | 99.9% | 0.1% | 0.00% | 0.0% |
| Long-tail damage, at 10x and 20x, no filter | 97.4% | 2.6% | 0.00% | 0.0% |
| The same, with `--damage-filter` | 100.0% | 0.0% | 0.00% | 0.0% |
| 15% of the reads from a sister haplogroup, at 20x, no filter | 50.9% | 48.9% | 0.00% | 0.2% |
| The same, with `--damage-filter` | 81.8% | 18.2% | 0.00% | 0.0% |

Long-tail damage is that of libraries without UDG treatment: 30% at the first base, falling by a
factor of 0.78 for each base inward, and never under 1% inside the read. At these depths three
damaged reads in twenty can put a C or G site under 90%, and without the filter the site is left
unscored and the call backs off. The filter leaves such minority bases out (Ancient DNA damage
filtering). A separate run of the same filter cells at commit `c945ea4`, before this rule, when
the filter was the read-end mask only, left 19 of the 1,600 long-tail samples less specific
(1.2%), and 380 of the 800 mixtures. The mixtures are a guard: a true minor haplotype whose C/T or
G/A differences the filter reads as damage. The call stays on the major haplotype, none is wrong,
and more are exact, because the minority no longer leaves those sites unscored.

**Other inputs** (800 samples per cell; the whole genome unless said)

| Input | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| FASTA, VCF, HSD, or BAM at 30x, complete and exact | 100% | 0% | 0% | 0% |
| One to three sites changed (5,600 samples) | 98.9% | 0.9% | 0.18% | 0.0% |
| 50% of positions shown, at random | 71.6% | 28.4% | 0.00% | 0.0% |
| 10% of positions shown | 20.9% | 76.4% | 0.12% | 2.6% |
| 2% of positions shown | 2.6% | 43.2% | 0.12% | 54.0% |
| Coding region only | 84.2% | 15.8% | 0.00% | 0.0% |
| Consumer array positions only | 74.5% | 25.5% | 0.00% | 0.0% |
| HVS-I and HVS-II | 51.9% | 47.9% | 0.00% | 0.2% |
| HVS-I only | 31.0% | 68.6% | 0.00% | 0.4% |

What the tables show:

- At 1x, about two calls in three are exact (68.5%) and about one in 400 is wrong (29 of
  11,200). Most of the rest are an ancestor of the right haplogroup, marked `BACKED_OFF`. At 2x,
  88.7% are exact and 0.17% wrong. 3x was not simulated; expect a figure between the 2x and 5x
  rows (88.7% and 98.9% exact).
- At 0.1x most calls are an ancestor or `NA`. Do not use a 0.1x call for anything finer than a
  major clade.
- With half the positions shown, 71.6% of calls are exact and none is wrong; with a tenth, 20.9%
  are exact and 76.4% an ancestor; with 2%, more than half are `NA`. Below 50% coverage the score
  is also scaled down and the row warns `LOW_COVERAGE`. Data that covers only the control region
  (HVS-I, HVS-II) or the positions of a consumer array gives an exact call for 31% to 75% of
  samples.
- Less data gives more ancestor calls, not more wrong ones. An ancestor call's `quality` is at
  most `medium`.
- With 10% or more of the genome shown and no changed sites, wrong calls are 0.12% or fewer
  (about 1 in 800); with one to three sites changed, 0.18%.

The simulations assume that the tree is right, that the sample sits on a node of the tree, and
that errors are independent. Real samples have private variants, contamination, heteroplasmy
and alignment errors, and will do worse. The figures were measured with the 1.0.0 scoring
rules.

### Real data

These figures measure agreement, not accuracy: no public data set gives true mtDNA
haplogroups. Each run compares eveHap's call with another call on the same sample: Haplogrep
3.3.2's, given eveHap's bundled trees and weights (byte-identical files); eveHap's own call from
a finished sequence; or the haplogroup the Allen Ancient DNA Resource (AADR) lists. Where the two
agree, both may be wrong; where they differ, either may be.

eveHap ran at commit `b9cabb9` (1.0.0.dev0) on 2026-12-08; the AADR `--damage-filter` rows were
re-run at `cf626c1` on 2026-12-09, after the change of TASKS.md I14. Each data set's README in
`validation/results/` gives its sources, URLs, checksums and commands, and its JSON files hold
every sample's call. `validation/results/rerun.sh` reruns eveHap on all four data sets from the
intermediate files each data set's `run.sh` makes.

Each cell gives the count, the share of n, and its 95% Wilson interval. "Less specific" means
eveHap calls an ancestor of the other call, "more specific" a descendant, "other lineage"
neither. For AADR, n leaves out the individuals whose AADR haplogroup the tree does not hold (3
of 100 on rcrs, 7 on rsrs).

| Data set | eveHap input | Tree | Compared with | n | Exact | Less specific | More specific | Other lineage | No call | Results |
|---|---|---|---|---|---|---|---|---|---|---|
| 1000 Genomes phase 3 | FASTA | rcrs | Haplogrep 3, same FASTA | 2534 | 2357 (93.0%, 92.0–93.9) | 175 (6.9%, 6.0–8.0) | 1 (0.0%, 0.0–0.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0%, 0.0–0.2) | `1kg-phase3/fasta.rcrs.json` |
| 1000 Genomes phase 3 | VCF | rcrs | Haplogrep 3, same VCF | 2534 | 2349 (92.7%, 91.6–93.6) | 183 (7.2%, 6.3–8.3) | 1 (0.0%, 0.0–0.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0%, 0.0–0.2) | `1kg-phase3/vcf.rcrs.json` |
| 1000 Genomes phase 3 | FASTA | rsrs | Haplogrep 3, same FASTA | 2534 | 2323 (91.7%, 90.5–92.7) | 165 (6.5%, 5.6–7.5) | 38 (1.5%, 1.1–2.1) | 8 (0.3%, 0.2–0.6) | 0 (0.0%, 0.0–0.2) | `1kg-phase3/fasta.rsrs.json` |
| 1000 Genomes 30x (NYGC) | BAM | rcrs | Haplogrep 3, phase 3 FASTA | 500 | 452 (90.4%, 87.5–92.7) | 32 (6.4%, 4.6–8.9) | 15 (3.0%, 1.8–4.9) | 1 (0.2%, 0.0–1.1) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rcrs.vs-haplogrep3-fasta.json` |
| 1000 Genomes 30x (NYGC) | BAM | rsrs | Haplogrep 3, phase 3 FASTA | 500 | 445 (89.0%, 86.0–91.5) | 35 (7.0%, 5.1–9.6) | 19 (3.8%, 2.4–5.9) | 1 (0.2%, 0.0–1.1) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rsrs.vs-haplogrep3-fasta.json` |
| 1000 Genomes 30x (NYGC) | BAM | rcrs | eveHap, phase 3 FASTA | 500 | 477 (95.4%, 93.2–96.9) | 1 (0.2%, 0.0–1.1) | 22 (4.4%, 2.9–6.6) | 0 (0.0%, 0.0–0.8) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rcrs.vs-evehap-fasta.json` |
| 1000 Genomes 30x (NYGC) | BAM | rsrs | eveHap, phase 3 FASTA | 500 | 477 (95.4%, 93.2–96.9) | 2 (0.4%, 0.1–1.4) | 21 (4.2%, 2.8–6.3) | 0 (0.0%, 0.0–0.8) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rsrs.vs-evehap-fasta.json` |
| HGDP high coverage | BAM | rcrs | Haplogrep 3, VCF from the same reads | 828 | 761 (91.9%, 89.9–93.6) | 42 (5.1%, 3.8–6.8) | 23 (2.8%, 1.9–4.1) | 2 (0.2%, 0.1–0.9) | 0 (0.0%, 0.0–0.5) | `hgdp/bam.rcrs.vs-haplogrep3-vcf.json` |
| HGDP high coverage | BAM | rcrs | Haplogrep 3, consensus FASTA from the same reads | 828 | 761 (91.9%, 89.9–93.6) | 42 (5.1%, 3.8–6.8) | 23 (2.8%, 1.9–4.1) | 2 (0.2%, 0.1–0.9) | 0 (0.0%, 0.0–0.5) | `hgdp/bam.rcrs.vs-haplogrep3-fasta.json` |
| HGDP high coverage | BAM | rsrs | Haplogrep 3, consensus FASTA from the same reads | 828 | 740 (89.4%, 87.1–91.3) | 49 (5.9%, 4.5–7.7) | 37 (4.5%, 3.3–6.1) | 2 (0.2%, 0.1–0.9) | 0 (0.0%, 0.0–0.5) | `hgdp/bam.rsrs.vs-haplogrep3-fasta.json` |
| AADR, 100 ancient | BAM, all libraries | rcrs | AADR's listed haplogroup | 97 | 58 (59.8%, 49.8–69.0) | 22 (22.7%, 15.5–32.0) | 10 (10.3%, 5.7–17.9) | 4 (4.1%, 1.6–10.1) | 3 (3.1%, 1.1–8.7) | `aadr/bam.rcrs.json` |
| AADR, 100 ancient | BAM, all libraries | rsrs | AADR's listed haplogroup | 93 | 54 (58.1%, 47.9–67.6) | 22 (23.7%, 16.2–33.2) | 10 (10.8%, 5.9–18.7) | 4 (4.3%, 1.7–10.5) | 3 (3.2%, 1.1–9.1) | `aadr/bam.rsrs.json` |
| AADR, 100 ancient | BAM, double-stranded and other, `--damage-filter` | rcrs | AADR's listed haplogroup | 71 | 41 (57.7%, 46.2–68.5) | 15 (21.1%, 13.2–32.0) | 9 (12.7%, 6.8–22.4) | 3 (4.2%, 1.4–11.7) | 3 (4.2%, 1.4–11.7) | `aadr/bam.rcrs.damage-filter.ds.json` |
| AADR, 100 ancient | BAM, single-stranded, `--damage-filter` | rcrs | AADR's listed haplogroup | 26 | 22 (84.6%, 66.5–93.8) | 3 (11.5%, 4.0–29.0) | 1 (3.8%, 0.7–18.9) | 0 (0.0%, 0.0–12.9) | 0 (0.0%, 0.0–12.9) | `aadr/bam.rcrs.damage-filter.ss.json` |
| AADR, 100 ancient | BAM, double-stranded and other, `--damage-filter` | rsrs | AADR's listed haplogroup | 69 | 39 (56.5%, 44.8–67.6) | 15 (21.7%, 13.6–32.8) | 9 (13.0%, 7.0–23.0) | 3 (4.3%, 1.5–12.0) | 3 (4.3%, 1.5–12.0) | `aadr/bam.rsrs.damage-filter.ds.json` |
| AADR, 100 ancient | BAM, single-stranded, `--damage-filter` | rsrs | AADR's listed haplogroup | 24 | 20 (83.3%, 64.1–93.3) | 3 (12.5%, 4.3–31.0) | 1 (4.2%, 0.7–20.2) | 0 (0.0%, 0.0–13.8) | 0 (0.0%, 0.0–13.8) | `aadr/bam.rsrs.damage-filter.ss.json` |

What the runs show:

- Finished sequences (1000 Genomes phase 3, n=2534): eveHap and Haplogrep 3 agree on 93.0% of
  FASTA calls on rcrs. Where they differ, eveHap is almost always less specific, and every such
  rcrs row carries `BACKED_OFF`, `HOTSPOT_VARIANT` or both. Other lineages: 1 of 2534 on rcrs, 8
  on rsrs.
- VCF and FASTA of the same people: eveHap's calls from the VCF and from the FASTA differ for 7
  of 2534 people on rcrs (9 on rsrs), listed in `validation/results/1kg-phase3/vcf-vs-fasta.tsv`.
  6 of the 7 VCF calls on rcrs are less specific (`T2` for `T2b`, 3 people) and one is more
  specific (`M39b1` for `M39'70`). Haplogrep 3's differ for 5.
- The VCF on the rsrs tree is left out because it is not a valid comparison. Given this
  rCRS-based VCF with the RSRS tree, Haplogrep 3 calls `mtMRCA` for 836 of 2534 people and
  agrees with its own FASTA call for 1454. That measures Haplogrep 3's input handling, not
  eveHap: eveHap's VCF and FASTA calls on rsrs agree for 2525. The scored file,
  `1kg-phase3/vcf.rsrs.json`, is kept as a record.
- 30x reads (NYGC, n=500): from reads, eveHap gives the call it gives from the finished
  sequence for 95.4% of people, and a less specific one for 1 of 500 (rcrs). The curated FASTA
  has no insertions and writes deletions as gaps, so it may lack mutations the reads show; 22
  calls from reads are more specific. Against Haplogrep 3, the BAM calls disagree as the FASTA
  calls do. 280 of 500 rows warn `HETEROPLASMY`: at chrM depths in the thousands, sites where
  one base has less than 90% of the reads are reported and not scored.
- HGDP reads (n=828): 91.9% agree with Haplogrep 3 on rcrs, and 0.2% are another lineage.
  eveHap is more specific where it reads indels that the bcftools calls drop (`R0a+60.1T` for
  `R0a`). 458 of 828 rows warn `HETEROPLASMY`.
- Ancient DNA (AADR, 100 individuals): about 60% agree with AADR, with wide intervals, and
  AADR's haplogroups are published or automatic calls, not truth. The individuals are grouped by
  the library types AADR lists for them (AADR's names: ss single-stranded, ds double-stranded,
  half and minus for partial or no UDG treatment): individuals listed with an ss library, else
  with a ds.minus one, else ds.half, else other (22 individuals with no library type listed, or
  another type; the table's "double-stranded and other" rows hold them with ds.half and
  ds.minus). Some individuals have both kinds: 4 of the 26 ds.minus individuals also have
  half-UDG libraries, and 3 of the 26 ss individuals also have ds.half ones.

  On rcrs without the filter, exact calls are 22 of 26 ss, 13 of 26 ds.half and 10 of 25
  ds.minus (intervals in `validation/results/aadr/README.md`). The gap does not show that damage
  spoils the calls: it follows how much mtDNA the reads hold, and UDG treatment. `LOW_DEPTH` or
  `LOW_COVERAGE` is on 5 of 26 ss rows, 16 of 26 ds.half and 15 of 26 ds.minus. Among the rows
  with neither warning, exact calls are 19 of 21 ss, 7 of 10 ds.half and 4 of 10 ds.minus.
  Every ss individual has a UDG-treated library (AADR's `ss.USER`). The 3 no-calls are all
  ds.minus. With `--damage-filter`, exact calls among the double-stranded and other rows go from
  36 to 41 of 71 on rcrs (39 of 69 on rsrs), and ss is unchanged. On rcrs the filter makes I15556,
  X16, scy193, I11040, UKR171, UKR169 and poz534 exact; Tep001 (AADR K1a) becomes K1a+195, more
  specific, and I12980 (D4j1b, at low depth) D4j. Those `--damage-filter` rows were re-run at
  `cf626c1` (TASKS.md I14); the rest at `b9cabb9`. 49 of the 100 warn `LOW_DEPTH`; some slices
  hold only a few kilobytes of mtDNA reads. Other lineages: 4 of 97 on rcrs, 4 of 93 on rsrs.

  What the filter cannot fix (`docs/validation/i14-aadr-ds-diagnosis.md`):
  - X05 (AADR T2a1b1a1, called T2a1b1): no read covers 9117, the only site of the branch above
    T2a1b1a1. A haplogroup whose parent's own sites are all unobserved needs two observed sites
    of its own (Scoring and back-off), and T2a1b1a1 has one, 12741T, read in 10 of 10 reads. That
    is a coverage gap, not damage.
  - I11542 (J2b1a2a, called J2b1a): no read covers any site below the call.
  - I2051 (H6a1a, called T2), JK2067 (K1a4a1b, called H1+152) and Falkenstein (U5a2c, called
    U5b2): the reads are one lineage, and not AADR's. They disagree with AADR's label or the
    record of which sample the reads are; damaged reads show they are not a modern contaminant.
    So the "other lineage" count above measures those disagreements, not contamination.
  - UKR171, UKR169 and UKR006 have no library type in AADR, so they are in the "double-stranded
    and other" rows and read with the double-stranded filter. `evehap damage` fits all three as
    single-stranded.

## Thresholds

These tables list every threshold eveHap keeps as a module-level or class constant: those
that change a call, a quality label or a warning, and those that decide how an input or a tree
is read. Most are not options. The values come from simulations and measurements on the bundled
trees, not from real samples. How numbers are printed, exit codes, and `evehap download`'s
timeouts and size limits are left out.

`tests/test_readme_thresholds.py` checks each value against the program, and fails on a new
constant until it is listed here or named there as not a threshold. It does not see values
written inline in the code or given as a function's default (such as the BAM reader's mapping
quality of 20), so this list may miss one of those.

**Reading reads (BAM/CRAM)**

| Value | Meaning | Option |
|---|---|---|
| 1 read | Reads needed to call a BAM/CRAM position | `--min-depth` |
| 0.9 | Share of reads the commonest base needs in a BAM/CRAM (`--min-major-fraction`); below it the site is not called and not scored (heteroplasmic or unresolved, by the rows below). Below 1.0, one discordant read is also tolerated from 4 reads up. For VCF the allele fraction is fixed at 0.9, with no option | `--min-major-fraction` (BAM/CRAM only) |
| 10% | A minor allele at this share or more is heteroplasmic (`HETEROPLASMY`) | none |
| 10 reads and 3 reads | A read site counts as heteroplasmic (`HETEROPLASMY`, `mixed_sites`) only when at least 10 reads deep with at least 3 reads of the minor allele; a shallower mixed site is left out as `unresolved_mixed_sites` | none |
| fewer than 10 reads | A position read by fewer is counted in `low_depth_positions` | none |
| Q20 | Lowest base quality and mapping quality counted in a BAM, by `evehap classify` and `evehap damage` alike | none |
| 15% and 2 reads | Read share a minor allele needs to be read as an insertion or deletion in a BAM, and the reads that must carry it (1 read when depth is 2 or less) | none |
| 5 bases | Aligned bases a read needs past an indel region on each side to count there | none |
| 10 positions | Indel regions this close or closer are read as one while the joined region is no wider than 30 bases; wider, they are read apart, unless they overlap or lie fewer than 5 positions apart (next row) | none |
| 30 and 60 bases | Widest indel region read: 30 bases, or 60 where regions overlap or lie fewer than 5 positions apart. A read too short to span a region says nothing there | none |
| 6 indels | Most indels a region's sequence is spelled with | none |
| 4 bases | Longest repeat unit an insertion is placed in (shifted to its 3'-most copy) | none |
| 3 mismatches | Within an indel region, two sequences of one length that differ at no more positions are compared base to base, not aligned | none |
| 3 bases | Bases from each read end that `--damage-filter` ignores when they show the damage base | none |
| Over 25% of the positions shown, once 200 or more are shown | Reads whose called bases differ from rCRS this much are refused as aligned to another sequence of rCRS's length, such as a reference rotated to start elsewhere | none |
| 10 to 16,568 bases | A BAM or CRAM contig this many bases longer than rCRS is read as CircularMapper's elongated rCRS; one only a few bases longer is another sequence, such as hg19's 16,571-bp chrM, and is refused | none |

**Reading a FASTA record**

| Value | Meaning |
|---|---|
| match 2, mismatch -1, gap -10, extension -0.5 | Alignment scores against rCRS, for FASTA records and for reads across an indel region |
| 100 differences | A record exactly as long as rCRS that differs from it at 100 positions or fewer (an N or another ambiguity code is not a difference), and whose exact 20-base matches to rCRS all lie at their own positions (no insertion and deletion shift the bases between them), is read position by position, without aligning it |
| 16,519 bases or more | A record this long (rCRS's 16,569 less 50) is a complete genome, aligned end to end, however long. A shorter one is a fragment: the positions beyond its ends are not observed |
| 40 bases, 8 matching | A fragment's positions are not read from each end up to its first 40 aligned bases in a row without a gap, the first 8 of them matching rCRS (`FRAGMENT_ENDS_ONLY` when nothing is left) |
| under 50% of the genome | When every record of a file is this short, stderr says they look like fragments of one sample; each is still classified alone |
| 3 bases from an indel | Tree states this close to one of the tree's indels are read with it, so a sequence is read in the tree's notation |
| 20 bases, 10 anchors | A record is turned (`REVERSE_COMPLEMENTED`) or read around the origin (`ROTATED`) when 10 or more 20-base stretches match rCRS exactly; anchors agree when within 50 bases of the most common start |
| 50 bases, 0.5 per base | With fewer anchors, a record of 50 or more A, C, G and T bases must score 0.5 per base in its best local alignment on one strand, or it is refused as not human mtDNA; a shorter one is read as given |
| 2,000 bases; 2 and 3 genomes | A record with fewer anchors is refused without that check when it has more than 2,000 bases in stretches long enough to hold an anchor, more than 2 genomes (33,138) of bases other than N, or is longer than 3 genomes (49,707) without its end Ns |
| 10,000,000 bases | Longest record read; a longer one fails |
| 1,000,000 records | Most records read from one FASTA file; a file with more fails, naming the file and the cap |
| 300,000,000 cells | Largest table aligned at once. A record is aligned in pieces cut inside runs of exact 20-base matches to rCRS; a record with a piece larger (its length times the reference bases across from it), such as a genome masked base by base given twice, fails. A genome masked base by base needs at most 276 million; the Ns at the ends of a record too long to align whole are not aligned |

**Reading a VCF or a tree**

| Value | Meaning |
|---|---|
| 1.01 | A record's allele fractions summing to more are not used |
| 0.5% | A `--tree` file must fit rCRS or RSRS as its root: it is refused when more than 0.5% of its substitutions restate the state already present from both |
| 10 substitutions, 20% | Without `--root`, a `--tree` file's root is inferred only when at least 10 of its substitutions fit one root only and at most 20% as many fit only the other; else the tree is refused |
| 300 levels, 100,000 nodes | The deepest and largest mitoLeaf JSON tree read |

**Reading a consumer-array export**

| Value | Meaning | Option |
|---|---|---|
| 20 bases | Single-base calls an export needs before its coordinate table is chosen by fit; with fewer it is read as rCRS, and `ARRAY_COORDINATES_UNKNOWN` is warned if a call lies at 310 or above | none |
| 10 points | How much larger a share of bases another table (Yoruba, or the old shift) must match than rCRS to be chosen | none |
| 80% | Below this share of bases matching rCRS under the chosen table, `ARRAY_REFERENCE_MISMATCH` is warned | none |
| 310 | First position the old 23andMe build-36 shift moves (one of the three tables tried) | none |

**Making a call**

| Value | Meaning |
|---|---|
| 20 sites | Fewest informative tree positions that must be seen; fewer gives `NA` (`TOO_FEW_SITES`) |
| weight 5 | The weight of a mutation the weights file does not list, in the middle of the 1 to 10 range. A tree with no weights file (a mitoLeaf tree, or an XML tree loaded without one in Python) gives every mutation this weight: unweighted |
| 10⁻⁹ | Scores closer than this are tied |
| 1 site | An own-branch site must be observed for a haplogroup to be reported; otherwise the call backs off to an ancestor |
| 1 conflict, 3 supports | One site against a branch is tolerated if at least three sites support it |
| 2 sites | In BAM/CRAM, a haplogroup whose parent's branch has no observed site needs two of its own |
| fewer than 10 branches | A conflict counts against an ancestor only at a site the tree changes on fewer than 10 branches |
| 2 reads | With `--damage-filter`, a C to T or G to A change within 20 bases of a read end needs at least two reads to count as support |
| 2 sites, 95% | To report the root, each branch just below it needs two sites seen in the root's state, among those that at least 95% of its descendants keep |
| 33 differences | The most a sample may differ from the root over the whole genome; scaled by the share of the genome shown. More gives `NA` (`ROOT_TOO_DISTANT`) |
| 80% | If at least 80% of those differences are C to T or G to A, a BAM/CRAM sample refused as too distant also carries `DAMAGE_SUSPECTED` |

**Reporting**

| Value | Meaning |
|---|---|
| score 0.9 and 0.7 | Quality `high` at 0.9 or more, `medium` at 0.7 or more, otherwise `low` (applies to the printed value) |
| 0.899 | Highest score of a call that backed off to an ancestor, a root partly shown, or a call supported only at hotspots: one printed step (0.001) below 0.9, so its quality is at most `medium` |
| 20 branches | A call whose own branch is supported only at sites the tree changes on 20 or more branches (16311C, 16189C) is at most `medium` |
| coverage 50%, 25%, 10% | The score is multiplied by 1.0 at 50% or more, 0.7 at 25% or more, 0.5 at 10% or more, 0.3 below |
| coverage below 50% | `LOW_COVERAGE`, on a row with a call |
| depth below 10x | `LOW_DEPTH`, on a row with a call |
| 3 minor alleles | Measured mixed sites (BAM/CRAM, or VCF with allele fractions) with a base as the minor allele needed before the minor alleles are classified as one haplotype; fewer gives `minor_verdict` `too_few_sites` |
| 3 and 75% of the minor alleles | The minor haplogroup must carry at least this many, and this share, of the minor alleles (and differ from the call) for `minor_verdict` `second_haplotype` |

**`evehap damage`**

| Value | Meaning |
|---|---|
| 3% | Excess over the interior rate that makes the verdict "ancient" (its 95% interval, z = 1.96, must be above 3%); "no damage" needs the interval below it |
| 50 bases | Terminal bases needed for the interval to be narrow enough to decide |
| 10 bases from both ends | Where the interior rate is measured |
| 5 positions | Positions from each read end reported one by one |
| 10,000 reads | Reads sampled per file |
| 3% and 10 bases | The library fit names a library when its own signal is above 3% and the other's at or below, each from at least 10 bases |

## Reference sequences

eveHap reads every input against rCRS, the Revised Cambridge Reference Sequence (GenBank
NC_012920.1): positions and bases are rCRS's, whichever tree you use. Most BAM, VCF and FASTA
files are aligned to rCRS, and it is bundled as `rCRS.fasta`. RSRS, the Reconstructed Sapiens
Reference Sequence, is the ancestral sequence the `rsrs` tree is rooted at. With
`--tree-type rsrs` you give the same rCRS-aligned files; nothing needs converting. RSRS is
bundled too, as `RSRS.fasta` (Behar et al. 2012, from genepi/phylotree-rsrs-17), for your own
use; `evehap version` prints its path. eveHap does not read it: samples are read against rCRS.
`evehap download` fetches neither: both are bundled.

The genome is circular: position 1 follows 16569. A BAM or CRAM may be aligned to rCRS (a
16,569-bp contig) or to CircularMapper's elongated rCRS (16,569 + N bp: rCRS with its first N bases
appended, N from 10 to 16,568), as it is before CircularMapper's RealignSAMFile step; a CRAM on the
elongated rCRS is decoded with the bundled rCRS and its first N bases. Bases aligned past 16569 are read as positions 1
onwards, each once. An insertion or deletion that may be written on either side of the origin
(16569 and 1 are both G, so `1d` is `16569d`) is read from the reads aligned past 16569 only. Reads
clipped at either end of the contig cannot tell it: an insertion there (after 16569 or 1 to 4) is
left unknown, while a deletion there is read as rCRS (the clipped reads show a G at both 16569 and
1). A read wholly in the
repeated first N bases has two equal hits, and the aligner
gives it mapping quality 0; it is read when bwa's tags (`XA`, or `XT:A:R` with `X0:i:2`) show that its
only other hit is its own copy. Only bwa's tags are understood: aligned by minimap2 or another aligner
to the elongated rCRS, positions 1 to N stay unread. A contig of any other length is
refused, as is one whose `M5` is not that of rCRS (or of the elongated rCRS).

`--reference` (on `classify` and `info`) is deprecated and will be removed in 2.0: it changes
nothing, and a run that gives it prints a warning (under `-q` too). Until then it takes a FASTA
that holds the rCRS, in either case:

- alone, under any name;
- among other sequences, as a whole-genome FASTA holds it (GRCh38's `chrM`, b37's `MT`). Of
  several sequences, the one under an mtDNA name (`chrM`, `MT`, `chrMT`, `M`, `NC_012920.1`,
  `rCRS`) is taken, else the only one that is the rCRS; two copies under other names are
  refused as ambiguous. Only sequences of an rCRS length are read, never a chromosome;
- elongated as CircularMapper writes it: the rCRS followed by its own first N bases (N from 1
  to 16,568, commonly 500).

Any other FASTA exits 2, saying what was looked for. A FASTA that cannot be read exits 3; one
compressed with gzip must be compressed with bgzip instead. Nothing is read from the file once it
is shown to hold the rCRS: every input is read against the bundled rCRS, and a CRAM is decoded
with the bundled rCRS under the CRAM's own contig name, so `--reference` changes no call. That
decodes a CRAM written against a whole-genome FASTA too, even when its mtDNA reads share a slice
with another contig's. In the provenance, `reference` names the file as given, `reference_sequence`
the rCRS sequence found in it, and `reference_md5` the rCRS every input was read against (always
the bundled rCRS's, `c68f52674c9fb33aef52dcf399755519`); the file itself is not hashed.

## Phylogenetic trees

| `--tree-type` | Tree | Rooted at | Haplogroups |
|---|---|---|---|
| `rcrs` (default) | PhyloTree 17 Forensic Update (genepi/phylotree-fu-rcrs at commit 75fde97; Dür et al. 2021), bundled | rCRS | 6,380 |
| `rsrs` | PhyloTree Build 17, RSRS version (van Oven and Kayser 2009; Behar et al. 2012), bundled | RSRS | 5,435 |
| `mitoleaf`, with `--tree mitoleaf_tree.json` | The mitoLeaf JSON tree, downloaded with `evehap download`, pinned to mitoLeaf commit 25b6076 (2026-08-19) and checked by sha256; scored without weights | | 6,409 |

The bundled trees and weights are the files Haplogrep 3 uses, taken unchanged from the Institute
of Genetic Epidemiology's repositories; `evehap/data/NOTICE` gives each file's source URL,
commit, checksum and licence. The `rcrs` tree is the Forensic Update, not PhyloTree Build 17
itself.

**Names in the output.** Most names are published haplogroups (`H1`, `U5b1b1a`). The trees also
carry a few kinds of name that are not:

- `*`, as in `H1*1` or `H2a*` (945 names in the `rcrs` tree): a cluster that the Forensic Update
  defines from individual sequences, not a lineage with a published name. The `rsrs` tree has none.
- `+`, as in `H2+152+16311` or `H1+16189`: a branch named for its parent plus the sites after the
  `+`, which are the branch's defining differences (271 names in `rcrs`, 253 in `rsrs`).
- `+@`, as in `V+@16298`: the same kind of branch, named by one site; 34 names in the `rcrs`
  tree, most of them defined only by a back mutation.
- `!`: a back mutation, a site that changes back to an earlier state, as `198C!` in
  `L1c1a+198C!`. It appears in site lists, and in 154 names in the `rsrs` tree.

A call can be one of these names: each is a node of the tree like any other.

**Citing the trees**

- van Oven M, Kayser M. Updated comprehensive phylogenetic tree of global human mitochondrial DNA
  variation. Hum Mutat 2009;30(2):E386-E394. doi:10.1002/humu.20921.
- Dür A, Huber N, Parson W. Fine-tuning phylogenetic alignment and haplogrouping of mtDNA
  sequences. Int J Mol Sci 2021;22(11):5747. doi:10.3390/ijms22115747 (the `rcrs` tree).
- Behar DM, van Oven M, Rosset S, et al. A "Copernican" reassessment of the human mitochondrial
  DNA tree from its root. Am J Hum Genet 2012;90(4):675-684. doi:10.1016/j.ajhg.2012.03.002 (the
  `rsrs` tree).
- Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3. Nucleic Acids Res
  2023;51(W1):W263-W268. doi:10.1093/nar/gkad284.
- The mitoLeaf tree and data: <https://forensicgenomics.github.io/mitoLeaf/>.

## Ancient DNA damage filtering

Ancient DNA is deaminated. In a double-stranded library, C reads as T near the 5' end of a read
and G reads as A near the 3' end; a single-stranded library shows C to T at both ends.
`evehap damage` measures this damage, and `--damage-filter` acts on it.

`--damage-filter` (BAM and CRAM only) ignores a base within 3 bases of a read end when it shows
the damage base: T at the 5' end and A at the 3' end for a double-stranded library, or T at
either end with `--library-type single-stranded`. Soft-clipped bases count as part of the read
when measuring the distance. With the filter on, a change that looks like damage, rests on fewer
than two reads, and lies within 20 bases of a read end does not count as support for a
haplogroup.

The filter also leaves out, at any distance from the read end, a site's minority bases that are
a damage-type change from its majority base: C to T or G to A in the read's own orientation for
a double-stranded library, C to T only for a single-stranded one. In BAM orientation that is a T
read over a C majority or an A over a G majority, on either strand (double-stranded), or a T on a
forward read over a C and an A on a reverse read over a G (single-stranded). Those bases count
neither towards the share the commonest base needs (`--min-major-fraction`) nor towards
`HETEROPLASMY`, and are added to `damage_masked_bases`. They do not count towards `--min-depth`
either: a site left with fewer reads is not called. Libraries without UDG treatment carry
damage 10 to 30 bases into the read and about 1% beyond, so at 10x or more a C or G site can show
three damaged reads in twenty and fall under 90%. The majority base is never left out, so a true
C to T variant that most reads carry keeps its support. A tie leaves out nothing.

Without `--damage-filter` nothing changes: in modern data a 10-20% C/T minor allele can be real
heteroplasmy. With the filter on, a T minority under a C majority or an A minority under a G
majority (single-stranded: a T on forward reads, an A on reverse reads) is read as damage and the
site as its majority base, whatever its share short of a tie: 11 reads of C and 9 of T call C at a
depth of 11 (double-stranded). Such heteroplasmy, a mixture of two people, or contamination then
no longer shows as a mixed site or as `HETEROPLASMY`. The other way round, a C minority under a T
majority or a G under an A, stays a mixed site. Use the filter only on damaged libraries
(`evehap damage`).

## Mixed sites and a second haplotype

Every row lists its mixed sites (JSON `mixed_site_list`: position, alleles, and for reads and
VCF allele fractions, the major and minor allele, their shares and the depth) and says whether
the minor alleles form a haplogroup of their own. A mixture of two people (contamination, or
two samples in one library) shows as many mixed sites whose minor alleles all fall on one
lineage; heteroplasmy usually shows as one or two sites, and damage or sequencing errors as
minor alleles on no lineage.

How it is decided (`evehap/core/minor_haplotype.py`):

1. Only input that measures allele shares is checked: BAM/CRAM, and VCF with `AD` or a known
   caller's `AF`. FASTA, HSD, arrays and a bare VCF genotype say only which alleles are
   present: `minor_verdict` is `not_measured` for them, and for a VCF whose mixed sites are
   all bare genotypes.
2. The minor haplotype is the sample with each mixed site's minor allele in place of its
   major one. Elsewhere a site stands for the minor haplotype only where a second allele could
   have shown and none did: in reads, at 10 or more reads with no read of another base. A site
   with stray reads, or a shallower one, is left unobserved, and so is whether the sample's
   insertions are in it.
3. With 3 or more mixed sites whose minor allele is a base, away from the positions of the
   hotspot polys eveHap leaves out of scoring (16182, 16183, 16519, 523, 524 and 3107 on the
   bundled trees: still listed, never used), the minor haplotype is classified with the same
   tree and rules (`minor_haplogroup`). `minor_support` counts the minor alleles
   that haplogroup carries (its state at the position, or rCRS's where it has none),
   `minor_conflict` those it does not.
4. `minor_verdict` is `second_haplotype` when the minor haplogroup is neither the sample's
   call nor an ancestor of it and carries at least 3, and at least 75%, of the minor alleles;
   else `not_shown`. A minor call at or above the sample's call is no evidence of a second
   person: heteroplasmy that reverts the sample's own sites gives one. A minor call below it
   counts: when two sister lineages are mixed, the mixed sites are left out of scoring, the
   sample's call backs off to their parent, and the sister lies below it. With fewer than 3
   such sites it is `too_few_sites`.

The summary is computed after the call, from a copy of the sample, and never changes the
call, its score or its quality. It is always on: building the list costs nothing measurable,
and the second classification runs only for a sample with 3 or more measured mixed sites.

`second_haplotype` says the minor alleles are consistent with a second haplotype, not that
the sample is contaminated: heteroplasmy that follows a lineage, or a mixture of mother and
child, looks the same. A mixture of two close relatives' lineages (sister haplogroups) differs
at a few sites only, and is often `too_few_sites`. The sample's own call can be the worse for
the mixture: the mixed sites are left out of scoring, so it often backs off to an ancestor.

With `--damage-filter`, a T minority under a C, or an A under a G, is read as damage and
dropped ([Ancient DNA damage filtering](#ancient-dna-damage-filtering)). Most differences
between lineages are such transitions, so a contaminant then loses most of its minor alleles
and is seldom found. `damage_removed_mixed_sites` counts the sites the filter stopped being
mixed; when it is large, run without the filter to see the minor alleles.

Measured on the truth simulation's deep cells (50-base reads at 20x, both trees, 400 nodes
each): `mix15` mixes 15% of reads from a sister node into the sample.

| Cells | Samples | `second_haplotype` | Minor haplogroup when it is |
|---|---|---|---|
| `mix15` (15% sister) | 800 | 343 (43%) | the sister 343 |
| `mix15df` (the same, `--damage-filter`) | 800 | 28 (4%) | the sister 27, other 1 |
| 15% from a distant lineage | 800 | 770 (96%) | the contaminant 511, an ancestor of it on its own side 256, other 3 |
| The same, `--damage-filter` | 800 | 92 (12%) | |
| Unmixed: `clean`, `dmg30`, `dmgtail` at 10x and 20x, with and without `--damage-filter` | 8,000 | 0 | |

Of the 457 `mix15` samples not flagged, 363 had fewer than 3 measured mixed sites: a sister
differs at few sites, and at 20x a 15% allele reaches the 3 reads a mixed site needs only about
60% of the time. In 42 the minor call was an ancestor of the sample's call (their common
ancestor, most often), and 52 carried too few of the minor alleles. Of the 343 flagged, 140
were sisters below a call that backed off to their parent. Damaged samples without the filter show 4 to 278 mixed sites each, but their
minor alleles read as the sample's own haplogroup, carrying none of them. The distant-lineage
cells are not in the committed grid; they draw, for each node, a resolved node sharing at most
three ancestors with it. `python -m tests.truth.simulation.minor_summary --workers 16` writes
this table.

## Output Formats

### TSV (default)

```
input	sample_id	haplogroup	score	quality	coverage	depth	method	tree	warnings	status	error	mixed_sites	unresolved_mixed_sites	low_depth_positions	damage_filtered	damage_masked_bases	call_status	path_sites	path_observed	path_supporting	path_conflicting	branch_sites	branch_observed	branch_supporting	branch_conflicting	tied_nodes	evehap_version	tree_sha256	weights_sha256	reference	reference_sequence	reference_md5	options	minor_haplogroup	minor_support	minor_conflict	minor_verdict	damage_removed_mixed_sites
ERR1341839.chrM.bam	ERR1341839	L3'4'6	0.178	low	0.07731	1.20	kulczynski	rcrs	LOW_COVERAGE;LOW_DEPTH;BACKED_OFF	ok		0	8	1281	false		resolved_to_ancestor	27	2	2	0	2	1	1	0	3	1.1.0	07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be	5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23	rcrs	rCRS	c68f52674c9fb33aef52dcf399755519	format=auto;method=kulczynski;damage_filter=off;library_type=;min_depth=1;min_major_fraction=0.9;include_filtered=off				too_few_sites	
```

This row is `ERR1341839.chrM.bam` from the test fixtures, as are the JSON and text examples.

`input` is the file as given on the command line. A file that cannot be read at all has
one row with an empty `sample_id`, status `error` and the reason in `error`.

`tree` names the tree the row was classified with: `rcrs` or `rsrs` for a bundled tree
(`--tree-type`), or the path of a `--tree` file as given on the command line. Every row has
it, failed rows included. `method` names the scoring method, not the tree.

Every field is one line. A tab or line break in a path, a sample id or an error becomes a space
in TSV and in the text format's `Input:`, `Sample:`, `Tree:` and `Error:` lines; JSON keeps it.

A TSV field that a spreadsheet would run as a formula is written with a `'` before it, so that
it shows as text. That is a field that starts with `=` or `@` (a sample id or path such as
`=1+1`), or one that starts with `+` or `-`, is not a plain number, and holds `(`, `!`, `|`, `=`
or `@` (`+cmd|'/C calc'!A0`). `-1`, `-x` and `+ctrl` are written as they are. JSON and text keep
every field as it is.

Every format prints the same numbers: the score to three decimals, the coverage to five (enough
to tell every number of positions apart), and the mean depth to two, rounded down.

`coverage` (JSON `coverage_fraction`) is the share of the 16,569 rCRS positions for which the
input, as eveHap read it, gives a base or a deletion: for BAM/CRAM the
positions with at least `--min-depth` reads and a called base (a mixed site left out is not
counted); for FASTA the aligned bases that are not N or an ambiguity code; for HSD the
range, plus any listed polymorphism outside it; for an array the probed positions with a
call. A VCF lists variants and never says which positions were sequenced, so its coverage
is empty (JSON `null`); its unlisted positions are still read as the reference when
scoring. How much of the call itself was seen is `path_observed / path_sites` (for a VCF,
counting the positions assumed to be the reference).

`score` is in [0, 1] and is **not a probability**. For a call at a best-scoring haplogroup it
is the weighted Kulczynski similarity between the sample and the haplogroup. For a call backed
off to an ancestor it is the share of the ancestor's own observed branch sites seen as expected,
at most the best haplogroup's score. Either is scaled down below 50% coverage (by 0.7 from 25%,
0.5 from 10%, 0.3 below). The score has not been calibrated against how often calls are right:
it ranks calls, and does not say how likely one is to be correct. JSON also gives it as
`confidence`, its name before 1.0.0.

`quality` is read from the printed score: `high` at 0.9 or more, `medium` at 0.7 or more, `low`
below. A call backed off to an ancestor (`BACKED_OFF`), a root partly shown
(`ROOT_PARTLY_SHOWN`), or a call whose own branch is supported only at hotspot sites has its
score capped at 0.899, so it is at most `medium`. An `NA` row scores 0 and is `low`. Score and
quality never disagree.

An `NA` row carries the warning that says why there is no call, and the input's own warnings
(such as `POOLED_SAMPLES` or `ARRAY_COORDINATES_SHIFTED`); it does not carry `LOW_COVERAGE` or `LOW_DEPTH`.

The columns after `error` (in JSON, keys of the same names) count what the row rests on, then
record what the run was made with. The counts are empty on a failed row. The provenance columns
are filled on every row, so rows merged from several runs keep theirs; in JSON they are an
object under `provenance`. The tree, weights and reference files are hashed once, before any
input is read; a file that cannot be read stops the run with exit code 3.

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
| `tree` | The tree used: `rcrs`, `rsrs`, or the `--tree` path as given. |
| `warnings` | The row's warning codes, separated by `;` (see [Warning codes](#warning-codes)). |
| `status` | `ok` when the sample was classified (an `NA` call included), `error` when it could not be. |
| `error` | Why the row failed; empty on an `ok` row. |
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
| `reference_sequence` | The name of the rCRS sequence in the reference FASTA (`rCRS` in the bundled one; `chrM` in GRCh38). |
| `reference_md5` | md5 of the rCRS every input was read against, upper case as a SAM `@SQ M5`: always the bundled rCRS's, `c68f52674c9fb33aef52dcf399755519`. The reference file is not hashed. |
| `options` | The options that can change a call, with the values used (defaults filled in): `format`, `method`, `damage_filter`, `library_type`, `min_depth`, `min_major_fraction`, `include_filtered`, as `name=value` pairs separated by `;`. |
| `minor_haplogroup` | The call of the mixed sites' minor alleles read as one haplotype (see [Mixed sites and a second haplotype](#mixed-sites-and-a-second-haplotype)); empty when it was not classified. |
| `minor_support` | Of the minor alleles, those `minor_haplogroup` carries; empty when not classified. |
| `minor_conflict` | Of the minor alleles, those it does not carry; empty when not classified. |
| `minor_verdict` | `second_haplotype`, `not_shown`, `too_few_sites` or `not_measured` (see below), or `error` when the summary itself failed (a bug; stderr says so, and the call and every other field stand); empty on a failed row. |
| `damage_removed_mixed_sites` | With `--damage-filter`: sites that would have been mixed sites but for the C>T or G>A minority bases the filter left out as damage; empty without the filter. |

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
    "mixed_site_list": [],
    "minor_haplogroup": null,
    "minor_support": null,
    "minor_conflict": null,
    "minor_verdict": "too_few_sites",
    "damage_removed_mixed_sites": null,
    "provenance": {
      "evehap_version": "1.1.0",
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

JSON has every TSV column under the same name, except `coverage` (`coverage_fraction`),
`depth` (`mean_depth`) and the provenance columns, which are keys of `provenance`. A count that
is empty in TSV is `null`. So is every field of a failed row except `input`, `sample_id`
(`null` when the whole file failed), `tree`, `status`, `error` and `provenance`, and its
`warnings` is an empty list. The columns' numbers carry the same decimals as in TSV.

**Keys that are not TSV columns**

| Key | Meaning |
|-----|---------|
| `confidence` | The same number as `score`, under its name before 1.0.0. |
| `expected_mutations` | The states the tree gives the called haplogroup, as changes from rCRS, by position. |
| `found_mutations` | Of `expected_mutations`, those the sample shows. |
| `missing_mutations` | Of `expected_mutations`, those the sample shows otherwise. Neither found nor missing: not observed. |
| `extra_mutations` | The sample's differences from rCRS that the call does not expect (private variants). |
| `alternative_haplogroups` | The best-scoring haplogroups other than the call, best first: 4, or `--top-n`; fewer when fewer nodes score above 0. Each is `[name, score]`; the score is the Kulczynski similarity, unrounded and not scaled for coverage. |
| `backed_off_from` | When the call backed off (`BACKED_OFF`), or an `NA` row stopped at the root: where the back-off started. Else `null`. |
| `best_haplogroups` | When the call is not itself a best-scoring haplogroup: every haplogroup tied for the best score. Else empty. |
| `backed_off_to` | When the back-off reached the root and the row is `NA` (`NO_SUPPORTED_NODE` or `ROOT_TOO_DISTANT`): the root. Else `null`. |
| `mixed_site_list` | The sites `mixed_sites` counts, by position. Each is an object: `position`, `alleles` (commonest first where measured), `major` and `minor` (the commonest two; both `null` when they are tied), `fractions` (each allele's share, in the order of `alleles`, to four decimals) and `depth` (reads; for a VCF, the allele depths `AD` summed, or `DP`; `null` without either). `major`, `minor` and `fractions` are `null` where the input only says which alleles are present: FASTA, HSD, arrays, and a VCF genotype without `AD` or a known caller's `AF`. An allele is a base, `-` for reads that delete the position, or for a VCF indel the record's allele as written (`A` and `AC` at 302), which is never read into the minor haplotype. `null` on a failed row. |
| `provenance` | An object holding the provenance columns: `evehap_version`, `tree_sha256`, `weights_sha256`, `reference`, `reference_sequence`, `reference_md5`, `options`. |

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

A blank line follows each row. Some lines appear only on some rows:

- `Backed off from:`, `Best-scoring:`: only when the JSON has `backed_off_from` or
  `best_haplogroups`.
- `Back-off stopped at: <root> (not confirmed)`, or `(confirmed, but the sample is too far
  from it)` with `ROOT_TOO_DISTANT`: only when the JSON has `backed_off_to`.
- `Coverage: not measured for VCF input` for a VCF.
- `Damage filter: <n> damage-type read bases ignored`: only when `--damage-filter` ran.
- `Second haplotype: <haplogroup> (carries <n> of <m> minor alleles)`: only when
  `minor_verdict` is `second_haplotype`.
- `Warnings:`: only when the row has a warning.
- A failed row has `Input:`, `Sample:` (when known), `Tree:`, `Status: error` and `Error:`,
  and nothing else.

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
| `SAMPLE_NAME_IS_FILE_NAME` | The BAM/CRAM read groups' sample name (SM) is a file name: it ends, in any case, in .fastq or .fq (alone or with .gz, .bz2 or .zst), .bam, .sam or .cram. `sample_id` is that name, as the file gives it; to report the sample, set SM in the read groups (samtools addreplacerg) and classify again, or rename `sample_id` in the output. |
| `ARRAY_SKIPPED_ROWS` | Array rows on the mtDNA chromosome whose position is not a number or lies outside 1-16569 were skipped (stderr says how many). |
| `ARRAY_HALF_CALLS` | Array genotypes with one base and one missing allele (A-, AN, G and 0) were read as the one base (stderr says how many). |
| `ARRAY_COORDINATES_SHIFTED` | The array export's mtDNA positions fit another sequence than rCRS (the Yoruba sequence of hg18 and hg19 chrM, in older exports) and were moved to rCRS (stderr names the table and the share of bases that match rCRS under each). |
| `ARRAY_COORDINATES_UNKNOWN` | The array export has too few mtDNA bases to tell whether its positions are on rCRS or the Yoruba sequence, and some lie at 310 or above, where the two differ: they were read as rCRS. |
| `ARRAY_REFERENCE_MISMATCH` | Fewer than 80% of the array export's mtDNA bases match rCRS under any known coordinate table: its positions or alleles may be on another reference or strand. |
| `HSD_SKIPPED_POLYS` | HSD polymorphisms that could not be read, or lie outside 1-16569, were skipped. |
| `TOO_FEW_SITES` | Too few informative tree positions observed - no haplogroup called. |
| `ROOT_ASSUMED` | The tree has no node equal to the RSRS, so it was rooted at its top node; ancestors and back-off follow the file's own rooting. |
| `LIBRARY_MISMATCH` | With --damage-filter: the read-end damage fits the other library type than --library-type (see evehap damage); the filter used --library-type as given. |
| `ROOT_TOO_DISTANT` | The sample is on neither branch just below the root, but differs from the root, for the share of the genome it shows, at more sites than any branch of the tree changes: it is unlike any lineage the tree knows (an outgroup or archaic sequence, another species, a mixture) - no haplogroup called. |
| `DAMAGE_SUSPECTED` | Refused as too far from the root (ROOT_TOO_DISTANT), but at least 80% of the read sample's differences from the root are C>T or G>A, the changes ancient-DNA damage makes, and the run did not use --damage-filter: rerun with --damage-filter (and the matching --library-type). |
| `ROOT_PARTLY_SHOWN` | The call is the root, but only some of the sites that confirm it (sites of the branches just below it that their descendants keep) were observed: its score and quality are capped below high, as for a backed-off call. |
| `NO_SUPPORTED_NODE` | No haplogroup on the best-scoring path has an observed defining site, or the path reached the root and it is not confirmed (fewer than two sites of a branch just below it, among those the branch's descendants keep, were observed in the root's state) - no haplogroup called. |

## Pipeline Integration

eveHap downloads nothing unless you run `evehap download`, and a downloaded file is always
given by its path, so a pipeline runs offline with the bundled trees.

### Using downloaded resources

```bash
# Download the pinned mitoLeaf tree to a directory
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree

# Classify with the downloaded tree (and the bundled rCRS)
evehap classify sample.bam \
    --tree-type mitoleaf \
    --tree ./evehap_data/mitoleaf_tree.json
```

`evehap download --resource mitoleaf-tree` fetches the mitoLeaf tree at the commit eveHap is
pinned to and checks its sha256; `evehap classify` warns when a file named `mitoleaf_tree.json`
is not that tree. A mitoLeaf tree is scored without weights. The pipelines always pass a tree
type, `rcrs` by default, and `--tree-type rcrs` refuses a JSON tree, so give `mitoleaf` with the
tree.

### Nextflow

```bash
# Using bundled resources (the rCRS tree; --tree_type rsrs for the RSRS tree)
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --outdir results/

# Using downloaded resources (the mitoLeaf tree)
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --tree_type mitoleaf \
    --tree ./evehap_data/mitoleaf_tree.json \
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

# Using downloaded resources (the mitoLeaf tree)
snakemake --cores 4 --config input_dir=../../samples \
    tree_type=mitoleaf \
    tree=../../evehap_data/mitoleaf_tree.json

# SLURM cluster, RSRS tree
snakemake --profile profiles/slurm --config tree_type=rsrs
```

`pipelines/README.md` documents both pipelines.

## Testing

Install the test tools with `pip install -e ".[dev]"`.

```bash
# The whole suite but the integration and simulation tiers (pytest.ini leaves them out)
pytest tests/ -n auto --dist loadfile

# The tests that are not slow, as CI runs them on every Python version
pytest tests/ -n auto --dist loadfile -m "not integration and not simulation and not slow"
```

A `-m` on the command line replaces the one in `pytest.ini`, so `-m "not slow"` alone also runs
the simulation tier (`-m simulation`: 80,000 samples, about 50 minutes on 20 workers) and the
integration-marked tests outside `tests/test_integration/`.

## Project structure

```
eveHap/
├── evehap/
│   ├── cli.py          # Command-line interface
│   ├── adapters/       # One reader per input format (BAM/CRAM, VCF, FASTA, HSD, microarray)
│   ├── core/           # Scoring, back-off, damage estimate, tree loading
│   ├── output/         # Result rows, reports
│   └── data/           # Bundled trees, weights, rCRS and RSRS references, and NOTICE
├── tests/              # Test suite
├── pipelines/          # Nextflow and Snakemake workflows
├── validation/         # Validation scripts
├── packaging/          # Bioconda recipe
└── TASKS.md            # Release task list
```

## Requirements

- Python 3.11 or later
- click 8.2 or later
- pysam 0.21 or later
- biopython 1.80 or later
- parasail 1.3.4 or later, on x86-64. pip has no wheel for other machines, nor for musl Linux
  such as Alpine, where pip builds it from source and needs a C compiler and autotools; bioconda
  has it for every machine. It judges a FASTA record's strand faster; without it Biopython gives
  the same result

## License

MIT; see [LICENSE](LICENSE). The bundled trees and weights are MIT-licensed work of the
Institute of Genetic Epidemiology. Their notice, and the source of every bundled data file, are
in [evehap/data/NOTICE](evehap/data/NOTICE).

Releases 0.1.1 and 0.1.2 were published under the PolyForm Noncommercial License 1.0.0; 1.0.0
and later are MIT.

### Third-party files in the source tree

These are in the git repository and the source archive, not in the wheel or the sdist:

- `tests/fixtures/mitoleaf/tree-fragment.json`: 56 nodes of the mitoLeaf tree (forensicgenomics/mitoLeaf,
  commit 25b6076), under the Mozilla Public License 2.0, copyright 2024 Noah Hurmer & mitoLEAF. Its
  source, sha256 and what was kept are in [tests/fixtures/mitoleaf/README.md](tests/fixtures/mitoleaf/README.md).

## Citation

If you use eveHap, please cite both eveHap and Haplogrep 3, and the trees you used (see
[Phylogenetic trees](#phylogenetic-trees)).

**Haplogrep 3** (the classification method and the trees' data):
> Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3 - an interactive
> haplogroup classification and analysis platform. Nucleic Acids Res. 2023.
> https://doi.org/10.1093/nar/gkad284

**eveHap**:
> Hardie A. eveHap: Universal mtDNA Haplogroup Classifier. Zenodo.
> https://doi.org/10.5281/zenodo.25009977

That DOI covers every version and resolves to the newest; to cite 1.0.0 alone, use
https://doi.org/10.5281/zenodo.25009978. GitHub's "Cite this repository" button gives the
same from `CITATION.cff`.

## Acknowledgments

eveHap implements the haplogroup classification method of the Haplogrep team at the Medical
University of Innsbruck, and uses their trees and weights, with thanks.

