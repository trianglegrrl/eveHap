# eveHap

**Universal mtDNA Haplogroup Classifier**

eveHap classifies mitochondrial DNA (mtDNA) haplogroups. It is a Python program inspired by
[Haplogrep 3](https://haplogrep.readthedocs.io/) and uses the same phylogenetic trees and weights.
It reads modern and ancient DNA, including low-depth BAM files, and says how much of its call the
data supports.

## Features

- **Pipeline-Friendly**: Explicit file paths required - no hidden auto-downloads
- **Offline-Ready**: Bundled `rsrs` and `rcrs` resources work without internet
- **Multiple Input Formats**: BAM, CRAM, VCF, FASTA, HSD, and consumer genotyping files (23andMe, AncestryDNA)
- **Kulczynski scoring** as in Haplogrep 3; with incomplete data the call backs off to the
  deepest ancestor the data supports, or `NA`
- **mitoLeaf phylotree**: optional download; see `evehap download`
- **Ancient DNA**: `evehap damage` measures deamination; `--damage-filter` drops likely damaged bases at read ends
- **Quality metrics**: a score and quality label per call, the evidence behind it, coverage and depth, and QC warnings
- **Flexible Output**: TSV, JSON, or human-readable text

## Installation

From PyPI:

```bash
pip install evehap
```

From Bioconda (once the 1.0.0 package is built there):

```bash
conda install -c bioconda evehap
```

From source:

```bash
git clone https://github.com/trianglegrrl/eveHap
cd eveHap
pip install -e .
```

eveHap needs Python 3.10 or later.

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

# Download the mitoLeaf tree and other resources (see evehap download --help)
evehap download --outdir ./evehap_data/

# Measure ancient DNA damage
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
  --tree-type [rcrs|rsrs|mitoleaf]
                                  Phylotree: rcrs (rCRS-rooted, matches Haplogrep3), rsrs
                                  (RSRS-rooted, for ancient DNA) or mitoleaf (downloaded; needs
                                  --tree)  [default: rcrs]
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
  --top-n INTEGER RANGE           Currently has no effect: the list of alternatives is fixed
                                  (tracked as H5)  [default: 5; x>=1]
  --sample-id TEXT                Classify only this sample of a multi-sample VCF, HSD or FASTA
                                  (default: every sample, one row each, in file order); refused for
                                  BAM/CRAM and microarray input
  --include-filtered              VCF: also read records whose FILTER is not PASS (skipped by
                                  default)
  -q, --quiet                     Suppress progress output
  --help                          Show this message and exit.
```

`--top-n` is accepted but does not change the output yet: every result lists the same
alternatives.

**Trees:**

| Option | Tree | Haplogroups |
|------|------|-------------|
| `--tree-type rcrs` (the default) | PhyloTree 17 Forensic Update (genepi/phylotree-fu-rcrs at commit 75fde97), rooted at rCRS | 6,380 |
| `--tree-type rsrs` | PhyloTree Build 17, rooted at RSRS | 5,435 |
| `--tree-type mitoleaf --tree mitoleaf_tree.json` | mitoLeaf JSON tree, downloaded with `evehap download`, pinned to mitoLeaf commit 25b6076 (2026-08-19) and checked by sha256; scored without weights | 6,409 |

The first two are bundled and work offline. [Phylogenetic trees](#phylogenetic-trees) says where they
come from and how to read the names they produce. The mitoLeaf tree is downloaded
with `evehap download`.

```bash
# The rCRS tree (the default)
evehap classify sample.bam

# The RSRS tree
evehap classify sample.bam --tree-type rsrs
```

An error is one line on stderr that names the file. `--debug`, given before the command, also
prints each error's traceback, for a bug report:

```bash
evehap --debug classify sample.bam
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

Each file is checked before it is saved: a reply that is cut short, empty, or not the
file's format (an HTML error page, say) is refused and leaves no file. A failed resource
does not stop the others; `download` then names the ones that failed and exits 1.

**Available resources:**

| Resource | Source | Description |
|----------|--------|-------------|
| **Reference sequences** | | |
| `rsrs` | [phylotree.org](https://www.phylotree.org/resources/RSRS.fasta) | Reconstructed Sapiens Reference Sequence |
| `rcrs` | [phylotree.org](https://www.phylotree.org/resources/rCRS.fasta) | Revised Cambridge Reference Sequence |
| **mitoLeaf phylotree data** | | |
| `mitoleaf-tree` | [forensicgenomics.github.io](https://forensicgenomics.github.io/mitoLeaf/data/tree.json) | Complete phylotree in JSON format (~15MB) |
| `mitoleaf-motifs` | [forensicgenomics.github.io](https://forensicgenomics.github.io/mitoLeaf/data/hgmotifs.json) | Haplogroup defining mutations |
| `mitoleaf-representatives` | [forensicgenomics.github.io](https://forensicgenomics.github.io/mitoLeaf/data/mito_representatives.csv) | Representative sequences per haplogroup |

```bash
# Download all resources
evehap download --outdir ./evehap_data/

# Download only reference sequences
evehap download --outdir ./evehap_data/ --category reference

# Download only phylotree data
evehap download --outdir ./evehap_data/ --category phylotree

# Download the mitoLeaf tree only
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree

# Check for updates to installed resources
evehap download --outdir ./evehap_data/ --check-updates

# Force re-download (update all)
evehap download --outdir ./evehap_data/ --force

# List all available resources
evehap download --outdir ./evehap_data/ --list
```

### info

Show information about an input file.

```bash
evehap info sample.bam
```

### damage

Estimate ancient DNA damage from a BAM file aligned to rCRS.

```bash
evehap damage [OPTIONS] BAM_FILE

Options:
  --library-type [double-stranded|single-stranded]   [default: double-stranded]
  --output-format [text|json]                        [default: text]
```

It counts C to T changes at the 5' end of reads and, at the 3' end, G to A changes
(double-stranded library) or C to T changes (single-stranded library). It subtracts the rate
inside reads, which is the background of true variants and errors. For each of the first five
positions it prints the rate, a 95% interval and the counts. It then prints a verdict:

- `damage patterns suggest ANCIENT DNA`: the excess at either end is above 3% with 95% confidence.
- `no terminal damage detected`: it is below 3% at both ends. A UDG-treated ancient library shows none either.
- `too few reads, or rates too uncertain, to decide`: otherwise.

It also says which library type the damage fits, from the changes only one type makes, or
"cannot tell". That never changes `--library-type`. `--output-format json` gives both library
models and the `classify` options it suggests. It exits 1 if nothing could be measured.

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

```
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

## Python API

The command line loads the tree, its weights and the reference, then classifies each input. This
does the same for one BAM file with the bundled rCRS tree:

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
# A bundled tree is loaded with its own weights file, as here. Any other XML tree is
# unweighted unless you pass its weights file, and says so with an UnweightedTreeWarning
# (`evehap classify --tree` uses the --tree-type's weights); a mitoLeaf JSON tree is
# unweighted by design.

# The tree must be loaded with its own weights, as the command line does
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

For the RSRS tree use `tree-rsrs.xml` and `weights-rsrs.txt`. Passing a tree without its weights, or
leaving out `reference`, gives results that differ from `evehap classify`. The other adapters
(`VCFAdapter`, `FASTAAdapter`, `HSDAdapter`) are in `evehap.adapters`.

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

The reported haplogroup must have an observed defining site on its own branch. When the best-scoring haplogroup's own sites were not observed (or several branches tie), the call backs off to the deepest ancestor the data supports and the row carries the warning `BACKED_OFF` (JSON: `backed_off_from`). In BAM or CRAM input, a haplogroup whose parent's own sites were none of them observed needs two observed sites of its own (one wrong base on one read is otherwise enough at low depth). Nor is a haplogroup reported below an ancestor whose own sites observed are all against it, with one of them a site the tree changes on fewer than 10 branches: the call backs off above that ancestor. With fewer than 20 informative tree positions observed, or no supported ancestor, the row is `NA` (`TOO_FEW_SITES`, `NO_SUPPORTED_NODE`). The root (mt-MRCA on the rCRS tree, mtMRCA on the RSRS tree) is reported only when each branch just below it (L0, L1'2'3'4'5'6) has two sites observed in the root's state, among the sites that branch's descendants keep (182, 146, 11914, 263 and 12720 do not count: many descendants carry them back in the root's state), and none in its own; a back-off that reaches an unconfirmed root is `NA` with `NO_SUPPORTED_NODE`, and the JSON names the root in `backed_off_to`. A confirmed root that differs from the sample at more than 33 sites per whole genome shown (more than the longest branch of the tree changes; 33 times the share shown, to the nearest whole site: 33 for a full sequence, 17 for one with half its positions called) is `NA` with `ROOT_TOO_DISTANT`: an outgroup-like sequence. A BAM or CRAM sample refused this way when the run did not use `--damage-filter`, at least 80% of whose differences from the root are C>T or G>A (the changes ancient-DNA damage makes), also carries `DAMAGE_SUSPECTED`: unfiltered damage can push a true root sample over the limit, so rerun it with `--damage-filter`. A root shown at only some of those branches' kept sites is at most "medium", with the warning `ROOT_PARTLY_SHOWN`. A call whose own sites observed are all hotspots (sites the tree changes on 20 or more branches, such as 16311C, 16189C or, on the rCRS tree, H1's 3010A) is at most "medium" too: one wrong base there moves the call to such a twig with a score near 1.

The tree-traversal method (`--method traversal`) was removed in 1.0.0: it returned wrong haplogroups on error-free data.

## Expected accuracy

### Simulation

The full table and how to rerun it: `tests/truth/simulation/results/table.txt` (`python -m tests.truth.simulation`).

These figures come from simulated inputs, not real samples. For each tree, 400 nodes were chosen across
the tree, and the sample was built from the node's haplotype: 800 per cell (one condition, depth and read length) below (400 per
tree). Each call is one of:

- **Exact**: the node itself.
- **Less specific**: an ancestor of the node. Right, but not as deep as the truth.
- **Wrong**: neither the node nor an ancestor.
- **NA**: no haplogroup called.

**BAM input by depth** (150- and 50-base reads, the seven conditions of the next table mixed; 11,200 samples per depth)

| Mean depth | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| 0.1x | 8.2% | 71.6% | 0.46% | 19.7% |
| 0.5x | 44.1% | 55.2% | 0.49% | 0.2% |
| 1x | 68.5% | 31.2% | 0.25% | 0.1% |
| 2x | 88.6% | 11.1% | 0.17% | 0.1% |
| 5x | 98.8% | 1.1% | 0.04% | 0.0% |

**BAM input by condition** (all five depths, 0.1x to 5x; 8,000 samples per row)

| Reads | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| No errors, no damage | 63.3% | 33.4% | 0.00% | 3.4% |
| 0.5% sequencing error | 62.7% | 33.3% | 0.26% | 3.7% |
| 2% sequencing error | 60.4% | 34.7% | 0.88% | 4.1% |
| Damage 10% at the first base, no filter | 63.3% | 32.8% | 0.31% | 3.6% |
| The same, with `--damage-filter` | 59.9% | 35.0% | 0.00% | 5.1% |
| Damage 30% at the first base, no filter | 62.3% | 33.8% | 0.51% | 3.4% |
| The same, with `--damage-filter` | 59.5% | 35.4% | 0.03% | 5.0% |

Damage falls by a factor of 0.7 for each base inward. If you suspect damage, use
`--damage-filter`: it gives up some exact calls for far fewer wrong ones.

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

What this says:

- At 1x depth about two calls in three are exact, and about one in 400 is wrong. Most of the rest are an
  ancestor of the right haplogroup, and the `BACKED_OFF` warning marks them.
- At 0.1x most calls are an ancestor or NA. Do not use a 0.1x call for anything finer than a major clade.
- The less data, the more calls are an ancestor, not a wrong haplogroup. The `quality` of an ancestor call is at most `medium`.
- With 10% or more of the genome shown, wrong calls stay at about 1 in 800 or fewer.

Simulations assume the tree is right, the sample sits on a node of the tree, and errors are
independent. Real samples have private variants, contamination, heteroplasmy and
alignment errors, and will do worse. The figures were measured with the scoring rules decided for 1.0.0.

### Real data

Results on real sequencing data (the validation task C3): not yet available. This section will
give the data sets, their source URLs and checksums, and the share of calls that agree with the
published haplogroups, once the runs finish.

## Thresholds

Every threshold that changes a call, a quality label or a warning. Most are not options.
The values come from simulations, not real data, unless a note says otherwise.

**Reading the input**

| Value | Meaning | Option |
|---|---|---|
| 1 read | Reads needed to call a BAM/CRAM position | `--min-depth` |
| 0.9 | Share of reads the commonest base needs in a BAM/CRAM (`--min-major-fraction`); below it the site is heteroplasmic and not scored. Below 1.0, one discordant read is also tolerated from 4 reads up. For VCF the allele fraction is fixed at 0.9, with no option | `--min-major-fraction` (BAM/CRAM only) |
| 10% | A minor allele at this share or more is heteroplasmic (`HETEROPLASMY`) | none |
| Q20 | Lowest base quality and mapping quality counted in a BAM | none |
| 15% and 2 reads | Read share a minor allele needs to be read as an insertion or deletion in a BAM, and the reads that must carry it (1 read when depth is 2 or less) | none |
| 3 bases | Bases from each read end that `--damage-filter` ignores when they show the damage base | none |
| 40 bases | A FASTA fragment's ends are not read until 40 bases in a row align without a gap | none |

**Making a call**

| Value | Meaning |
|---|---|
| 20 sites | Fewest informative tree positions that must be seen; fewer gives `NA` (`TOO_FEW_SITES`) |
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
| 0.899 | Highest score of a call that backed off to an ancestor; its quality is at most `medium` |
| 20 branches | A call whose own branch is supported only at sites the tree changes on 20 or more branches (16311C, 16189C) is at most `medium` |
| coverage 50%, 25%, 10% | The score is multiplied by 1.0 at 50% or more, 0.7 at 25% or more, 0.5 at 10% or more, 0.3 below |
| coverage below 50% | `LOW_COVERAGE` |
| depth below 10x | `LOW_DEPTH` |

**`evehap damage`**

| Value | Meaning |
|---|---|
| 3% | Excess over the interior rate that makes the verdict "ancient" (its 95% interval must be above 3%); "no damage" needs the interval below it |
| 50 bases | Terminal bases needed for the interval to be narrow enough to decide |
| 10 bases from both ends | Where the interior rate is measured |
| 10,000 reads | Reads sampled per file |
| 3% and 10 bases | The library fit names a library when its own signal is above 3% and the other's at or below, each from at least 10 bases |

## Reference sequences

Input is always read against rCRS: positions and bases are rCRS's, whichever tree you use. The
bundled reference is `rCRS.fasta`. rCRS (the Revised Cambridge Reference Sequence, GenBank
NC_012920.1) is the reference most BAM, VCF and FASTA files are aligned to. RSRS (the
Reconstructed Sapiens Reference Sequence) is the ancestral sequence the `rsrs` tree is rooted at.
Under `--tree-type rsrs` you give rCRS-aligned files as before; you do not convert anything.
`evehap download` can fetch both sequences from phylotree.org.

## Phylogenetic trees

| `--tree-type` | Tree | Rooted at | Haplogroups |
|---|---|---|---|
| `rcrs` (default) | PhyloTree 17 Forensic Update (genepi/phylotree-fu-rcrs at commit 75fde97; Dür et al. 2021) | rCRS | 6,380 |
| `rsrs` | PhyloTree Build 17, RSRS version (van Oven and Kayser 2009; Behar et al. 2012) | RSRS | 5,435 |
| mitoLeaf | mitoLeaf tree, downloaded: see `evehap download` | | |

The files and weights are the ones Haplogrep 3 uses, taken unchanged from the
Institute of Genetic Epidemiology's repositories; `evehap/data/NOTICE` gives each file's source
URL, commit, checksum and licence. The `rcrs` tree is the Forensic Update, not
PhyloTree Build 17 itself.

**Names in the output.** Most names are ordinary haplogroups (`H1`, `U5b1b1a`). The trees also
carry a few kinds of name that are not published haplogroups:

- `*`, as in `H1*1` or `H2a*` (945 names in the `rcrs` tree): a cluster that the Forensic Update
  defines from individual sequences, not a lineage with a published name. The `rsrs` tree has none.
- `+`, as in `H2+152+16311` or `H1+16189`: a branch named for its parent plus the sites after the
  `+`, which are the branch's defining differences (271 names in `rcrs`, 253 in `rsrs`).
- `+@`, as in `V+@16298`: the same kind of branch, named by one site; 34 names in the `rcrs`
  tree, most of them defined only by a back mutation.
- `!`: a back mutation, a site that changes back to an earlier state, as `198C!` in
  `L1c1a+198C!`. It appears in site lists, and in 154 names in the `rsrs` tree.

A call can be one of these names. It is a node of the tree like any other.

**Citing the trees.**
van Oven M, Kayser M. Updated comprehensive phylogenetic tree of global human mitochondrial DNA
variation. Hum Mutat 2009;30(2):E386-E394. doi:10.1002/humu.20921.
Dür A, Huber N, Parson W. Fine-tuning phylogenetic alignment and haplogrouping of mtDNA sequences.
Int J Mol Sci 2021;22(11):5747. doi:10.3390/ijms22115747 (the `rcrs` tree).
Behar DM, van Oven M, Rosset S, et al. A "Copernican" reassessment of the human mitochondrial
DNA tree from its root. Am J Hum Genet 2012;90(4):675-684. doi:10.1016/j.ajhg.2012.03.002 (the `rsrs` tree).
Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3. Nucleic Acids Res
2023;51(W1):W263-W268. doi:10.1093/nar/gkad284.
The mitoLeaf tree and data: <https://forensicgenomics.github.io/mitoLeaf/>.

## Ancient DNA damage filtering

Ancient DNA is deaminated: C reads as T near the 5' end of a read, and G as A near the 3' end
(for a double-stranded library; a single-stranded library shows C to T at both ends).
`evehap damage` measures it; `--damage-filter` acts on it.

`--damage-filter` (BAM and CRAM only) ignores a base within 3 of a read end when it shows the
damage base: T at the 5' end and A at the 3' end for a double-stranded library, or T at either
end with `--library-type single-stranded`. Distances count soft-clipped bases as read. With the filter
on, a change that looks like damage and rests on fewer than two reads within 20 bases of a read end
does not count as support for a haplogroup.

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

JSON has every TSV column under the same name, except `coverage` (`coverage_fraction`) and
`depth` (`mean_depth`), and the provenance columns, which are keys of `provenance`. A count
that is empty in TSV is `null`, and so is every field of a failed row but `input`,
`sample_id` (`null` when the whole file failed), `tree`, `status`, `error` and `provenance`;
its `warnings` is an empty list. Numbers carry the same decimals as in TSV.

**Keys that are not TSV columns**

| Key | Meaning |
|-----|---------|
| `confidence` | The same number as `score`, under its name before 1.0.0. |
| `expected_mutations` | The states the tree gives the called haplogroup, as changes from rCRS, by position. |
| `found_mutations` | Of `expected_mutations`, those the sample shows. |
| `missing_mutations` | Of `expected_mutations`, those the sample shows otherwise. Neither found nor missing: not observed. |
| `extra_mutations` | The sample's differences from rCRS that the call does not expect (private variants). |
| `alternative_haplogroups` | Up to four other haplogroups among the five best-scoring, as `[name, score]`; the score is the Kulczynski similarity, unrounded and not scaled for coverage. |
| `backed_off_from` | When the call backed off (`BACKED_OFF`), or an `NA` row stopped at the root: where the back-off started. Else `null`. |
| `best_haplogroups` | When the call is not itself a best-scoring haplogroup: every haplogroup tied for the best score. Else empty. |
| `backed_off_to` | When the back-off reached the root and the row is `NA` (`NO_SUPPORTED_NODE` or `ROOT_TOO_DISTANT`): the root. Else `null`. |
| `provenance` | An object holding the provenance columns: `evehap_version`, `tree_sha256`, `weights_sha256`, `reference`, `reference_sha256`, `options`. |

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

A blank line follows each row. The lines a row may also have, or lack:

- `Backed off from:`, `Best-scoring:`: only when the JSON has `backed_off_from` or
  `best_haplogroups`.
- `Back-off stopped at: <root> (not confirmed)`, or `(confirmed, but the sample is too far
  from it)` with `ROOT_TOO_DISTANT`: only when the JSON has `backed_off_to`.
- `Coverage: unknown (variant-only VCF)` for a VCF.
- `Damage filter: <n> terminal read bases ignored`: only when `--damage-filter` ran.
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
| `ARRAY_SKIPPED_ROWS` | Array rows on the mtDNA chromosome whose position is not a number or lies outside 1-16569 were skipped (stderr says how many). |
| `HSD_SKIPPED_POLYS` | HSD polymorphisms that could not be read, or lie outside 1-16569, were skipped. |
| `TOO_FEW_SITES` | Too few informative tree positions observed - no haplogroup called. |
| `ROOT_ASSUMED` | The tree has no node equal to the RSRS, so it was rooted at its top node; ancestors and back-off follow the file's own rooting. |
| `LIBRARY_MISMATCH` | With --damage-filter: the read-end damage fits the other library type than --library-type (see evehap damage); the filter used --library-type as given. |
| `ROOT_TOO_DISTANT` | The sample is on neither branch just below the root, but differs from the root, for the share of the genome it shows, at more sites than any branch of the tree changes: it is unlike any lineage the tree knows (an outgroup or archaic sequence, another species, a mixture) - no haplogroup called. |
| `DAMAGE_SUSPECTED` | Refused as too far from the root (ROOT_TOO_DISTANT), but at least 80% of the read sample's differences from the root are C>T or G>A, the changes ancient-DNA damage makes, and the run did not use --damage-filter: rerun with --damage-filter (and the matching --library-type). |
| `ROOT_PARTLY_SHOWN` | The call is the root, but only some of the sites that confirm it (sites of the branches just below it that their descendants keep) were observed: its score and quality are capped below high, as for a backed-off call. |
| `NO_SUPPORTED_NODE` | No haplogroup on the best-scoring path has an observed defining site, or the path reached the root and it is not confirmed (fewer than two sites of a branch just below it, among those the branch's descendants keep, were observed in the root's state) - no haplogroup called. |

## Pipeline Integration

eveHap is designed to be pipeline-friendly for batch processing on HPC and cloud environments. Nothing is downloaded unless you run `evehap download`; a downloaded file is given by its path.

### Using Bundled Resources (Offline-Ready)

```bash
# Bundled resources work without internet access (the rCRS tree; --tree-type rsrs for RSRS)
evehap classify sample.bam
```

### Using Downloaded Resources

```bash
# Download the pinned mitoLeaf tree and rCRS to a directory
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree --resource rcrs

# Use downloaded files explicitly
evehap classify sample.bam \
    --tree-type mitoleaf \
    --tree ./evehap_data/mitoleaf_tree.json \
    --reference ./evehap_data/rCRS.fasta
```

`evehap download --resource mitoleaf-tree` fetches the mitoLeaf tree at the commit eveHap is
pinned to and checks its sha256; `evehap classify` warns when a file named `mitoleaf_tree.json`
is not that one. A mitoLeaf tree is read with `--tree-type mitoleaf` and scored without weights.
A pipeline always passes its tree type, so give `mitoleaf` with the tree: with the default
`rcrs`, a JSON tree is refused.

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

# Using downloaded resources (the mitoLeaf tree)
snakemake --cores 4 --config input_dir=../../samples \
    tree_type=mitoleaf \
    tree=../../evehap_data/mitoleaf_tree.json \
    reference=../../evehap_data/rCRS.fasta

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

## Project structure

```
eveHap/
├── evehap/
│   ├── cli.py          # Command-line interface
│   ├── adapters/       # One reader per input format (BAM/CRAM, VCF, FASTA, HSD, microarray)
│   ├── core/           # Scoring, back-off, damage estimate, tree loading
│   ├── output/         # Result rows, reports
│   └── data/           # Bundled trees, weights, rCRS reference, and NOTICE
├── tests/              # Test suite
├── pipelines/          # Nextflow and Snakemake workflows
├── validation/         # Validation scripts
├── packaging/          # Bioconda recipe
└── TASKS.md            # Release task list
```

## Requirements

- Python 3.10 or later
- click 8.2 or later
- pysam 0.21 or later
- biopython 1.80 or later

## License

MIT. See [LICENSE](LICENSE). The bundled phylotrees and weights are MIT-licensed work of the Institute of Genetic Epidemiology; their notice, and the source of every bundled data file, are in [evehap/data/NOTICE](evehap/data/NOTICE).

Releases up to 0.1.2 were published under the PolyForm Noncommercial License 1.0.0; 1.0.0 and later are MIT.

### Third-party files in the source tree

These are in the git repository and the source archive, not in the wheel or the sdist:

- `tests/fixtures/mitoleaf/tree-fragment.json`: 56 nodes of the mitoLeaf tree (forensicgenomics/mitoLeaf,
  commit 25b6076), under the Mozilla Public License 2.0, copyright 2024 Noah Hurmer & mitoLEAF. Its
  source, sha256 and what was kept are in [tests/fixtures/mitoleaf/README.md](tests/fixtures/mitoleaf/README.md).

## Citation

If you use eveHap in your research, please cite both eveHap and the foundational Haplogrep 3 work:

**Haplogrep 3** (classification methodology and phylotree data), and the trees (see [Phylogenetic trees](#phylogenetic-trees)):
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

