---
name: evehap
description: Use when the user wants the mitochondrial DNA (mtDNA) haplogroup of a sample or of many samples, from a BAM, CRAM, VCF, FASTA, HSD, or 23andMe or AncestryDNA raw data file, even without naming eveHap; when they ask whether a BAM shows ancient DNA damage or which library type it fits; when they compare a call with Haplogrep 3, PhyloTree or mitoLeaf; or when they ask what an eveHap score, quality, warning code, NA call or exit code means.
---

# eveHap

This skill documents eveHap 1.0.0.

eveHap is an MIT-licensed mtDNA haplogroup classifier with a command line (`evehap`) and
a Python package (`import evehap`). It reads aligned reads, variant calls, consensus
sequences, Haplogrep HSD files and consumer-array exports, and places each sample on a
bundled PhyloTree 17 tree (the rCRS-rooted Forensic Update or the RSRS-rooted build) or on the downloaded mitoLeaf tree. It
scores haplogroups with the Kulczynski similarity, as Haplogrep 3 does, and runs offline
with the bundled trees.

Check the installed version with `evehap --version`. If it differs from the line above,
some options here may differ: `evehap <command> --help` is authoritative. Reinstall the
matching skill with `evehap install-skill --force`.

## Which command for which question

| Question | Command |
|----------|---------|
| Which haplogroup is this sample (BAM, CRAM, VCF, FASTA, HSD, array export)? | [classify](commands/classify.md) |
| Which haplogroups are the samples of a multi-sample VCF, FASTA or HSD? | [classify](commands/classify.md) |
| Is this ancient DNA? Which `--damage-filter` and `--library-type` should I use? | [damage](commands/damage.md), then [classify](commands/classify.md) |
| What is in this file: format, samples, coverage, depth? Or in this tree file? | [info](commands/info.md) |
| Classify against the mitoLeaf tree, or fetch RSRS or rCRS FASTA | [download](commands/download.md), then [classify](commands/classify.md) `--tree-type mitoleaf --tree FILE` |
| Which version and bundled trees are installed? | [version](commands/version.md) |
| Install this skill for Claude Code | [install-skill](commands/install-skill.md) |

## Command index

Each file gives the synopsis, every argument and option with type, default and meaning,
inputs and outputs, examples, how to read the result, and caveats.

- [classify](commands/classify.md): the haplogroup of every sample of every input
- [damage](commands/damage.md): ancient DNA damage rates of a BAM and the library type they fit
- [download](commands/download.md): fetch the mitoLeaf tree and reference sequences
- [info](commands/info.md): what an input file or tree file holds
- [install-skill](commands/install-skill.md): install this skill
- [version](commands/version.md): version, bundled trees and references, downloadable resources

## Python

`evehap.Phylotree`, `evehap.Classifier` and the input adapters do what `classify` does, one
step at a time. [python-api.md](python-api.md) lists every public name with its fields
and methods, and the way to get the same call as the command line.

## Global options

Global options go before the command: `evehap --debug classify sample.bam`.

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--debug` | flag | off | Print the traceback of every error as well as its one-line message. Use it to report a bug. |
| `--version` | flag | off | Print `evehap, version X` and exit. |

## Input formats

`classify` tells the format from the extension, or from the content for `.txt`, `.csv` and
any other name. `--format` overrides it.

| Format | Extensions | Notes |
|--------|------------|-------|
| BAM, CRAM | `.bam`, `.cram` | Reads aligned to an rCRS-coordinate mtDNA contig (`chrM`, `MT`, `chrMT`, `M`, `NC_012920.1`, `rCRS`). One sample per file; read groups naming several samples are pooled (`POOLED_SAMPLES`). The only format with read depth, so the only one `--damage-filter`, `--library-type`, `--min-depth` and `--min-major-fraction` accept. |
| VCF | `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf` | rCRS coordinates. Every sample, or one with `--sample-id`. Records whose FILTER is not PASS are skipped unless `--include-filtered`. A variant-only VCF does not say which positions were covered, so its coverage is unknown. |
| FASTA | `.fasta`, `.fa`, `.fna`, `.fas`, `.fsa` (also gzipped) | One consensus sequence per record, each a sample; aligned to rCRS. Fragments are read only where they cover. |
| HSD | `.hsd` | Haplogrep's format: id, range, haplogroup, then polymorphisms, tab-separated. A line starting with `#` is a comment. |
| Microarray | `.txt`, `.csv` | 23andMe, AncestryDNA and similar raw data. Only the mtDNA rows are read; an array has few mtDNA probes, so calls are shallow. |

A SAM file is refused with how to convert it to an indexed BAM.

## Reading the result

`classify` prints one row per sample (TSV by default; `--output-format json` or `text`).
The fields that matter most:

- `haplogroup`: the call. `NA` means no call; the warnings say why.
- `status`: `ok` when the sample was classified, an `NA` call included; `error` when the
  input or sample could not be read, with the reason in `error`.
- `score`: in [0, 1], how well the sample matches the call, scaled down below 50%
  coverage. It is not a probability.
- `quality`: `high` at a score of 0.9 or more, `medium` at 0.7 or more, `low` below. A call
  backed off to an ancestor, a partly shown root, or a call resting only on hotspot sites
  is capped at 0.899 and `medium`.
- `call_status`: `called` (the best-scoring haplogroup), `resolved_to_ancestor` (backed
  off, warning `BACKED_OFF`) or `no_call`.
- `coverage`: the share of the 16,569 rCRS positions the input gives a base for (empty for
  a variant-only VCF). `depth`: mean read depth (BAM/CRAM only).
- `warnings`: codes such as `LOW_COVERAGE`, `LOW_DEPTH`, `BACKED_OFF`, `HETEROPLASMY`,
  `TOO_FEW_SITES`; [classify](commands/classify.md#warning-codes) lists them all.

Exit codes of `classify`: 0 every sample classified; 1 at least one row has status
`error` (or an unexpected error); 2 a usage error; 3 the tree or reference cannot be found
or read; 130 interrupted; 141 the output pipe closed early. The other commands exit 1 when
they fail and 2 on a usage error.

## Pitfalls

- **Low coverage or depth.** Below 50% coverage the score is scaled down; below 10x mean
  depth single reads may be errors. Expect a shallower call (`BACKED_OFF`) or `NA`; report
  it as a lineage, not a leaf.
- **Ancient DNA.** Deamination turns C into T near read ends. Run `evehap damage` first; if
  it says ancient, classify with `--damage-filter` and the library type it suggests. A
  sample refused as too far from the root with `DAMAGE_SUSPECTED` needs the same.
- **Tree choice.** `--tree-type rcrs` (the default) uses the rCRS-rooted tree, as Haplogrep
  3 does by default; `rsrs` the RSRS-rooted tree. Compare calls on the same tree.
- **Differences from Haplogrep 3.** eveHap backs off to the deepest supported ancestor
  instead of naming an unsupported leaf, says `NA` with fewer than 20 informative sites,
  never labels a hotspot-only call `high`, reports the root only when its sites were
  seen, and can filter read-end damage. A call shallower than Haplogrep's is often one of
  these, not an error.
- **Variant-only VCF.** A sample identical to rCRS has no records (`NO_CALLED_RECORDS`);
  use an all-sites VCF or gVCF.
- **Consumer arrays.** Few mtDNA probes: calls are usually shallow and `low` quality.
  Older 23andMe exports use Yoruba coordinates and are moved to rCRS
  (`ARRAY_COORDINATES_SHIFTED`).

## Example data

The test suite (tests/test_skill.py) runs every example block marked `# runs` in these
files, in a directory holding copies of small files from the eveHap repository, so the
examples cannot go stale:

- `rCRS.fasta`: the bundled rCRS (evehap/data/reference), haplogroup H2a2a1.
- `ERR1341839.chrM.bam` (and `.bai`): a low-coverage chrM BAM (tests/fixtures).
- `samples.vcf.gz`: one sample, `HG00096`, written as haplogroup H1 on the rCRS tree.
- `samples.hsd`: four synthetic HSD samples (tests/fixtures/synthetic_samples.hsd).
- `genome_23andme.txt`: a synthetic 23andMe export in Yoruba coordinates
  (tests/fixtures/arrays/yoruba_23andme.txt).
- `mitoleaf_tree.json`: a 56-node fragment of the mitoLeaf tree
  (tests/fixtures/mitoleaf/tree-fragment.json), standing in for the download.

Blocks marked `# not run: ...` need files you supply.

```bash
# runs
evehap --version
evehap info rCRS.fasta
evehap classify rCRS.fasta
```
