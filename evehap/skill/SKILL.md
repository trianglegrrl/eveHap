---
name: evehap
description: Use when the user wants the mitochondrial DNA (mtDNA) haplogroup of a sample or of many samples, from a BAM, CRAM, VCF, FASTA, HSD, or 23andMe or AncestryDNA raw data file, even without naming eveHap; when they ask whether a BAM shows ancient DNA damage or which library type it fits; when they compare a call with Haplogrep 3, PhyloTree or mitoLeaf; or when they ask what an eveHap score, quality, warning code, NA call or exit code means.
---

# eveHap

This skill documents eveHap 2.0.0rc2.

eveHap places mtDNA samples on a haplogroup tree: the bundled PhyloTree 17 trees
(rCRS-rooted Forensic Update, RSRS-rooted) or the downloaded mitoLeaf tree. It scores with
the Kulczynski similarity, as Haplogrep 3 does, and runs offline. If `evehap --version`
differs from the line above, `evehap <command> --help` is authoritative; reinstall the
matching skill with `evehap install-skill --force`.

## Which command for which question

| Question | Command |
|----------|---------|
| Which haplogroup is this sample (BAM, CRAM, VCF, FASTA, HSD, array export)? | [classify](commands/classify.md) |
| Which haplogroups are the samples of a multi-sample VCF, FASTA or HSD? | [classify](commands/classify.md) |
| Is this ancient DNA? Which `--damage-filter` and `--library-type` should I use? | [damage](commands/damage.md), then [classify](commands/classify.md) |
| What is in this file: format, samples, coverage, depth? Or in this tree file? | [info](commands/info.md) |
| Classify against the mitoLeaf tree | [download](commands/download.md), then [classify](commands/classify.md) `--tree-type mitoleaf` (the pinned tree in the data directory) or `--tree-type mitoleaf --tree FILE` |
| Which version and bundled trees are installed? | [version](commands/version.md) |
| Install this skill for Claude Code | [install-skill](commands/install-skill.md) |

## Python

[python-api.md](python-api.md): every public name of `import evehap`, and how to get the
same call as `classify`.

## Global options

Global options go before the command: `evehap --debug classify sample.bam`.

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--debug` | flag | off | Print the traceback of every error as well as its one-line message. Use it to report a bug. |
| `--version` | flag | off | Print `evehap, version X` and exit. |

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

## More

- [classify](commands/classify.md): input formats, every output field, warning codes and
  exit codes.
- [example-data.md](example-data.md): the files the `# runs` examples use.
- [empop-notation.md](empop-notation.md): how EMPOP and the ISFG guidelines write variants,
  mixtures, indels and ranges, and which of those forms eveHap's HSD input reads, refuses
  or misreads today. Read it before turning an EMPOP profile into an HSD line.

```bash
# runs
evehap --version
evehap info rCRS.fasta
evehap classify rCRS.fasta
```
