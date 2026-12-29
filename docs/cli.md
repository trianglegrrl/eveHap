# Command line

Every command and option, with examples. `evehap <command> --help` prints the same options. The
agent skill gives the short form, one page per command, in
[evehap/skill/commands/](../evehap/skill/commands/).

## Examples

```bash
# Classify with the bundled rCRS tree (the default; no download needed)
evehap classify sample.bam

# The same with the bundled RSRS tree
evehap classify sample.bam --tree-type rsrs

# One sample of a multi-sample VCF
evehap classify samples.vcf.gz --sample-id HG00096

# Several files, written to one TSV file
evehap classify *.bam -o results.tsv

# The same, and the rows as JSON too, from one run
evehap classify *.bam -o results.tsv --json-output results.json

# Ancient DNA, ignoring likely damaged bases at read ends
evehap classify ancient.bam --tree-type rsrs --damage-filter

# Download the mitoLeaf tree and the other resources
evehap download --outdir ./evehap_data/

# Measure ancient DNA damage
evehap damage ancient.bam

# Show the version and the bundled resources
evehap version
```

## classify

Classify the samples in one or more input files.

```bash
evehap classify [OPTIONS] INPUT_FILES...

Options:
  --tree-type [rcrs|rsrs|rcrs17|mitoleaf]
                                  Tree: rcrs (rCRS-rooted Forensic Update, as in Haplogrep 3), rsrs
                                  (RSRS-rooted), rcrs17 (PhyloTree Build 17, rCRS-rooted) or
                                  mitoleaf (a downloaded tree, given with --tree)  [default: rcrs]
  --format [auto|bam|vcf|fasta|hsd|microarray]
                                  Input format. auto goes by the extension, and reads a .txt, .csv
                                  or unknown file to tell its format. A FASTA may be compressed with
                                  gzip or bgzip  [default: auto]
  -o, --output FILE               Output file; its directory must exist  [default: standard output]
  --output-format [json|tsv|text]
                                  Output format  [default: tsv]
  --json-output FILE              Also write the rows as JSON to this file, from the same run,
                                  beside the --output-format output; its directory must exist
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
  --include-filtered              VCF only: also read records whose FILTER is not PASS (skipped by
                                  default); refused for any other input
  --callable-bed FILE             VCF only: a BED of the positions the calls cover (callable
                                  regions). Only these positions are observed, as the reference
                                  where no record says otherwise; calls outside them are not scored,
                                  and the coverage is measured. A gVCF's reference blocks need no
                                  BED
  --workers INTEGER RANGE         Processes that read and classify a multi-sample VCF's samples, 64
                                  samples at a time; the output is that of one. Other inputs are
                                  read by one process  [default: 1; x>=1]
  -q, --quiet                     Print no progress lines (errors and warnings are still printed)
  --help                          Show this message and exit.
```

`--json-output FILE` also writes the rows as JSON, from the same run. `-o results.tsv
--json-output results.json` gives, byte for byte, the two files that a TSV run and a JSON run
give, and classifies each sample once. The main output keeps its `--output-format` and may be
standard output.

eveHap exits 2 when `-o` or `--json-output` names an input, or when both name one file. It also
refuses `-`, which would be a file named `-`. For standard output, leave `-o` out.

An option that would do nothing for an input is refused with exit 2 before any input is read, and
the message names the input and its format. The read options (`--damage-filter`, `--library-type`,
`--min-depth`, `--min-major-fraction`) need BAM or CRAM; `--include-filtered` and
`--callable-bed` need a VCF; `--sample-id` needs a VCF, HSD or FASTA. One input the option cannot
use refuses the whole run, so a batch of mixed formats gives each format's options in a run of its
own.

`--top-n` sets how many alternatives a JSON row lists in `alternative_haplogroups`. These are
the best-scoring nodes other than the call, best first. Scores within 1e-9 of each other count as
tied, and eveHap orders tied nodes by evidence, then path length, then name. TSV and text output
list no alternatives, so `--top-n` exits 2 without `--output-format json` or `--json-output`.

`--tree-type` chooses the tree. `rcrs`, the default, `rsrs` and `rcrs17` (PhyloTree Build 17
on rCRS) are bundled; `mitoleaf` reads the downloaded mitoLeaf tree given with `--tree`. Without
`--tree-type`, eveHap reads a `.json` `--tree` as mitoLeaf. A `--tree` file that is the bundled Build 17 rCRS
tree, read as another `--tree-type`, is scored with that type's weights; eveHap warns and names
`--tree-type rcrs17`, and the exit code does not change. [Phylogenetic trees](method.md#phylogenetic-trees) describes each tree and
the names it produces.

eveHap prints each error as one line on stderr. The line names the file, and the line, record
or sample where one applies. It says what eveHap expected and what to do: where an option or
command fixes it, it names that:

```text
  Error: reads.bam: the file has no index, so the reads on 'MT' cannot be fetched; index it with samtools index reads.bam and run again
```

For a bug report, give `--debug` before the command, and eveHap prints each error's traceback
too:

```bash
evehap --debug classify sample.bam
```

## download

Download the mitoLeaf tree and its tables. The reference sequences are bundled, not downloaded.

```bash
evehap download [OPTIONS]

Options:
  -o, --outdir PATH               Directory to save the files in; created if missing  [required]
  --category [all|reference|phylotree]
                                  Download only the resources of this category; reference is
                                  refused: the reference sequences are bundled. Refused with
                                  --resource or --list  [default: all]
  --resource TEXT                 Download only this resource (repeat for more; --list names them)
  --force                         Download again a file that is already there (refused with --list
                                  or --check-updates)
  --check-updates                 Say which files in --outdir are missing or not the pinned ones,
                                  and whether upstream serves a different file; download nothing.
                                  Exits 1 if upstream cannot be checked
  --list                          List the resources, marking those already in --outdir; refused
                                  with any option but --outdir
  --help                          Show this message and exit.
```

The rCRS and RSRS reference sequences are bundled, and `evehap version` prints where. `download`
fetches neither. `--category reference`, `--resource rcrs` and `--resource rsrs` are usage
errors: they exit 2 and name the bundled files.

An option that another makes do nothing is a usage error too (exit 2): `--list` with
`--category`, `--resource`, `--force` or `--check-updates`; `--check-updates` with `--force`;
`--resource` with `--category`.

`download` checks each file before it saves it. Every resource comes from a fixed URL, and the
file must have the sha256 and size eveHap records for it. `download` refuses a reply that is:

- cut short or empty;
- not in the file's format, such as an HTML error page;
- not the recorded file.

A refused reply leaves no file, and the refusal names the resource and both sha256s. A failed
resource does not stop the others; at the end, `download` names the ones that failed and exits 1.
It downloads again a file in `--outdir` that is not the recorded one.

`--check-updates` says whether each file in `--outdir` is the pinned one. It also compares the
pin with what mitoLeaf serves today (forensicgenomics.github.io/mitoLeaf), and answers `the same
file` or `a different file (sha256 ...)`. eveHap does not download a different file until a
release pins it. `--check-updates` says it could not check, says why, and exits 1 when mitoLeaf:

- cannot be reached;
- answers with an HTTP error;
- sends a body that is not the file.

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

## info

Show an input file's format, sample count, coverage, depth and differences from rCRS. Given a
tree file, `info` shows the tree's haplogroup and poly counts and its root. When eveHap cannot
infer the root of a PhyloTree XML tree, state it with `--root rcrs` or `--root rsrs`.

```bash
evehap info sample.bam
```

## damage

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

`damage` counts C to T changes at the 5' end of reads. At the 3' end it counts G to A changes
for a double-stranded library, or C to T changes for a single-stranded one. It subtracts the rate
inside reads, which is the background of true variants and errors. For each of the first five
positions from each end, it prints the rate, a 95% interval and the counts. Then it gives a
verdict:

- `damage patterns suggest ANCIENT DNA`: the excess at either end is above 3% with 95% confidence.
- `no terminal damage detected`: the excess is below 3% at every end, with at least 50 bases
  measured. A UDG-treated ancient library shows no terminal damage either.
- `too few reads, or rates too uncertain, to decide`: otherwise.

It also says which library type the damage fits, from the changes only one type makes, or
"cannot tell". This never changes `--library-type`. `--output-format json` gives both library
models and the `classify` options that `damage` suggests. `damage` exits 1 if it could measure
nothing.

## version

Show the version, the package directory, the bundled trees and references with their sizes, the
source of each bundled data file, the downloadable resources, and example commands. The full
notices are in `evehap/data/NOTICE`.

```
$ evehap version
eveHap v<version>
Package directory: /path/to/evehap

Bundled resources (offline-ready):

  Phylotrees:
    ✓ --tree-type rsrs  (tree-rsrs.xml, 1837.7 KB)
    ✓ --tree-type rcrs  (tree-rcrs.xml, 2369.2 KB)
    ✓ --tree-type rcrs17  (tree-rcrs17.xml, 1903.6 KB)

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
