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

# Download the mitoLeaf tree and the other resources, then classify on that tree
evehap download
evehap classify sample.bam --tree-type mitoleaf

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
                                  mitoleaf (a downloaded mitoLeaf tree: the --tree file, else the
                                  pinned tree in the data directory)  [default: rcrs]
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
                                  mitoLeaf JSON. A file name that is not a path here is looked for
                                  in the data directory (evehap download)
  --weights TEXT                  With --tree: the tree's own weights file (Haplogrep's format: a
                                  mutation, a tab and a weight from 1 to 10 on each line), or 'none'
                                  to weigh every mutation the same. Default: the weights evehap
                                  download saved with the tree, else those of --tree-type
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
  --notation [phylotree|empop]    HSD only: the notation the polymorphisms are written in.
                                  phylotree: a base is firm whatever its case, and d or D is a
                                  deletion (as Haplogrep reads). empop: ISFG and EMPOP notation,
                                  where a lower-case base is a mixture with a deletion, D is A, G or
                                  T and d is that or a deletion; each is a mixed site that is not
                                  scored. Without it: a lower-case transversion is firm, any other
                                  lower-case base is not scored, d and D are a deletion, and a
                                  warning says so. Refused for any other input
  --workers INTEGER RANGE         Processes that read and classify the inputs: a multi-sample VCF's
                                  samples 512 at a time, a FASTA's records or an HSD file's rows 32
                                  or fewer at a time, any other file whole. The output is that of
                                  one process. A process takes about a second to start and about 150
                                  MB, so do not reach for every core: 2,534 samples on a 44-core
                                  machine ran fastest on about 20, and 4 to 8 gave most of the gain
                                  [default: 1; x>=1]
  -q, --quiet                     Print no progress lines (errors and warnings are still printed)
  --help                          Show this message and exit.
```

`--workers N` classifies in N processes, and the output is that of one. Each worker takes
about a second to start and about 150 MB, so on a big machine do not give it every core: for a
file of a few thousand samples the best count is below the core count. Measured on a 44-core
machine (2,534 samples of the 1000 Genomes Project, the rCRS tree, median of 3 runs; memory
is the proportional set size summed over the processes):

| Workers | FASTA, 2,534 records | One HSD file, 2,534 rows | Memory, FASTA, all processes |
|---|---|---|---|
| 1 | 51.86 s | 19.98 s | 162 MB |
| 4 | 15.85 s | 7.22 s | 650 MB |
| 8 | 9.91 s | 5.21 s | 1.2 GB |
| 20 | 6.58 s | 4.00 s | 2.9 GB |
| 44 | 7.97 s | 5.74 s | 6.3 GB |

44 workers were slower than 20, and 4 to 8 already gave most of the gain. The 50 outputs were
the same bytes. Other machines and other sizes of file were not measured.

If the run's own process is killed (`kill PID`), its workers notice and end by themselves,
and nothing is left in the temporary directory. A worker that ends so has exit status 1,
which is the worker's and not the command's: the command has ended by its signal, and the
exit codes `evehap classify --help` lists are all it ever exits with.

`--json-output FILE` also writes the rows as JSON, from the same run. `-o results.tsv
--json-output results.json` gives, byte for byte, the two files that a TSV run and a JSON run
give, and classifies each sample once. The main output keeps its `--output-format` and may be
standard output.

eveHap exits 2 when `-o` or `--json-output` names an input, or when both name one file. It also
refuses `-`, which would be a file named `-`. For standard output, leave `-o` out.

An option that would do nothing for an input is refused with exit 2 before any input is read, and
the message names the input and its format. The read options (`--damage-filter`, `--library-type`,
`--min-depth`, `--min-major-fraction`) need BAM or CRAM; `--include-filtered` and
`--callable-bed` need a VCF; `--notation` needs an HSD file; `--sample-id` needs a VCF, HSD or
FASTA. One input the option cannot
use refuses the whole run, so a batch of mixed formats gives each format's options in a run of its
own.

`--top-n` sets how many alternatives a JSON row lists in `alternative_haplogroups`. These are
the best-scoring nodes other than the call, best first. Scores within 1e-9 of each other count as
tied, and eveHap orders tied nodes by evidence, then path length, then name. TSV and text output
list no alternatives, so `--top-n` exits 2 without `--output-format json` or `--json-output`.

`--tree-type` chooses the tree. `rcrs`, the default, `rsrs` and `rcrs17` (PhyloTree Build 17
on rCRS) are bundled; `mitoleaf` reads a downloaded mitoLeaf tree: the `--tree` file, or without
`--tree` the pinned tree in the data directory ([download](#download); exit 3 if it is not there). Without
`--tree-type`, eveHap reads a `.json` `--tree` as mitoLeaf. A `--tree` file that is the bundled Build 17 rCRS
tree, read as another `--tree-type`, is scored with that type's weights; eveHap warns and names
`--tree-type rcrs17`, and the exit code does not change. [Phylogenetic trees](method.md#phylogenetic-trees) describes each tree and
the names it produces.

`--weights PATH` scores a PhyloTree XML `--tree` with its own weights file, as Haplogrep 3
tree packages ship one (`weights.txt` beside `tree.xml`); `--weights none` scores it with
every mutation weighing the same. Without `--weights`, a tree that `evehap download` saved
from an archive together with its `weights.txt` is scored with those weights; any other tree
file is scored with the weights of its `--tree-type`, which were made for another tree, and
eveHap warns of that (a `weights.txt` lying beside the tree is named in the warning, not
read). The file is checked before anything is scored, and a file that fails exits 3 with no
row written:

- at most 16 MiB of UTF-8 text; blank lines and lines starting `#` are skipped;
- each other line is a mutation, a tab and a weight; further columns are ignored;
- a mutation is spelled as Haplogrep's files spell one (`73G`, `8281d`, `573.XC`, `455.1T`,
  `152C!`), at a position from 1 to 16569;
- a weight is a number from 1 to 10; a mutation may not have two weights;
- at least one line must name a mutation of the tree.

A mutation of the tree without a line weighs 5.0. eveHap counts those, and the lines that
name no mutation of the tree, in one warning on stderr, under `-q` too: a tree's own file has
none of the first. The file scores every row, reads below 5x mean depth included: the 5x
floor of the mitoLeaf and rsrs weights does not apply, because it was measured for weights
eveHap makes itself and nothing is measured for a file it is given (Haplogrep's own files
for the bundled trees score reads of any depth too). The file is read once: the check, the
row's `weights_sha256` and the scores all come from the same bytes. The row's
`weights_sha256` is the file's and its `options` holds `weights=` and the path (`none` for
none). `--weights` without `--tree`, or with a mitoLeaf tree, is a usage error (exit 2).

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

Download the mitoLeaf tree and its tables, the mitoLeaf tree at another version, or a tree file
from a URL. The reference sequences are bundled, not downloaded.

```bash
evehap download [OPTIONS]

Options:
  -o, --outdir PATH               Directory to save the files in; created if missing  [default: the
                                  data directory, $EVEHAP_DATA_DIR or ~/.local/share/evehap]
  --category [all|reference|phylotree]
                                  Download only the resources of this category; reference is
                                  refused: the reference sequences are bundled. Refused with
                                  --resource or --list  [default: all]
  --resource TEXT                 Download only this resource (repeat for more; --list names them)
  --tree-version pinned|latest|COMMIT
                                  The mitoLeaf tree to download: the pinned one, checked against its
                                  recorded sha256; or the tree at the latest or a named mitoLeaf
                                  commit, which is not verified, can move calls, and is saved under
                                  its own name with a manifest  [default: pinned]
  --url URL                       Download one tree file from this https URL in place of the
                                  mitoLeaf files: PhyloTree XML (.xml), mitoLeaf JSON (.json), or a
                                  .zip archive holding one
  --sha256 HEX                    With --url: the sha256 the downloaded file must have; without it
                                  the file is not verified
  --name NAME                     With --url: the file name to save the tree under, ending .xml or
                                  .json  [default: from the URL]
  --member NAME                   With --url of a .zip archive: the tree's name in the archive
                                  [default: its one tree.xml, .xml or .json file]
  --force                         Download again a file that is already there (refused with --list
                                  or --check-updates)
  --check-updates                 Say which files in --outdir are missing or not the pinned ones,
                                  and whether upstream serves a different file; download nothing.
                                  Exits 1 if upstream cannot be checked
  --list                          List the resources, marking those already in --outdir, and the
                                  trees there; refused with any option but --outdir
  --help                          Show this message and exit.
```

The rCRS and RSRS reference sequences are bundled, and `evehap version` prints where. `download`
fetches neither. `--category reference`, `--resource rcrs` and `--resource rsrs` are usage
errors: they exit 2 and name the bundled files.

An option that another makes do nothing is a usage error too (exit 2): `--list` with any option
but `--outdir`; `--check-updates` with `--force`; `--resource` with `--category`.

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

### The data directory

Without `--outdir`, `download` writes to the data directory, and `classify` looks there for a
tree named without its path. It is `$EVEHAP_DATA_DIR`; else `$XDG_DATA_HOME/evehap`; else
`~/.local/share/evehap` (`%LOCALAPPDATA%\evehap` on Windows).

```bash
evehap download                                   # the pinned mitoLeaf files
evehap classify sample.bam --tree-type mitoleaf   # reads mitoleaf_tree.json there
evehap classify sample.bam --tree NAME            # any tree file there, by its file name
evehap download --list                            # what is there, with each tree's sha256 and source
```

- `--tree-type mitoleaf` without `--tree` reads the pinned tree, `mitoleaf_tree.json`, and no
  other. If it is missing, `classify` exits 3 and names the `download` command; other mitoLeaf
  versions in the directory are listed, never picked. A file of that name whose sha256 is not
  the pinned one is refused too (exit 3; `evehap download --resource mitoleaf-tree --force`
  fetches the pinned tree again). Given as `--tree PATH`, such a file is read with a warning.
- `--tree NAME` is looked up there only when `NAME` is not an existing path and has no directory
  part. An existing path always wins.
- Unless `-q`, stderr says which file was found. The rows are those of the same run given
  `--tree` with that path: `tree` holds the path and `tree_sha256` the file's sha256.
- A container may have no home directory. Set `EVEHAP_DATA_DIR`, or give `--outdir` and
  `--tree PATH`; the Nextflow and Snakemake pipelines take the tree as a path, as before.

### Another mitoLeaf version

`--tree-version latest` or `--tree-version COMMIT` (7 to 40 hex digits) downloads the tree, and
only the tree, as mitoLeaf has it at that commit. `latest` and a short commit are resolved to a
full commit through the GitHub API.

```bash
evehap download --tree-version latest
evehap classify sample.bam --tree mitoleaf_tree.0a1b2c3d4e5f.json
```

- A commit that is the pinned one is downloaded and checked as the pinned file.
- Any other is saved as `mitoleaf_tree.<first 12 digits of the commit>.json`, never as
  `mitoleaf_tree.json`. eveHap records no checksum for it: stderr says it is not verified, and
  the commit and the sha256 of what was fetched are printed and written to a manifest,
  `<file>.manifest.json`, beside the file.
- **Another version can move calls.** eveHap's mitoLeaf reader and its accuracy were measured
  on the pinned tree only. Before a tree is kept, eveHap loads it whole; a version it cannot
  read is refused and nothing is saved. On 2026-12-29 the pinned commit was mitoLeaf's latest,
  and every earlier version tried was refused for a poly spelling (`5899.1-`) the reader does
  not know.
- `classify` says on stderr which commit a tree with a manifest is, and warns, under `-q` too,
  when the file is no longer the one that was downloaded.

### A tree from a URL

`--url` downloads one tree file: PhyloTree XML (`.xml`), mitoLeaf JSON (`.json`), or a `.zip`
archive holding one.

```bash
evehap download --url https://example.org/tree.zip --sha256 HEX
evehap classify sample.bam --tree tree.xml --tree-type rcrs
```

- Only `https`, with no user name or password; a redirect is followed only to `https`.
- The file is saved as `--name`, else under the last part of the URL's path, with any character
  outside letters, digits, `.`, `_` and `-` made `_`. The name never comes from the server. It
  must end `.xml` or `.json`, and names starting `mitoleaf_` are eveHap's own.
- At most 64 MiB (32 MiB for JSON). From an archive the tree is read, in memory: `--member`,
  else its only `tree.xml`, else its only `.xml` or `.json` file. Nothing is unpacked or run. A
  member compressed other than by deflate (bzip2, LZMA) is refused: unpack it yourself.
- The `weights.txt` in the same directory of the archive as an XML tree, as Haplogrep 3 tree
  packages have it, is saved beside the tree as `<tree name without .xml>.weights.txt`, and
  the manifest records it (`weights_file`, `weights_member`, `weights_sha256`). It is checked
  as `classify --weights` checks a file, and an archive whose weights fail is not saved.
  `classify --tree` then scores the tree with it; if the file is gone or has another sha256
  than the manifest records, `classify` exits 3 rather than score with other weights.
- With `--sha256`, the downloaded file (the archive, if it is one) must have it, or nothing is
  saved. Without it, stderr says the file is not verified. The sha256 is printed either way and
  written to the manifest, with the URL (without its query string, which may hold a token).
- A file already there is kept, and reported as there, only when the command asks for what its
  manifest records: the same URL, query string included (recorded as a hash), the same
  `--member` or none, and the same `--sha256` if one is given. Otherwise the download exits 1,
  says what is there, and replaces it only with `--force`.
- An XML tree saved without weights (a `.xml` URL, or an archive with no `weights.txt`
  beside the tree) is scored with the weights of `--tree-type` (`rcrs`, `rsrs` or `rcrs17`),
  and `classify` warns of that on stderr, under `-q` too: give its weights file with
  `--weights`. `--root rsrs` states an RSRS root eveHap cannot
  infer. eveHap has not measured its accuracy on any tree but the bundled ones and the pinned
  mitoLeaf tree.
- The tree's licence is yours to keep: read it before you download, and before you share
  anything made with the tree.

Usage errors (exit 2): `--url` with `--tree-version`, `--category`, `--resource` or
`--check-updates`; a `--tree-version` other than `pinned` with `--category`, `--resource` or
`--check-updates`; `--sha256`, `--name` or `--member` without `--url`; a value that is not a
commit, a sha256, an https URL or a safe file name.

**Resources**

| Resource | Source | Description |
|----------|--------|-------------|
| `mitoleaf-tree` | [github.com/forensicgenomics/mitoLeaf](https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/25b60760d4a58e6f13172d4cf1b01c9750104d01/docs/data/tree.json), at commit 25b6076 | Complete phylotree in JSON format (~15MB) |
| `mitoleaf-motifs` | [github.com/forensicgenomics/mitoLeaf](https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/25b60760d4a58e6f13172d4cf1b01c9750104d01/docs/data/hgmotifs.json), at commit 25b6076 | Haplogroup defining mutations |
| `mitoleaf-representatives` | [github.com/forensicgenomics/mitoLeaf](https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/25b60760d4a58e6f13172d4cf1b01c9750104d01/docs/data/mito_representatives.csv), at commit 25b6076 | Representative sequences per haplogroup |

```bash
# Download all resources into the data directory
evehap download

# Download all resources into a directory of your choice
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
