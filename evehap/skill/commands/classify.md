# evehap classify

Call the mtDNA haplogroup of every sample of every input file: BAM, CRAM, VCF, FASTA, HSD
or a consumer-array export. One row per sample, in input order.

## Synopsis

```text
evehap classify [OPTIONS] INPUT_FILES...
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `INPUT_FILES` | path, one or more | required | Input files; each must exist. Formats may be mixed. A file that cannot be read gets one row with status `error`; the others still run. |
| `--tree-type` | choice: `rcrs`, `rsrs`, `rcrs17`, `mitoleaf` | `rcrs` | Which tree. `rcrs`: the bundled rCRS-rooted PhyloTree 17 Forensic Update (Haplogrep 3's default). `rsrs`: the bundled RSRS-rooted PhyloTree 17. `rcrs17`: the bundled rCRS-rooted PhyloTree Build 17 itself (Haplogrep 3's `phylotree-rcrs`), whose names most publications use. `mitoleaf`: the mitoLeaf JSON tree, which is not bundled (fetch it with [download](download.md)): the `--tree` file, or without `--tree` the pinned tree `mitoleaf_tree.json` in the data directory, and no other version; exit 3 if it is not there. Scored with weights derived from the tree's own branch counts (a mutation on many branches weighs less). A `.json` `--tree` without `--tree-type` is read as `mitoleaf`. |
| `--format` | choice: `auto`, `bam`, `vcf`, `fasta`, `hsd`, `microarray` | `auto` | Input format for every input. `auto` goes by extension, and reads a `.txt`, `.csv` or unknown file to tell. A FASTA may be compressed with gzip or bgzip. `bam` covers CRAM. |
| `--output`, `-o` | path | stdout | Write the rows to this file. Its directory must exist and be writable; an existing file is replaced (stderr says so, unless `-q`). An input, or `-` (leave `-o` out for stdout), is refused, exit 2. |
| `--output-format` | choice: `tsv`, `json`, `text` | `tsv` | `tsv`: a header and one row per sample. `json`: a list of objects, with the mutation lists and alternatives. `text`: a block per sample for reading. |
| `--json-output` | path | none | Also write the rows as JSON to this file, from the same run, beside the `--output-format` output (a file or stdout). Each file is byte for byte what a run of its format alone writes, and each sample is classified once. Its directory must exist; the `-o` file or an input is refused, exit 2. Interrupted, both get the rows finished. |
| `--tree` | text (path) | the bundled tree of `--tree-type` | A tree file to use instead: PhyloTree XML (scored with its own weights if `--weights` gives them or `evehap download` saved them with it, else with the `--tree-type`'s weights; then, unless the file is that type's bundled tree byte for byte, stderr warns of it, under `-q` too) or mitoLeaf JSON (weights derived from the tree; BAM/CRAM reads below 5x mean depth are scored unweighted, `UNWEIGHTED_LOW_DEPTH`). A file name that is not an existing path and has no directory part is looked for in the data directory (`$EVEHAP_DATA_DIR`, else `~/.local/share/evehap`); stderr says which file was found, and the row's `tree` is its full path. Missing: exit 3. |
| `--weights` | text (path, or `none`) | the weights `evehap download` saved with the tree, else the `--tree-type`'s | With a PhyloTree XML `--tree`: the tree's own weights file in Haplogrep's format (each line a mutation, a tab, a weight from 1 to 10; further columns ignored; `#` lines skipped), or `none` to weigh every mutation the same (`./none` for a file of that name). Checked whole before scoring: at most 16 MiB of UTF-8 text, every mutation spelled as Haplogrep spells one (`73G`, `8281d`, `573.XC`, `152C!`), no mutation with two weights, at least one line naming a mutation of the tree; a file that fails exits 3 and no row is written. Mutations of the tree without a line weigh 5.0; they, and lines naming no mutation of the tree, are counted in one stderr warning, under `-q` too. The file is read once (the check, `weights_sha256` and the scores come from the same bytes) and scores every row, reads below 5x included: the 5x floor of the mitoLeaf and rsrs weights does not apply to a file given. The row's `weights_sha256` is the file's (empty for `none`) and `options` holds `weights=PATH` or `weights=none`. Usage error (exit 2) without `--tree`, with a mitoLeaf tree, or empty. |
| `--root` | choice: `rcrs`, `rsrs` | inferred from the tree | With a PhyloTree XML `--tree`: the root its polys are written against. Without it the root is inferred, and a tree that does not show it (fewer than 10 substitutions that fit only one root, or more than 20% as many for the other) is refused with exit 3: pass `--root`. A stated root the tree's substitutions clearly contradict is refused too. Usage error (exit 2) without `--tree` or with a mitoLeaf tree. Recorded in the row's provenance options as `root=...`. |
| `--damage-filter` | flag | off | BAM/CRAM only: ignore read bases within 3 of a read end that may be ancient DNA deamination, in the read's own orientation: a T at the 5' end and an A at the 3' end (double-stranded), or a T at either end (`--library-type single-stranded`). Soft-clipped bases count as part of the read. At any distance from the end, a site's minority bases that are a damage-type change from its majority base are not counted either: C>T or G>A in the read's orientation (single-stranded: C>T only), so a T minority under a C majority or an A minority under a G majority (single-stranded: a T on forward reads, an A on reverse reads) is read as damage and the site as its majority base, whatever its share short of a tie (11 C and 9 T call C, double-stranded): heteroplasmy, a mixture or contamination there no longer shows as a mixed site or `HETEROPLASMY`. A C minority under a T majority, or a G under an A, stays a mixed site. Use it only on damaged libraries. Refused for other formats. |
| `--library-type` | choice: `double-stranded`, `single-stranded` | `double-stranded` when `--damage-filter` is given | What `--damage-filter` drops. Needs `--damage-filter`. `evehap damage` tells which one fits. |
| `--method` | text | `auto` | Scoring method: `kulczynski`, or `auto`, which is the same. `traversal` was removed in 1.0.0 and is refused. |
| `--min-depth` | integer, at least 1 | 1 (BAM/CRAM only) | Reads needed to call a position. Refused for formats without reads. |
| `--min-major-fraction` | number, above 0.5 up to 1.0 | 0.9 (BAM/CRAM only) | Share of reads the commonest base needs for a call. Below 1.0, one read disagreeing with all others is also tolerated from 4 reads up. A site not called is not scored; it is `HETEROPLASMY` when at least 10 reads deep with 3 minor-allele reads, else counted in `unresolved_mixed_sites`. Refused for formats without reads. |
| `--top-n` | integer, at least 1 | 4 | JSON output only: how many alternatives a row lists (`alternative_haplogroups`), the best-scoring nodes other than the call, best first; scores within 1e-9 of each other count as tied and are ordered by evidence, path length, then name. Needs `--output-format json` or `--json-output`; refused, exit 2, without either. |
| `--sample-id` | text | every sample | Classify only this sample of a multi-sample VCF, HSD or FASTA. Refused for BAM/CRAM and microarray input. |
| `--include-filtered` | flag | off | VCF only: also read records whose FILTER is not PASS. Refused, exit 2, when any input is not a VCF: no other format has a FILTER column. |
| `--callable-bed` | path | none | VCF only: a BED of the positions the calls cover. Only they are observed (the reference where no record says otherwise); calls outside them are not scored, and the coverage is measured. Refused, exit 2, with any other input, or a BED with no mtDNA interval. |
| `--notation` | `phylotree` or `empop` | none | HSD only: the notation the polymorphisms are written in. `phylotree`: a base is firm whatever its case, and `d` or `D` is a deletion, as Haplogrep reads. `empop`: ISFG and EMPOP notation, where a lower-case base is a mixture with a deletion, `D` is A, G or T and `d` is that or a deletion; each is a mixed site that is not scored. Without it, a lower-case transversion is firm, any other lower-case base is not scored, `d` and `D` are a deletion, and a warning says so (`HSD_LOWER_CASE`, `HSD_CAPITAL_D`). Refused, exit 2, when any input is not an HSD file. See `empop-notation.md`. |
| `--workers` | integer, at least 1 | 1 | Processes that read and classify the inputs: a multi-sample VCF's samples 512 to a unit, a FASTA's records or an HSD file's rows 32 or fewer to a unit, any other file (BAM, CRAM, array) whole. The rows, their order and stderr are those of one process; a run that is one unit (one BAM, a FASTA of one record, an HSD of one row, a VCF of 512 samples or fewer) is read by one process. With `--damage-filter` every file is a unit. Each worker takes about a second to start and about 150 MB, so the best count is below the core count for a file of a few thousand samples: 2,534 samples on a 44-core machine ran fastest on about 20 workers (FASTA 51.9 s on 1, 15.9 s on 4, 9.9 s on 8, 6.6 s on 20, 8.0 s on 44), and 4 to 8 already gave most of the gain. |
| `--quiet`, `-q` | flag | off | No progress lines on stderr (which tree and reference are used). Warnings and errors still print. |

## Input formats

`classify` tells the format from the extension, or from the content for `.txt`, `.csv` and
any other name. `--format` overrides it.

| Format | Extensions | Notes |
|--------|------------|-------|
| BAM, CRAM | `.bam`, `.cram` | Reads aligned to an rCRS-coordinate mtDNA contig (`chrM`, `MT`, `chrMT`, `M`, `NC_012920.1`, `rCRS`). One sample per file; read groups naming several samples are pooled (`POOLED_SAMPLES`). A read-group sample name that is a file name is kept and warned about (`SAMPLE_NAME_IS_FILE_NAME`). The genome is read as circular: bases aligned past 16569 (a read across the origin) are read at 1 onwards, and an indel that may be written on either side of the origin (`1d` is `16569d`) is read from those reads only. A contig of 16,569 bp is read, and CircularMapper's elongated rCRS too (16,569 + N bp, N from 10 to 16,568, before its RealignSAMFile step); positions past 16569 on it are 1 onwards. Reads wholly in its repeated first N bases (mapping quality 0) are read only from bwa's `XA`/`XT`/`X0` tags: aligned by minimap2, 1 to N stay unread. A contig of another length is refused, as is an `M5` that is not rCRS's (or the elongated rCRS's), and a rotated chrM (another origin) without an `M5` when over 25% of the 200 or more called positions differ from rCRS. Bases and reads below Q20 (base and mapping quality) are not counted. The only format with reads, so the only one `--damage-filter`, `--library-type`, `--min-depth` and `--min-major-fraction` accept. |
| VCF | `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf` | rCRS coordinates. Every sample, or one with `--sample-id`. Records whose FILTER is not PASS are skipped unless `--include-filtered`. A plain VCF's coverage is unknown (empty), even for an all-sites VCF; positions without a record are read as the reference. A gVCF (reference blocks: ALT `<NON_REF>`, `<*>` or none, with INFO `END`) observes its blocks and records only, and its coverage is measured; a block with `GQ` or least depth 0 observes nothing. `--callable-bed` does the same for a plain VCF. A compressed VCF must be bgzipped: one compressed with plain gzip is a failed row that gives the commands to compress it again. |
| FASTA | `.fasta`, `.fa`, `.fna`, `.fas`, `.fsa`, `.fasta.gz`, `.fa.gz`, `.fna.gz`, `.fas.gz`, `.fsa.gz` | One consensus sequence per record, each a sample; aligned to rCRS. Fragments are read only where they cover. A FASTA compressed with gzip or bgzip is read as the plain file, with the same calls and rows; under any other name (`.gz`, none) it is told by its decompressed content. A truncated or damaged one gets a failed row naming `gzip -t`. |
| HSD | `.hsd` | Haplogrep's format: id, range, haplogroup, then polymorphisms, tab-separated. A line starting with `#` is a comment. |
| Microarray | `.txt`, `.csv` | 23andMe, AncestryDNA and similar raw data. Only the mtDNA rows are read; an array has few mtDNA probes, so calls are shallow. |

A SAM file is refused with how to convert it to an indexed BAM.

## Inputs and outputs

Reads the inputs, the tree and its weights, and the reference. Writes the rows to stdout
or `--output`, and also as JSON to `--json-output` when given; progress, warnings and errors go to stderr, so stdout stays parseable.

TSV columns, in order: `input`, `sample_id`, `haplogroup`, `score`, `quality`, `coverage`,
`depth`, `method`, `tree`, `warnings` (`;`-separated codes), `status`, `error`,
`mixed_sites`, `unresolved_mixed_sites`, `low_depth_positions`, `damage_filtered`,
`damage_masked_bases`, `call_status`, `path_sites`, `path_observed`, `path_supporting`,
`path_conflicting`, `branch_sites`, `branch_observed`, `branch_supporting`,
`branch_conflicting`, `tied_nodes`, then the provenance: `evehap_version`, `tree_sha256`,
`weights_sha256`, `reference`, `reference_sequence`, `reference_md5`, `options`, then the
minor-allele summary: `minor_haplogroup`, `minor_support`, `minor_conflict`, `minor_verdict`,
`damage_removed_mixed_sites`.

The minor-allele summary (BAM/CRAM, and VCF with `AD` or a known caller's `AF`): the mixed
sites' minor alleles, read as one haplotype in place of the major ones, are classified when
3 or more have a base as the minor allele. `minor_verdict` is `second_haplotype` when that
call is neither the sample's call nor an ancestor of it and carries at least 3, and at least
75%, of the minor alleles (a second person's DNA, or heteroplasmy that follows a lineage);
`not_shown` otherwise; `too_few_sites` under 3; `not_measured` for FASTA, HSD, arrays and a
VCF sample without allele fractions (`AD`, or a known caller's `AF`), with mixed sites or
none; `error` if the summary itself failed (a bug, said on stderr). It never changes the
call. With `--damage-filter`, the damage-type minority bases (see docs/method.md, Minority
bases) are dropped as damage: `damage_removed_mixed_sites` counts the sites that lost their
mixed status that way, so a contaminant can go unseen.

JSON has the same fields (`coverage_fraction` for `coverage`, `mean_depth` for `depth`,
`confidence` as a second name for `score`, provenance as an object under `provenance`),
plus `expected_mutations`, `found_mutations`, `missing_mutations`, `extra_mutations`,
`alternative_haplogroups`, `backed_off_from`, `best_haplogroups`, `backed_off_to` and
`mixed_site_list` (each mixed site's position, alleles, major and minor allele, fractions and
depth; major, minor and fractions are null where the input only says which alleles are
present). `extra_mutations` lists the sample's private variants: substitutions, each deleted
position, and inserted bases (`10000.1C`), none from microarray input.

```text
input             sample_id  haplogroup  score  quality  coverage  ...  status  ...  call_status
rCRS.fasta        rCRS       H2a2a1      1.000  high     0.99994   ...  ok      ...  called
```

Exit codes: 0 every input and sample classified (an `NA` call is classified); 1 at least
one row has status `error`, or an unexpected error; 2 a usage error (a refused option
combination included); 3 the tree, weights or reference cannot be found or read (no row is written); 130
interrupted (the rows finished are written); 141 the output pipe closed early.

## Examples

```bash
# runs
evehap classify rCRS.fasta
```

```bash
# runs
evehap classify ERR1341839.chrM.bam --output-format text
```

```bash
# runs
evehap classify ERR1341839.chrM.bam --tree-type rsrs --damage-filter -o ancient.json --output-format json
```

```bash
# runs
evehap classify samples.vcf.gz samples.hsd genome_23andme.txt -q -o calls.tsv
```

```bash
# runs
evehap classify samples.vcf.gz samples.hsd -q -o calls.tsv --json-output calls.json
```

```bash
# runs
evehap classify rCRS.fasta --tree-type mitoleaf --tree mitoleaf_tree.json -q
```

```bash
# not run: needs your files
evehap classify cohort.vcf.gz --sample-id NA12878 --include-filtered
evehap classify ancient.bam --damage-filter --library-type single-stranded --min-depth 2
evehap classify *.bam --output-format json -o results.json
```

## Reading the result

- `status`: `ok` when the sample was classified, an `NA` call included; `error` when the
  input or sample could not be read, with the reason in `error` and the rest empty.
- `haplogroup`: the call. `NA` means no call; the warnings say why: `TOO_FEW_SITES` (fewer
  than 20 informative tree positions observed), `NO_SUPPORTED_NODE`, `NO_DATA`,
  `NO_MATCH`, `NO_CALLED_RECORDS`, `ROOT_TOO_DISTANT`.
- `score`: in [0, 1]; it ranks calls and is not a probability. It is the weighted
  Kulczynski similarity of sample and call (for a backed-off call, the share of its own
  branch's observed sites seen as expected), scaled by 0.7 below 50% coverage, 0.5 below
  25%, 0.3 below 10%.
- `quality`: `high` at a printed score of 0.9 or more, `medium` at 0.7 or more, `low`
  below. A call backed off to an ancestor, a partly shown root, or a call resting only on
  hotspot sites is capped at 0.899, so at most `medium`.
- `call_status`: `called` (the best-scoring haplogroup; or, with the warning
  `REFERENCE_HAPLOGROUP_FALLBACK`, the reference's own haplogroup H2a2a1 for a sample at
  most three private variants from rCRS, scored about 0.5 and `low`), `resolved_to_ancestor` (warning
  `BACKED_OFF`: the best-scoring haplogroup's own sites were not observed, or several
  tied; the call is the deepest ancestor the data supports; JSON `best_haplogroups` lists
  the tied best and `backed_off_from` where the back-off started) or `no_call`.
- `coverage`: the share of the 16,569 rCRS positions the input gives a base for (empty for
  any VCF); below 0.5 brings `LOW_COVERAGE`. `depth`: mean read depth, from
  the reads of a BAM/CRAM or a VCF's FORMAT `DP`; below 10 brings `LOW_DEPTH`.
- `path_observed / path_sites`: the share of the call's defining sites the input shows.
  `path_conflicting` or `branch_conflicting` above 0 means observed sites disagree with
  the call.
- `warnings`: every code is in the table below.

### Warning codes

| Code | Meaning |
|------|---------|
| `LOW_COVERAGE` | Coverage below 50% - the score is scaled down. |
| `LOW_DEPTH` | Mean read depth over the observed positions below 10x - single reads may be errors; low_depth_positions counts the positions read by fewer than 10 reads. |
| `HETEROPLASMY` | Sites where the reads disagree or a genotype has two alleles: a site not called was left out of classification, a called one with a minor allele was scored on its major allele. For reads, only sites at least 10 reads deep with at least 3 reads of the minor allele count (mixed_sites; shallower sites not called are unresolved_mixed_sites). |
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
| `HSD_LOWER_CASE` | A lower-case base in the HSD line was read by eveHap's default: unclear and not scored unless it is a transversion; --notation phylotree or empop reads one way. |
| `HSD_CAPITAL_D` | A capital D in the HSD line was read as a deletion; ISFG and EMPOP mean A, G or T by it; --notation phylotree or empop reads one way. |
| `HSD_TWO_BASES` | Two different tokens at one position of the HSD line were both kept: a state the called haplogroup expects counts for it; any other is listed as private, unless it is the rCRS base or an excluded hotspot. |
| `HSD_UNALIGNED_INDEL` | An insertion or deletion of the HSD line is written another way than the tree writes the same bases; the line is not re-aligned, so a mutation of the tree may go unmatched and the call be shallower. |
| `HSD_SKIPPED_POLYS` | HSD polymorphisms that could not be read, or lie outside 1-16569, were skipped. |
| `POOLED_SAMPLES` | The BAM/CRAM read groups name several samples: their reads were classified together as one, named after the file. |
| `SAMPLE_NAME_IS_FILE_NAME` | The BAM/CRAM read groups' sample name (SM) is a file name: it ends, in any case, in .fastq or .fq (alone or with .gz, .bz2 or .zst), .bam, .sam or .cram. sample_id is that name, as the file gives it; to report the sample, set SM in the read groups (samtools addreplacerg) and classify again, or rename sample_id in the output. |
| `ARRAY_SKIPPED_ROWS` | Array rows on the mtDNA chromosome whose position is not a number or lies outside 1-16569 were skipped (stderr says how many). |
| `ARRAY_HALF_CALLS` | Array genotypes with one base and one missing allele (A-, AN, G and 0) were read as the one base (stderr says how many). |
| `ARRAY_COORDINATES_SHIFTED` | The array export's mtDNA positions fit another sequence than rCRS (the Yoruba sequence of hg18 and hg19 chrM, in older exports) and were moved to rCRS (stderr names the table and the share of bases that match rCRS under each). |
| `ARRAY_COORDINATES_UNKNOWN` | The array export has too few mtDNA bases to tell whether its positions are on rCRS or the Yoruba sequence, and some lie at 310 or above, where the two differ: they were read as rCRS. |
| `ARRAY_REFERENCE_MISMATCH` | Fewer than 80% of the array export's mtDNA bases match rCRS under any known coordinate table: its positions or alleles may be on another reference or strand. |
| `TOO_FEW_SITES` | Too few informative tree positions observed - no haplogroup called. |
| `UNWEIGHTED_LOW_DEPTH` | Reads with a mean depth below 5x on a mitoLeaf tree: scored with every mutation weighing the same, not with the weights derived from the tree; weights_sha256 is empty on this row. A row no score decided (TOO_FEW_SITES, no data) does not carry it. |
| `LOW_DEPTH_WEIGHTS` | Reads with a mean depth below 5x on the rsrs tree: scored with Haplogrep's weights file as it is distributed (weights-rsrs.txt), not with the weights that follow the tree's branch counts; weights_sha256 on this row is that file's. A row no score decided (TOO_FEW_SITES, no data) does not carry it. |
| `ROOT_ASSUMED` | The tree has no node equal to the RSRS, so it was rooted at its top node; ancestors and back-off follow the file's own rooting. |
| `LIBRARY_MISMATCH` | With --damage-filter: the read-end damage fits the other library type than --library-type (see evehap damage); the filter used --library-type as given. |
| `ROOT_TOO_DISTANT` | The sample is on neither branch just below the root, but differs from the root, for the share of the genome it shows, at more sites than any branch of the tree changes: it is unlike any lineage the tree knows (an outgroup or archaic sequence, another species, a mixture) - no haplogroup called. |
| `DAMAGE_SUSPECTED` | Refused as too far from the root (ROOT_TOO_DISTANT), but at least 80% of the read sample's differences from the root are C>T or G>A, the changes ancient-DNA damage makes, and the run did not use --damage-filter: rerun with --damage-filter (and the matching --library-type). |
| `ROOT_PARTLY_SHOWN` | The call is the root, but only some of the sites that confirm it (sites of the branches just below it that their descendants keep) were observed: its score and quality are capped below high, as for a backed-off call. |
| `REFERENCE_HAPLOGROUP_FALLBACK` | The sample is the reference (rCRS) but for at most three private variants (extra_mutations), so the call is the reference's own haplogroup (H2a2a1), which expects no mutation: the best-scoring haplogroup and every ancestor of it were unsupported, and the reference's haplogroup passed the back-off's tests. Its score is about a half and its quality is never high; best_haplogroups names the haplogroups that ranked first. It means the input shows almost nothing but the reference: true of a sample near rCRS, and also of a partial sequence filled in with rCRS or a variant-only VCF of a few regions, which should be given --callable-bed so that only the positions it covers are read. |
| `NO_SUPPORTED_NODE` | No haplogroup on the best-scoring path has an observed defining site, or the path reached the root and it is not confirmed (fewer than two sites of a branch just below it, among those the branch's descendants keep, were observed in the root's state) - no haplogroup called. |

## Caveats

- Compare calls on one tree: the rCRS and RSRS trees name some haplogroups differently,
  and the mitoLeaf tree is larger.
- A shallow BAM gives a shallow call. Do not report a `low` quality call as a leaf.
- Run [damage](damage.md) on ancient samples before classifying them; without
  `--damage-filter`, deamination can pull the call to a wrong branch or to `NA` with
  `DAMAGE_SUSPECTED`.
- The read-only options (`--damage-filter`, `--library-type`, `--min-depth`,
  `--min-major-fraction`) are refused, exit 2, when any input is not BAM/CRAM.
- `--top-n` needs `--output-format json` or `--json-output`; TSV and text output list no
  alternatives.
- In an HSD file a sample id must not start with `#`: the line is a comment.
- A plain VCF's coverage is empty, an all-sites VCF's included (the text output says
  `not measured for VCF input`); positions without a record are read as the reference. A
  gVCF's reference blocks, or `--callable-bed`, measure it: positions outside them are
  unobserved, not the reference. A sample with no called record in the BED is still `NA`
  (`NO_CALLED_RECORDS`).
