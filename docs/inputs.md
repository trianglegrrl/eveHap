# Supported Input Formats

| Format | Extensions | Description |
|--------|-----------|-------------|
| BAM/CRAM | `.bam`, `.cram` | Aligned sequencing reads |
| VCF | `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf` | Variant call format |
| FASTA | `.fasta`, `.fa`, `.fna`, `.fas`, `.fsa`, each also gzipped or bgzipped | Consensus sequences |
| HSD | `.hsd` | Haplogrep polymorphism format |
| Microarray | `.txt`, `.csv` | 23andMe, AncestryDNA raw data |

A compressed FASTA is named as `.fasta.gz`, `.fa.gz` and so on.

eveHap reads a `.txt` or `.csv` file, or one with another extension, to tell its format. It reads
an HSD, FASTA or VCF saved as `.txt` as what it is, and refuses a file that is none of these. It
refuses a SAM file, and prints the commands that convert it to an indexed BAM.

eveHap reads a FASTA compressed with gzip or bgzip as it reads the plain file, with the same
calls, rows and warnings. It tells the format of a file named `.gz`, or with another extension,
by its decompressed content.

eveHap reads a VCF compressed with `bgzip` or with plain `gzip`, with the same calls, rows and
warnings as the uncompressed file. It reads a gzip file from start to end as it is decompressed,
without writing a copy of it, and does not use an index found beside one. If the gzip data is
cut short or damaged, or the file cannot be read to its end, the file gets one failed row that
says so, and the run exits 1: no sample of it is called from the part that could be read.

Some gzip files that `gzip -dc` reads are refused, each with one failed row and no call:

| File | The row says | What to do |
|---|---|---|
| Zero bytes after the gzip data, as a copy from tape or in whole blocks leaves | "the gzip data is followed by zero bytes" | `gzip -dc FILE \| bgzip > bgzipped.vcf.gz` |
| A VCF compressed with gzip twice, a bgzipped VCF compressed again with gzip included | "the VCF is compressed with gzip twice" | `gzip -dc FILE > once.vcf.gz` |
| A gzip header of more than about 2,000 bytes (a stored file name or comment that long) | "not a VCF or BCF file, or its header is malformed or truncated" | `gzip -dc FILE \| bgzip > bgzipped.vcf.gz` |

One cut cannot be seen. A gzip file may hold several members one after another (`cat a.gz b.gz`,
or a tool that compresses in pieces), and nothing in it says how many there should be. A file
cut exactly where one member ends is a whole gzip file to every tool, `gzip -t` included, and
eveHap reads it as the shorter VCF it holds, as it reads an uncompressed VCF cut at the end of a
line. A file `bgzip` wrote ends with an empty block, so
eveHap refuses it when its end is missing: compress with `bgzip` where a transfer may be cut,
and check a download against its checksum. The same cut hides in a file that starts with a plain
gzip member and goes on in bgzip's blocks (a bgzipped file appended to a gzipped one): it is a
gzip file of several members, so one cut between two blocks reads as the shorter VCF.

A file compressed twice is not such a case. eveHap refuses it whatever it holds, so a bgzipped
VCF that lost its end and was then compressed again with gzip, which is sound gzip data, is one
failed row and not a call from the part that is left.

## Consumer-array exports

A consumer-array export may be tab- or comma-separated. Its mtDNA chromosome may be named `MT`,
`M`, `chrM`, `chrMT` or `26`, AncestryDNA's number for mtDNA. eveHap uses every probe, `i*` ids
included, except indel probes, whose genotype is `I` or `D`.

eveHap places the positions on rCRS by the coordinate table that most of the export's bases fit.
There are three tables:

- rCRS;
- the Yoruba sequence, which older 23andMe exports use (hg18 and hg19 chrM);
- the old 23andMe build-36 shift.

When it skips rows or reads half calls, eveHap reports on stderr the rows read, used and skipped,
by reason. When the positions fit another table, match rCRS poorly, or are too few to tell, it
reports the share of bases that match rCRS under each table.

## HSD

In an HSD file, a line starting with `#` is a comment and is skipped. So eveHap does not read a
sample whose id starts with `#`.

### `--notation phylotree|empop`

An HSD line does not say which notation it is written in, and two of them use the same letters
for different things. PhyloTree and Haplogrep write a transversion in lower case (`4763a`) and a
deletion with `d`. ISFG and EMPOP write a mixture of a base with a deletion in lower case
(`152c`), and use `D` for A, G or T.

- Without the option, eveHap reads a lower-case transversion as the firm base. Any other
  lower-case base is unclear and is not scored. `d` and `D` are a deletion. The row carries
  `HSD_LOWER_CASE` or `HSD_CAPITAL_D`, and stderr says once for the file what was done.
- `--notation phylotree` reads every base as firm whatever its case, and `d` and `D` as a
  deletion, with no warning. This is how Haplogrep reads the file.
- `--notation empop` reads a lower-case base as a mixture with a deletion, `D` as A, G or T, and
  `d` as that or a deletion. Each is a mixed site that is not scored. A range with `d`
  (`8281-8289d`) is refused aloud. The output is still written as Haplogrep writes it, and is
  not an EMPOP profile.

The option applies to every line of every HSD file in the run, and is recorded in the rows'
`options` as `notation=`. With any other input it exits 2. Two different tokens at one
position (`152C 152T`) are both kept under every reading, with `HSD_TWO_BASES`.
[notation.md](notation.md) has the table of every token and the sources.

### HSD lines are read as written

One sequence can be written several ways in a repeat: a lost AC unit as `513d 514d` or, as the
tree writes M30a's, as `513A 523d 524d`. eveHap reads an HSD line as written, as Haplogrep 3
does. It moves an insertion or deletion to the 3' end of its repeat in the rCRS, and reads the
tree's own spelling where the tree's mutations lie within a few bases of each other (`247d` as
`247A 249d`). It does not re-align the line any further. So a line that writes an insertion or
deletion another way than the tree does can miss that mutation and get a shallower call.

A FASTA record is different: eveHap aligns it itself, and in the length-variant regions
(the C tracts at 303-315 and 16184-16193, the AC repeat, the 9-bp repeat and seven more) it
spells the bases as the published alignment does, so a FASTA and an HSD line that an aligner
wrote from the same sequence can list those regions differently
([notation.md](notation.md#a-fastas-length-variant-regions)).

When eveHap finds that a line's insertion or deletion is the same bases as a spelling the tree
has, the row carries `HSD_UNALIGNED_INDEL`, and stderr names what was read and what the tree
writes. The call is the one made from the line as written. No warning does not mean that the
line is written as the tree writes it: eveHap warns only when the tree has exactly one such
spelling. [notation.md](notation.md#unaligned-indels) says how that is decided, and
[notation.md](notation.md#where-an-indel-is-written-3-and-phylogenetic-alignment) how the
repeat regions are written.

## VCF coverage: gVCF and callable regions

A plain VCF lists variants and never says which positions were sequenced. Two inputs say which
positions a VCF observes: a gVCF's reference blocks, and a BED given with `--callable-bed`.

### gVCF

A reference block is a record with INFO `END` whose ALTs are only `<NON_REF>` (GATK) or `<*>`
(DeepVariant, bcftools), or that has no ALT (Strelka2).

A block observes POS to END as the reference for a sample whose genotype there is a reference
call (`0/0`, `0`) with evidence. A block whose least depth or `GQ` is 0 observes nothing. The
least depth is FORMAT `MIN_DP`, else `DP`. With neither depth in FORMAT, eveHap reads a one-sample
file's INFO `MIN_DP` (or `MinDP`), as `bcftools call --gvcf` writes it. Any other `GQ` or depth
counts: eveHap applies no `GQ` or depth threshold to any VCF record.

A record where the sample has a genotype observes its REF's positions. It observes a reference
call there only with the same evidence as a block. This matters in a gVCF merged from several
samples, which gives a sample with no reads a `0/0` on another sample's variant record. A
no-call, a mixed site or two disagreeing records there stay unobserved, as in any VCF.

- **Filters.** eveHap skips a block whose FILTER is not `PASS`, unless `--include-filtered` is
  given. `--include-filtered` with an input that is not a VCF exits 2: only a VCF has a FILTER
  column.
- **Which files are gVCFs.** A file is a gVCF when any of its mtDNA records is a reference block.
  Its header does not decide, so eveHap reads a VCF joint-called from gVCFs as a plain VCF,
  although it keeps their header lines.
- **Several samples.** In a multi-sample gVCF, each sample's own genotype in a block decides.
- **Coverage.** The coverage is the share of positions observed, less the no-calls and mixed
  sites. A gVCF that observes nothing of a sample gives `NA` with `NO_DATA`.

Details: once eveHap has read a block, it refuses a block whose END is not a position from its
POS to 16569. Before that, such a record is no block, so eveHap never refuses a plain VCF for its
END.

### `--callable-bed FILE`

`--callable-bed` is for VCF input only; with any other input it exits 2. The BED's intervals on a
contig named as the mtDNA (`chrM`, `MT`, `NC_012920.1` and the other rCRS names) are the positions
observed. They are 0-based and end-exclusive, as BED is.

- eveHap skips lines on other contigs unread, so you can give a genome-wide BED. It skips a header
  line and empty intervals too. Fields may be separated by tabs or spaces.
- It refuses, with exit 2, a BED with no mtDNA interval. It also refuses an interval that
  reaches past 16569, as one on hg19's 16,571-base chrM can, or across the origin. Give an
  interval across the origin as two, split at the origin.
- It does not score or report calls, mixed sites and insertions outside the BED.
- The BED applies to every sample of every VCF in the run.
- With a gVCF, a position must be in a block or record, and in the BED.

A sample may have no call in the BED that observes its position. Such a call is an ALT, or the
reference with evidence; a half call such as `./1`, a mixed site or a `0/0` with no reads does
not count. That sample is still `NA` with `NO_CALLED_RECORDS`: the BED says where calls can be
trusted, not that the sample was sequenced.

### Deletions at the edge

eveHap moves a deletion to its 3'-most placement only across observed positions. So a deletion at
the edge of what the blocks or the BED observe stays where it was written. One at 16569 moves
across the origin only when positions 1 onwards are observed.
