# Supported Input Formats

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

## VCF coverage: gVCF and callable regions

- **gVCF.** A reference block is a record whose ALTs are only `<NON_REF>` (GATK) or `<*>`
  (DeepVariant, bcftools), or that has no ALT (Strelka2), with INFO `END`. It observes POS to END as
  the reference for a sample whose genotype there is a reference call (`0/0`, `0`) with evidence: a
  block whose least depth (FORMAT `MIN_DP`, else `DP`) or `GQ` is 0 observes nothing. With neither
  depth in FORMAT, a one-sample file's INFO `MIN_DP` (or `MinDP`) is read, as `bcftools call --gvcf`
  writes it. Any other `GQ` or depth counts: eveHap applies no `GQ` or depth threshold to any VCF
  record. A record the sample has a genotype at observes its REF's positions, a reference call there
  only with the same evidence (a gVCF merged from several samples gives a sample with no reads a
  `0/0` on another sample's variant record); a no-call, a mixed site or two disagreeing records
  there stay unobserved, as in any VCF. A block whose FILTER is not `PASS` is skipped unless
  `--include-filtered`. A file is a gVCF when any of its mtDNA records is a reference block; its
  header does not decide, so a VCF joint-called from gVCFs, which keeps their header lines, is read
  as a plain VCF. In a multi-sample gVCF each sample's own genotype in a block decides. The coverage
  is the share of positions observed, less the no-calls and mixed sites; a gVCF that observes
  nothing of a sample gives `NA` with `NO_DATA`. Once a block has been read, a block whose END is
  not a position from its POS to 16569 is refused; before that, such a record is no block, so a
  plain VCF is never refused for its END.
- **`--callable-bed FILE`**, for VCF input (refused, exit 2, with any other input). Its intervals
  (0-based, end-exclusive, as BED is) on a contig named as the mtDNA (`chrM`, `MT`, `NC_012920.1`
  and the other rCRS names) are the positions observed. Lines on other contigs are skipped unread,
  so a genome-wide BED can be given, and so are a header line and empty intervals; fields may be
  separated by tabs or spaces. A BED with no mtDNA interval, or with one reaching past 16569 (hg19's
  chrM has 16,571 bases) or across the origin (give it as two, split at the origin), is refused,
  exit 2. Calls, mixed sites and insertions outside the BED are not scored or reported. The BED
  applies to every sample of every VCF in the run. A sample with no call in the BED that observes
  its position (an ALT, or the reference with evidence; not a half call such as `./1`, a mixed site
  or a `0/0` with no reads) is still `NA` with `NO_CALLED_RECORDS`: the BED says where calls can be
  trusted, not that the sample was sequenced. With a gVCF, a position must be in a block or record
  and in the BED.

Deletions are moved to their 3'-most placement only across observed positions, so a deletion at the
edge of what the blocks or the BED observe stays where it was written, and one at 16569 moves across
the origin only when 1 onwards are observed.
