# Method

## Scoring and back-off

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
