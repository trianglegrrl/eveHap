# Method

How eveHap scores haplogroups and decides the call, the reference sequences it reads against, the
trees it uses, and how it filters ancient DNA damage. [DEVIATIONS.md](../DEVIATIONS.md) lists
every place where a call can differ from Haplogrep 3's by design.

## Scoring and back-off

eveHap scores each haplogroup by the Kulczynski measure, as Haplogrep 3 does. The score is the
mean of two weighted shares:

- the share of the haplogroup's expected mutations that the sample shows;
- the share of the sample's mutations that the haplogroup expects.

The tree's weights file weights each mutation, and rare mutations weigh more. A mitoLeaf tree has
no weights file, so there every mutation weighs the same.

The best-scoring haplogroup is not always the call. These rules decide what eveHap reports:

- **Own sites.** eveHap reports a haplogroup only when it observed a defining site of the
  haplogroup's own branch. The call backs off to the deepest ancestor the data support when the
  best-scoring haplogroup's own sites were not observed, or when several branches tie. The row
  then carries the warning `BACKED_OFF`, and the JSON names the haplogroup the back-off started
  from in `backed_off_from`.
- **Two sites at low depth.** In BAM or CRAM input, a haplogroup whose parent's own sites were all
  unobserved needs two observed sites of its own. Otherwise, at low depth, one wrong base on one
  read would be enough.
- **Conflicting ancestors.** eveHap reports no haplogroup below an ancestor whose own observed
  sites are all against it, when one of those sites changes on fewer than 10 branches of the
  tree. The call backs off above that ancestor.
- **Too little data.** With fewer than 20 informative tree positions observed, the row is `NA`
  with `TOO_FEW_SITES`. With no supported ancestor, it is `NA` with `NO_SUPPORTED_NODE`.
- **Hotspots.** A call whose own branch is supported only at hotspots is at most "medium". A
  hotspot is a site the tree changes on 20 or more branches, such as 16311C, 16189C, or H1's
  3010A on the rCRS tree. One wrong base at such a site moves the call to a twig that scores
  near 1.

`--method traversal` was removed in 1.0.0: it returned wrong haplogroups on error-free data.

### The root

The root is mt-MRCA on the rCRS tree and mtMRCA on the RSRS tree. eveHap reports it only when each
branch just below it, L0 and L1'2'3'4'5'6, has two sites observed in the root's state and none in
its own. Only the sites that the branch's descendants keep count. 182, 146, 11914, 263 and 12720
do not count, because many descendants carry them back in the root's state.

- A back-off that reaches an unconfirmed root gives `NA` with `NO_SUPPORTED_NODE`, and the JSON
  names the root in `backed_off_to`.
- A root shown at only some of those kept sites is at most "medium", with the warning
  `ROOT_PARTLY_SHOWN`.
- A confirmed root that differs from the sample at more than 33 sites per whole genome shown is
  `NA` with `ROOT_TOO_DISTANT`: the sample is an outgroup-like sequence.

33 is the most that any branch of either tree changes (31 on the rCRS tree, 33 on the RSRS tree).
The limit scales with the share of the genome shown, to the nearest whole site: 33 for a full
sequence, 17 for one with half its positions called.

Unfiltered damage can push a true root sample over that limit. So a BAM or CRAM sample refused as
too distant also carries `DAMAGE_SUSPECTED` when both hold:

- the run did not use `--damage-filter`;
- at least 80% of its differences from the root are C>T or G>A, the changes ancient-DNA damage
  makes.

Rerun such a sample with `--damage-filter`.

## Reference sequences

eveHap reads every input against rCRS, the Revised Cambridge Reference Sequence (GenBank
NC_012920.1). Positions and bases are rCRS's, whichever tree you use. Most BAM, VCF and FASTA
files are aligned to rCRS, and eveHap bundles it as `rCRS.fasta`.

RSRS, the Reconstructed Sapiens Reference Sequence, is the ancestral sequence at the root of the
`rsrs` tree. With `--tree-type rsrs` you give the same rCRS-aligned files; nothing needs
converting. RSRS is bundled too, as `RSRS.fasta`, for your own use; `evehap version` prints its
path. It comes from genepi/phylotree-rsrs-17 (Behar et al. 2012). eveHap does not read it, as it
reads samples against rCRS. `evehap download` fetches neither sequence, as both are bundled.

### Circular genome and CircularMapper

The genome is circular: position 1 follows 16569. A BAM or CRAM may be aligned to either:

- rCRS, a 16,569-bp contig;
- CircularMapper's elongated rCRS, as it is before CircularMapper's RealignSAMFile step. That is
  rCRS with its first N bases appended, 16,569 + N bp, with N from 10 to 16,568.

eveHap decodes a CRAM on the elongated rCRS with the bundled rCRS and its first N bases. It reads
bases aligned past 16569 as positions 1 onwards, each once. It refuses a contig of any other
length, and one whose `M5` is not that of rCRS or of the elongated rCRS.

Details:

- 16569 and 1 are both G, so `1d` is `16569d`. eveHap reads an insertion or deletion that may be
  written on either side of the origin from the reads aligned past 16569 only. Reads clipped at
  either end of the contig cannot tell it. So an insertion there, after 16569 or 1 to 4, is left
  unknown. A deletion there is read as rCRS, as the clipped reads show a G at both 16569 and 1.
- A read wholly in the repeated first N bases has two equal hits, and the aligner gives it mapping
  quality 0. eveHap reads it when bwa's tags show that its only other hit is its own copy: `XA`,
  or `XT:A:R` with `X0:i:2`. eveHap understands only bwa's tags. With minimap2 or another aligner
  on the elongated rCRS, positions 1 to N stay unread.

### `--reference`

`--reference`, on `classify` and `info`, is deprecated and will be removed in 2.0. It changes
nothing, and a run that gives it prints a warning, under `-q` too. Until then it takes a FASTA
that holds the rCRS, in upper or lower case, in one of these ways:

- alone, under any name;
- among other sequences, as a whole-genome FASTA holds it: GRCh38's `chrM`, b37's `MT`;
- elongated as CircularMapper writes it: the rCRS followed by its own first N bases, with N from 1
  to 16,568, commonly 500.

Of several sequences, eveHap takes the one under an mtDNA name: `chrM`, `MT`, `chrMT`, `M`,
`NC_012920.1` or `rCRS`. Else it takes the only one that is the rCRS, and refuses two copies under
other names as ambiguous. It reads only sequences of an rCRS length, never a chromosome.

Any other FASTA exits 2, saying what eveHap looked for. A FASTA that cannot be read exits 3. A
FASTA compressed with gzip must be compressed with bgzip instead.

Once eveHap has shown that the file holds the rCRS, it reads nothing more from it. It reads every
input against the bundled rCRS. It decodes a CRAM with the bundled rCRS under the CRAM's own
contig name, so `--reference` changes no call. That decodes a CRAM written against a whole-genome
FASTA too, even when its mtDNA reads share a slice with another contig's.

In the provenance:

- `reference` names the file as given;
- `reference_sequence` names the rCRS sequence found in it;
- `reference_md5` is the md5 of the rCRS every input was read against, always the bundled rCRS's,
  `c68f52674c9fb33aef52dcf399755519`. eveHap does not hash the file itself.

## Phylogenetic trees

| `--tree-type` | Tree | Rooted at | Haplogroups |
|---|---|---|---|
| `rcrs` (default) | PhyloTree 17 Forensic Update (Dür et al. 2021), bundled | rCRS | 6,380 |
| `rsrs` | PhyloTree Build 17, RSRS version (van Oven and Kayser 2009; Behar et al. 2012), bundled | RSRS | 5,435 |
| `rcrs17`, with `--tree phylotree17_rcrs_tree.xml` | PhyloTree Build 17, rCRS version, downloaded with `evehap download` | rCRS | 5,435 |
| `mitoleaf`, with `--tree mitoleaf_tree.json` | The mitoLeaf JSON tree, downloaded with `evehap download` | | 6,409 |

The `rcrs` tree is genepi/phylotree-fu-rcrs at commit 75fde97: the Forensic Update, not PhyloTree
Build 17 itself. The bundled trees and weights are the files Haplogrep 3 uses, taken unchanged
from the Institute of Genetic Epidemiology's repositories. `evehap/data/NOTICE` gives each file's
source URL, commit, checksum and licence.

The `rcrs17` tree is genepi/phylotree-rcrs-17, Haplogrep 3's `phylotree-rcrs`, pinned to its
release 17.3 (commit 4fc8e79; the tree and weights are unchanged since 17.0). `evehap download`
fetches the tree and its weights and checks both by sha256 (resources `phylotree17-rcrs-tree` and
`phylotree17-rcrs-weights`), and `classify` reads the weights from beside the tree. It is MIT, as
the bundled trees are, and not bundled.

The mitoLeaf tree is pinned to mitoLeaf commit 25b6076 (2026-08-19), and `evehap download` checks
it by sha256. eveHap scores it without weights.

**Which tree is current.** No tree is the one current standard, and names differ between trees:

- PhyloTree Build 17 (18 February 2016, phylotree.org) is the last PhyloTree build. Most
  published haplogroups, and AADR's, use its names. `rsrs` and `rcrs17` are Build 17, rooted at
  the RSRS and at the rCRS.
- The Forensic Update (`rcrs`, the default; Dür et al. 2021, last updated 2021-11-29) refines
  Build 17 for forensic use: 6,380 haplogroups, with new clusters (the `*` names below) and
  some branches renamed. It is Haplogrep 3's default.
- Newer trees exist: mitoLeaf (`mitoleaf`) and Mitotree (genebygene/mitotree, which Haplogrep 3
  can read and eveHap cannot).

The same sample can get a different name on each tree. On the 129 golden 1000 Genomes records,
`rcrs` and `rcrs17` give the same name for 114: NA11893 is `V23` on `rcrs` and `V+@72` on
`rcrs17`, HG01515 `H*4` and `H`. Compare calls made on one tree only; the `tree` field of every
row records which.

**Names in the output.** Most names are published haplogroups, such as `H1` and `U5b1b1a`. The
trees also carry a few kinds of name that are not:

- `*`, as in `H1*1` or `H2a*`: a cluster that the Forensic Update defines from individual
  sequences, not a lineage with a published name. The `rcrs` tree has 945 such names, the `rsrs`
  tree none.
- `+`, as in `H2+152+16311` or `H1+16189`: a branch named for its parent plus the sites after the
  `+`, which are the branch's defining differences. There are 271 such names in `rcrs` and 253 in
  `rsrs`.
- `+@`, as in `V+@16298`: the same kind of branch, named by one site. The `rcrs` tree has 34, most
  of them defined only by a back mutation.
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
- The `rcrs17` tree: van Oven and Kayser 2009 (above), as published by genepi/phylotree-rcrs-17
  (<https://github.com/genepi/phylotree-rcrs-17>, MIT, Copyright (c) 2022 Institute of Genetic
  Epidemiology).

## Ancient DNA damage filtering

Ancient DNA is deaminated. In a double-stranded library, C reads as T near the 5' end of a read,
and G reads as A near the 3' end. A single-stranded library shows C to T at both ends.
`evehap damage` measures this damage, and `--damage-filter` acts on it. The filter is for BAM and
CRAM input only.

### Read ends

`--damage-filter` ignores a base within 3 bases of a read end when it shows the damage base:

- double-stranded library: T at the 5' end, A at the 3' end;
- `--library-type single-stranded`: T at either end.

Soft-clipped bases count as part of the read when eveHap measures the distance. With the filter
on, a change that looks like damage does not count as support for a haplogroup when it rests on
fewer than two reads and lies within 20 bases of a read end.

### Minority bases

At any distance from the read end, the filter also leaves out a site's minority bases that are a
damage-type change from its majority base. In the read's own orientation, that is C to T or G to
A for a double-stranded library, and C to T only for a single-stranded one. In BAM orientation:

- double-stranded: a T read over a C majority, or an A over a G majority, on either strand;
- single-stranded: a T on a forward read over a C, or an A on a reverse read over a G.

Those bases count neither towards the share the commonest base needs (`--min-major-fraction`) nor
towards `HETEROPLASMY`. eveHap adds them to `damage_masked_bases`. They do not count towards
`--min-depth` either, so eveHap does not call a site they leave with too few reads.

This rule exists because libraries without UDG treatment carry damage 10 to 30 bases into the
read, and about 1% beyond. At 10x or more, a C or G site can then show three damaged reads in
twenty and fall under 90%. The filter never leaves out the majority base, so a true C to T variant
that most reads carry keeps its support. A tie leaves out nothing.

### What the filter costs

Without `--damage-filter` nothing changes: in modern data a 10-20% C/T minor allele can be real
heteroplasmy. With the filter on, eveHap reads a damage-type minority as damage, and the site as
its majority base, whatever the minority's share short of a tie. For example, 11 reads of C and 9
of T call C at a depth of 11 (double-stranded). Real heteroplasmy, a mixture of two people, or
contamination then no longer shows as a mixed site or as `HETEROPLASMY`.

The other way round, a C minority under a T majority or a G under an A stays a mixed site. Use
the filter only on damaged libraries, as `evehap damage` shows them.
