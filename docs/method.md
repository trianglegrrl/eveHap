# Method

How eveHap scores haplogroups and decides the call, the reference sequences it reads against, the
trees it uses, how it filters ancient DNA damage, and how it reads mixed sites as a second
haplotype. [DEVIATIONS.md](../DEVIATIONS.md) lists
every place where a call can differ from Haplogrep 3's by design.

## Scoring and back-off

eveHap scores each haplogroup by the Kulczynski measure, as Haplogrep 3 does. The score is the
mean of two weighted shares:

- the share of the haplogroup's expected mutations that the sample shows;
- the share of the sample's mutations that the haplogroup expects.

The tree's weights file weights each mutation, and rare mutations weigh more: a mutation found
on one branch of the tree weighs 10, the most repeated one 1. A mitoLeaf tree has no weights
file, so eveHap derives its weights from the tree itself when it loads it, by the rule
Haplogrep's files follow: a mutation written on `n` branches weighs `10 - 9 ln(n) / ln(n_max)`,
where `n_max` is the count of the tree's most repeated mutation, rounded to one decimal. A
mutation and its reversal are counted apart
([design/mitoleaf-weights.md](design/mitoleaf-weights.md)). The derived weights are not used
for BAM or CRAM reads whose mean depth (the row's `depth`) is below 5x: such a sample is scored
with every mutation weighing the same and its row carries `UNWEIGHTED_LOW_DEPTH`. In the truth
simulation of the mitoLeaf tree the derived weights added wrong calls only in reads at 2x and
below ([thresholds.md](thresholds.md), under Making a call). Input without reads (FASTA, HSD, VCF,
arrays) is always scored with the weights.

The `rsrs` tree has two weights files. Haplogrep's (`weights-rsrs.txt`) weighs a mutation by
how often the tree writes it, and the RSRS tree reaches some states mostly through back
mutations written another way: `16311C` is written twice and reached on 138 branches, and
weighs 8.8, a rare change's weight. eveHap reads a sample against the rCRS, where `16311C` is
a site of the sample, so eight such states (103A, 182T, 195C, 10398G, 13650T, 16189C, 16278T,
16311C) are weighed by the branches on which the tree reaches them, by the same rule and on
the file's own scale (`weights-rsrs-branch-counts.txt`,
[design/rsrs-weights.md](design/rsrs-weights.md), TASKS.md A44). The same floor applies: BAM or
CRAM reads whose mean depth is below 5x are scored with Haplogrep's file, as before 2.0, and
their row carries `LOW_DEPTH_WEIGHTS`; everything else is scored with the new one. The row's
`weights_sha256` names the file that scored it.

A known limit: the floor asks only reads their depth, so a VCF is scored with the new file
whatever depth it states (the owner's ruling of 2027-01-02). On 3,600 sparse VCFs made from the
base calls of simulated 0.5x to 2x reads, some with errors or damage, the new file moved 7 calls
and wrong calls went from 50 to 54 when the covered positions were given as `--callable-bed`;
without one, 70 moved and wrong calls went from 597 to 607
([design/rsrs-weights.md](design/rsrs-weights.md#known-limit-a-sparse-low-depth-vcf)). For a VCF
called from shallow reads, give `--callable-bed`: the missing coverage costs far more than
either weights file.

A tree file given with `--tree` can be scored with its own weights file (`--weights`, or the
`weights.txt` that `evehap download` saved from the tree's archive; [cli.md](cli.md)). A
mutation the file does not list weighs 5.0, the middle of Haplogrep's scale, which is why a
weight outside 1 to 10 is refused. Such a file scores every sample, low-depth reads included:
the 5x floor above does not apply to it. The floor was measured for the weights eveHap
derives itself; nothing is measured for a file it is given, and Haplogrep's own files for
the bundled trees score reads of any depth. `--weights none` scores a run with every mutation weighing
the same.

A mitoLeaf motif can write an ambiguity code at a position (`16093Y`: C or T; lower-case
`965c`: C or a deletion). It replaces the state the path had there, and a sample with either
state fits it: a state of the code that is not the rCRS's counts as expected and found, the
rCRS's base counts as neither, and the node scores as the best of the readings would
(Dür et al. 2022, doi:10.1016/j.csbj.2022.06.053;
[design/motif-ambiguity.md](design/motif-ambiguity.md)). So `H10+(16093)` is called for an
H10 sample with 16093C, and `H10` for one with 16093T. A state that fits both a node and its
parent (10398G where the parent has `10398G` and the node `10398R`) is no site for or against
the branch between them, and a state outside a code (16181G at `16181M`) is one of the
sample's differences from the node. Known limits: the pinned mitoLeaf
tree's 9 lower-case insertions (`315.1c`: a C inserted or not) are not scored, nor is `N`
(the pinned tree has none), nor the 15 ambiguity codes of the bundled `rcrs` XML tree
(`rsrs` and `rcrs17` have none; [DEVIATIONS D7](../DEVIATIONS.md)).

The best-scoring haplogroup is not always the call. These rules decide what eveHap reports:

- **Own sites.** eveHap reports a haplogroup only when it observed a defining site of the
  haplogroup's own branch. The call backs off to the deepest ancestor the data support when the
  best-scoring haplogroup's own sites were not observed, or when several branches tie. The row
  then carries the warning `BACKED_OFF`, and the JSON names the haplogroup the back-off started
  from in `backed_off_from`.
- **Sites against a branch.** A site of the haplogroup's own branch observed in the other
  state counts against it. On complete input, a branch with sites against it is supported
  when more of its sites are for it than against. Complete input shows at least 99% of the
  genome and, for BAM or CRAM, has a mean read depth of at least 15x: there a site against a
  branch is the sample's own state (a private back mutation, a recurrent site), not a gap or
  a misread base. For a plain VCF or a reference-filled consensus that is assumed: neither
  says which positions were read, and one that was not shows the reference base. On any
  other input one site against is tolerated beside at least three
  for, and two against are not; those two values were chosen on simulated input. On the
  2,534 complete sequences of 1000 Genomes phase 3 they left eveHap less specific than
  Haplogrep 3 for 173, each a back-off from the haplogroup Haplogrep 3 reports, which eveHap
  also scored best ([thresholds.md](thresholds.md), under Making a call;
  [results](../validation/results/a42/README.md)).
- **Two sites at low depth.** In BAM or CRAM input, a haplogroup whose parent's own sites were all
  unobserved needs two observed sites of its own. Otherwise, at low depth, one wrong base on one
  read would be enough.
- **Conflicting ancestors.** eveHap reports no haplogroup below an ancestor whose own observed
  sites are all against it, when one of those sites changes on fewer than 10 branches of the
  tree. The call backs off above that ancestor. On complete input (as above) this applies
  only to a sample that is no nearer the best-scoring haplogroup than the reference: it
  has no more variants than it has differences from what that haplogroup expects. The
  reference's haplogroup scores at most 0.5, so without the rule the rCRS with 5459T is
  D4a1g, the one haplogroup that carries 5459T, from which it differs at 34 sites. Any
  other complete sample is given the haplogroup whose own branch it supports, whatever it
  shows at an ancestor's branch: there a site against an ancestor is the sample's own state
  too ([results](../validation/results/a42/README.md)). One exception keeps the back-off:
  the haplogroup is refused when no site for it below the contradicted ancestor is at a
  state the tree changes to on fewer than 10 branches, and the sites for it do not
  outnumber the sites against over the stretch the rule would have backed off. A sample
  with H's sites and 182T, a recurrent site, but without H3's 6776C is H, not H3am
  ([results](../validation/results/a42/cumulative/README.md)).
- **Too little data.** With fewer than 20 informative tree positions observed, the row is `NA`
  with `TOO_FEW_SITES`. With no supported ancestor, it is `NA` with `NO_SUPPORTED_NODE`.
- **Beside the reference.** The reference's own haplogroup (H2a2a1, the rCRS) expects no
  mutation. It can explain none of a sample's variants, so it scores at most 0.5 once the
  sample has one variant the tree knows, and any haplogroup that carries that variant ranks
  above it. When the back-off from the best-scoring haplogroup finds nothing supported, eveHap
  tests the reference's haplogroup by the same rules: its own site observed (263A), two sites
  at low depth, no conflicting ancestor. It must also be near: the row would list at most
  three `extra_mutations` against it, counting every listed variant, whether the tree knows it
  or not. A sample with more is not beside the reference. A partial sequence filled in with
  rCRS, or a variant-only VCF of a few regions given without `--callable-bed`, shows another
  lineage's variants on what looks like the reference; it stays `NA` with `NO_SUPPORTED_NODE`.
  If the reference's haplogroup passes, it is the call, with the warning
  `REFERENCE_HAPLOGROUP_FALLBACK`, a score of about 0.5 and quality `low`; the sample's
  variants are its `extra_mutations`, and the JSON names the best-scoring haplogroups in
  `best_haplogroups`. eveHap reads that haplogroup from the tree: the scored node that
  expects nothing. A tree without one has no such call. A sample refused with
  `ROOT_TOO_DISTANT` is not tested.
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

### The reference

eveHap reads every input against the bundled rCRS. It decodes a CRAM with the bundled rCRS under
the CRAM's own contig name. That decodes a CRAM written against a whole-genome FASTA too, even
when its mtDNA reads share a slice with another contig's.

`--reference`, deprecated in 1.1.0, when it stopped changing any call, was removed from `classify`
and `info` in 2.0. Giving it is a usage error, exit 2; leave it out.

In the provenance:

- `reference` is `rcrs`;
- `reference_sequence` names the rCRS sequence in the bundled FASTA, `rCRS`;
- `reference_md5` is the md5 of the rCRS every input was read against,
  `c68f52674c9fb33aef52dcf399755519`.

## Phylogenetic trees

| `--tree-type` | Tree | Rooted at | Haplogroups |
|---|---|---|---|
| `rcrs` (default) | PhyloTree 17 Forensic Update (Dür et al. 2021, 2022), bundled | rCRS | 6,380 |
| `rsrs` | PhyloTree Build 17, RSRS version (van Oven and Kayser 2009; Behar et al. 2012), bundled | RSRS | 5,435 |
| `rcrs17` | PhyloTree Build 17, rCRS version (van Oven and Kayser 2009), bundled | rCRS | 5,435 |
| `mitoleaf`, with `--tree mitoleaf_tree.json` | The mitoLeaf JSON tree (Huber et al. 2025), downloaded with `evehap download` | | 6,409 |

The `rcrs` tree is genepi/phylotree-fu-rcrs at commit 75fde97: the Forensic Update, not PhyloTree
Build 17 itself. The bundled trees and weights are the files Haplogrep 3 uses, taken unchanged
from the Institute of Genetic Epidemiology's repositories. `evehap/data/NOTICE` gives each file's
source URL, commit, checksum and licence.

The `rcrs17` tree is genepi/phylotree-rcrs-17, Haplogrep 3's `phylotree-rcrs`, pinned to its
release 17.3 (commit 4fc8e79; the tree and weights are unchanged since 17.0). It is bundled
with its weights, like `rcrs` and `rsrs`, and is MIT as they are. Haplogrep 3.3.2's installed
`phylotree-rcrs@17.3` is the same tree and weights, byte for byte.

The mitoLeaf tree is pinned to mitoLeaf commit 25b6076 (2026-08-19), and `evehap download` checks
it by sha256. eveHap scores it with weights derived from its own branch counts (above; reads
below 5x mean depth excepted), whatever its version. `evehap download --tree-version` fetches the
tree at another mitoLeaf commit and `--url` a tree from anywhere; neither is checked against a
recorded sha256, and eveHap's accuracy is measured on neither, so calls can differ
([download](cli.md#download)).

**Which tree is current.** No tree is the one current standard, and names differ between trees:

- PhyloTree Build 17 (18 February 2016, phylotree.org) is the last PhyloTree build. Most
  published haplogroups, and AADR's, use its names. `rsrs` and `rcrs17` are Build 17, rooted at
  the RSRS and at the rCRS.
- The Forensic Update (`rcrs`, the default; Dür et al. 2021, last updated 2021-11-29) refines
  Build 17 for forensic use: 6,380 haplogroups, with new clusters (the `*` names below) and
  some branches renamed. It is Haplogrep 3's default.
- Newer trees exist: mitoLeaf (`mitoleaf`) and Mitotree. Neither is bundled. `evehap download`
  fetches mitoLeaf, or a tree file from an address you give, and `--tree` names it
  ([cli.md](cli.md)).
- Mitotree (Maier et al. 2026, a preprint; <https://github.com/genebygene/mitotree>) is
  FamilyTreeDNA's tree. Its licence is CC BY-NC-ND 4.0, so eveHap does not bundle,
  redistribute or convert it: read the licence and get the tree from its authors. eveHap
  reads a PhyloTree XML tree, so a tree file you have obtained in that format can be named
  with `--tree`, and its weights file with `--weights`; `evehap download --url` takes one
  from a Haplogrep 3 tree package, a `.zip` with `tree.xml` and `weights.txt`
  ([A tree from a URL](cli.md#a-tree-from-a-url)). Its published `tree.xml` is
  PhyloTree-style XML, a format eveHap reads. eveHap's calls on Mitotree have not been
  measured or compared with any tool's, and no result on it is published.
- A tree file that is not a bundled tree is scored with its own weights
  file when it has one (`--weights`, or the `weights.txt` downloaded with it), else with the
  weights of its `--tree-type`, and eveHap says so. The hotspot list of a tree's own yaml and
  Haplogrep's `rules.csv` are not read: every XML tree leaves out Haplogrep's hotspots for
  PhyloTree 17.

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
- Dür A, Huber N, Röck A, Berger C, Amory C, Parson W. Post hoc deconvolution of human
  mitochondrial DNA mixtures by EMMA 2 using fine-tuned Phylotree nomenclature. Comput Struct
  Biotechnol J 2022;20:3630-3638. doi:10.1016/j.csbj.2022.06.053 (the `rcrs` tree: its 6,380
  haplogroup names are those of this paper's Table S2, the revised list of motifs; two
  differ by a quote mark only, `M4"67` here and `M4'67` there).
- Behar DM, van Oven M, Rosset S, et al. A "Copernican" reassessment of the human mitochondrial
  DNA tree from its root. Am J Hum Genet 2012;90(4):675-684. doi:10.1016/j.ajhg.2012.03.002 (the
  `rsrs` tree).
- Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3. Nucleic Acids Res
  2023;51(W1):W263-W268. doi:10.1093/nar/gkad284.
- Huber N, Hurmer N, Dür A, Parson W. mitoLEAF: mitochondrial DNA Lineage, Evolution,
  Annotation Framework. NAR Genom Bioinform 2025;7:lqaf079. doi:10.1093/nargab/lqaf079 (the
  `mitoleaf` tree). The tree and data: <https://forensicgenomics.github.io/mitoLeaf/>.
- Maier PA, Runfeldt G, Estes RJ, Goloboff PA, Detsikas J, Burke AM, Sager MT, Vilar MG. 2026.
  Mitotree: The universal human mitochondrial reference phylogeny at 10x the resolution.
  bioRxiv preprint. doi:10.64898/2026.05.28.728540 (Mitotree, in the wording its repository
  asks for: <https://github.com/genebygene/mitotree>, CC BY-NC-ND 4.0; not bundled, and
  eveHap's calls on it are not measured).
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

## Mixed sites and a second haplotype

Every row lists its mixed sites (JSON `mixed_site_list`: position, alleles, and for reads and
VCF allele fractions, the major and minor allele, their shares and the depth) and says whether
the minor alleles form a haplogroup of their own. A mixture of two people (contamination, or
two samples in one library) shows as many mixed sites whose minor alleles all fall on one
lineage; heteroplasmy usually shows as one or two sites, and damage or sequencing errors as
minor alleles on no lineage.

How it is decided (`evehap/core/minor_haplotype.py`):

1. Only input that measures allele shares is checked: BAM/CRAM, and a VCF sample with usable
   `AD` (depths summing above zero) or a known caller's `AF`, on a record it reads (not
   FILTERed, within range and `--callable-bed`). FASTA, HSD, arrays and a VCF sample without
   such a record say only which alleles are present: `minor_verdict` is `not_measured` for them,
   with mixed sites or none. It is `not_measured` too for a VCF sample whose mixed sites are all
   bare genotypes, even when its other records give shares.
2. The minor haplotype is the sample with each mixed site's minor allele in place of its
   major one. Elsewhere a site stands for the minor haplotype only where a second allele could
   have shown and none did: in reads, at 10 or more reads with no read of another base. A site
   with stray reads, or a shallower one, is left unobserved, and so is whether the sample's
   insertions are in it.
3. With 3 or more mixed sites whose minor allele is a base, away from the positions of the
   hotspot polys eveHap leaves out of scoring (16182, 16183, 16519, 523, 524 and 3107 on the
   bundled trees: still listed, never used), the minor haplotype is classified with the same
   tree and rules (`minor_haplogroup`). `minor_support` counts the minor alleles
   that haplogroup carries (its state at the position, or rCRS's where it has none),
   `minor_conflict` those it does not.
4. `minor_verdict` is `second_haplotype` when the minor haplogroup is neither the sample's
   call nor an ancestor of it and carries at least 3, and at least 75%, of the minor alleles;
   else `not_shown`. A minor call at or above the sample's call is no evidence of a second
   person: heteroplasmy that reverts the sample's own sites gives one. A minor call below it
   counts: when two sister lineages are mixed, the mixed sites are left out of scoring, the
   sample's call backs off to their parent, and the sister lies below it. With fewer than 3
   such sites it is `too_few_sites`.

The summary is computed after the call, from a copy of the sample, and never changes the
call, its score or its quality. It is always on: building the list costs nothing measurable,
and the second classification runs only for a sample with 3 or more measured mixed sites.

`second_haplotype` says the minor alleles are consistent with a second haplotype, not that
the sample is contaminated: heteroplasmy that follows a lineage, or a mixture of mother and
child, looks the same. A mixture of two close relatives' lineages (sister haplogroups) differs
at a few sites only, and is often `too_few_sites`. The sample's own call can be the worse for
the mixture: the mixed sites are left out of scoring, so it often backs off to an ancestor.

With `--damage-filter`, a T minority under a C, or an A under a G, is read as damage and
dropped ([Minority bases](#minority-bases)). Most differences
between lineages are such transitions, so a contaminant then loses most of its minor alleles
and is seldom found. `damage_removed_mixed_sites` counts the sites the filter stopped being
mixed; when it is large, run without the filter to see the minor alleles.

Measured on the truth simulation's deep cells (50-base reads at 10x or 20x; the mixtures at
20x; both trees, 400 nodes each): `mix15` mixes 15% of reads from a sister node into the sample.

| Cells | Samples | `second_haplotype` | Minor haplogroup when it is |
|---|---|---|---|
| `mix15` (15% sister) | 800 | 348 (44%) | the sister 348 |
| `mix15df` (the same, `--damage-filter`) | 800 | 30 (4%) | the sister 29, other 1 |
| 15% from a distant lineage | 800 | 761 (95%) | the contaminant 511, an ancestor of it on its own side 247, other 3 |
| The same, `--damage-filter` | 800 | 93 (12%) | the contaminant 28, an ancestor of it on its own side 65 |
| Unmixed: `clean`, `dmg30`, `dmgtail` at 10x and 20x, with and without `--damage-filter` | 8,000 | 0 | |

Most `mix15` samples not flagged have fewer than 3 measured mixed sites: a sister differs at few
sites, and at 20x a 15% allele reaches the 3 reads a mixed site needs only about 60% of the time. In
the others the minor call is an ancestor of the sample's call (their common ancestor, most often),
or carries too few of the minor alleles. Many of those flagged lie below a call that backed off to
the sisters' parent. Damaged samples without the filter show 4 to 278 mixed sites each, but their
minor alleles read as the sample's own haplogroup, carrying none of them. The distant-lineage cells
are not in the committed grid; they draw, for each node, a resolved node sharing at most three
ancestors with it. `python -m tests.truth.simulation.minor_summary --workers 16` writes this table.
