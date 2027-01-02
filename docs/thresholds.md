# Thresholds

These tables list every threshold eveHap keeps as a module-level or class constant. Some change
a call, a quality label or a warning; others decide how eveHap reads an input or a tree. Most are
not options. The values come from simulations and measurements on the bundled trees, not from
real samples. The tables leave out how numbers are printed, exit codes, and `evehap download`'s
timeouts and size limits.

`tests/test_readme_thresholds.py` checks each value against the program. It fails on a new
constant until the constant is listed here, or named there as not a threshold. It does not see
values written inline in the code or given as a function's default, such as the BAM reader's
mapping quality of 20. So this list may miss one of those.

**Reading reads (BAM/CRAM)**

| Value | Meaning | Option |
|---|---|---|
| 1 read | Reads needed to call a BAM/CRAM position | `--min-depth` |
| 0.9 | Share of reads the commonest base needs in a BAM/CRAM. Below 1.0, one discordant read is also tolerated from 4 reads up. For VCF the allele fraction is fixed at 0.9, with no option | `--min-major-fraction` (BAM/CRAM only) |
| 10% | A minor allele at this share or more is heteroplasmic (`HETEROPLASMY`) | none |
| 10 reads and 3 reads | A read site counts as heteroplasmic (`HETEROPLASMY`, `mixed_sites`) only when at least 10 reads deep with at least 3 reads of the minor allele; a shallower mixed site is left out as `unresolved_mixed_sites` | none |
| fewer than 10 reads | A position read by fewer is counted in `low_depth_positions` | none |
| Q20 | Lowest base quality and mapping quality counted in a BAM, by `evehap classify` and `evehap damage` alike | none |
| 15% and 2 reads | Read share a minor allele needs to be read as an insertion or deletion in a BAM, and the reads that must carry it (1 read when depth is 2 or less) | none |
| 5 bases | Aligned bases a read needs past an indel region on each side to count there | none |
| 10 positions | Indel regions this close or closer are read as one while the joined region is no wider than 30 bases | none |
| 30 and 60 bases | Widest indel region read: 30 bases, or 60 where regions overlap or lie fewer than 5 positions apart | none |
| 6 indels | Most indels a region's sequence is spelled with | none |
| 4 bases | Longest repeat unit an insertion is placed in (shifted to its 3'-most copy) | none |
| 3 mismatches | Within an indel region, two sequences of one length that differ at no more positions are compared base to base, not aligned | none |
| 3 bases | Bases from each read end that `--damage-filter` ignores when they show the damage base | none |
| Over 25% of the positions shown, once 200 or more are shown | Reads whose called bases differ from rCRS this much are refused as aligned to another sequence of rCRS's length | none |
| 10 to 16,568 bases | A BAM or CRAM contig this many bases longer than rCRS is read as CircularMapper's elongated rCRS | none |

Details:

- 0.9: below it, the site is not called and not scored. Such a site is heteroplasmic or
  unresolved, as the next rows decide.
- 10 positions: regions joined wider than 30 bases are read apart, unless they overlap or lie
  fewer than 5 positions apart. Then the 60-base limit applies.
- 30 and 60 bases: a read too short to span a region says nothing there.
- Over 25%: such a sequence is, for example, a reference rotated to start elsewhere.
- 10 to 16,568 bases: a contig only a few bases longer than rCRS is another sequence, such as
  hg19's 16,571-bp chrM, and is refused.

**Reading a FASTA record**

| Value | Meaning |
|---|---|
| match 2, mismatch -1, gap -10, extension -0.5 | Alignment scores against rCRS, for FASTA records and for reads across an indel region |
| 100 differences | A record exactly as long as rCRS that differs from it at 100 positions or fewer, and whose exact 20-base matches to rCRS all lie at their own positions, is read position by position, without aligning it |
| 16,519 bases or more | A record this long (rCRS's 16,569 less 50) is a complete genome, aligned end to end, however long. A shorter one is a fragment: the positions beyond its ends are not observed |
| 40 bases, 8 matching | A fragment's positions are not read from each end up to its first 40 aligned bases in a row without a gap, the first 8 of them matching rCRS (`FRAGMENT_ENDS_ONLY` when nothing is left) |
| under 50% of the genome | When every record of a file is this short, stderr says they look like fragments of one sample; each is still classified alone |
| 3 bases from an indel | Tree states this close to one of the tree's indels are read with it, so a sequence is read in the tree's notation |
| cost 400 a repeat unit; 2000 and 2667 | In a FASTA record's length-variant regions the bases are spelled as the cheapest series of events, in thousandths on Huber 2018's scale: a unit of a listed repeat costs 400, a change the tree does not have costs 2000 if it is a transition and 2667 if a transversion, an insertion or a deletion, and a change the tree has costs less the more of its branches write it ([notation.md](notation.md#a-fastas-length-variant-regions)) |
| 2 unread bases, 18 inserted bases | A length-variant region with more unread bases (`N`) than this, or longer than the rCRS by more than this (the trees' longest insertion there), is left as the reader wrote it |
| an insertion of 3 bases kept whole | In a FASTA record's length-variant regions, an insertion of this many bases or more that is neither whole units of a listed repeat nor an insertion of the tree is left as the reader wrote it when the published spelling would make at least two more variants of it. The trees' longest insertion in those regions, the nine-base repeat after 8289 aside, is two bases (`60.1TT`; a test derives it from the bundled trees) |
| 12 bases either side, 64 spellings, 200 positions | An HSD line's insertion or deletion that the tree does not have is compared with the tree's spellings of the bases this far either side of it (`HSD_UNALIGNED_INDEL`); a window with more spellings than this is not warned of, nor one that such indels every few positions make wider than this |
| 20 bases, 10 anchors | A record is turned (`REVERSE_COMPLEMENTED`) or read around the origin (`ROTATED`) when 10 or more 20-base stretches match rCRS exactly; anchors agree when within 50 bases of the most common start |
| 50 bases, 0.5 per base | With fewer anchors, a record of 50 or more A, C, G and T bases must score 0.5 per base in its best local alignment on one strand, or it is refused as not human mtDNA; a shorter one is read as given |
| local match 1, mismatch -1, gap -4, extension -1 | The scores of that local alignment; a pair with an N scores 0 |
| 2,000 bases; 2 and 3 genomes | A record with fewer anchors is refused without that check when it has more than 2,000 bases in stretches long enough to hold an anchor, more than 2 genomes (33,138) of bases other than N, or is longer than 3 genomes (49,707) without its end Ns |
| 10,000,000 bases | Longest record read; a longer one fails |
| positions 577 to 16,023 | The coding region. A record that shows rCRS's own base at every one of these positions that has one, with no base inserted or deleted and none written at rCRS's placeholder (3107), carries `CODING_REGION_IS_REFERENCE`; with one difference it does not. No call or score changes |
| 1,000,000 records | Most records read from one FASTA file; a file with more fails, naming the file and the cap |
| 300,000,000 cells | Largest table aligned at once; a record with a larger piece fails |

Details:

- 100 differences: an N or another ambiguity code is not a difference. The matches lying at their
  own positions means that no insertion and deletion shift the bases between them.
- 300,000,000 cells: eveHap aligns a record in pieces cut inside runs of exact 20-base matches to
  rCRS. A piece's table is its length times the reference bases across from it. A genome masked
  base by base given twice has a larger piece, and fails. A genome masked base by base needs at
  most 276 million. eveHap does not align the Ns at the ends of a record too long to align
  whole.

**Reading a VCF or a tree**

| Value | Meaning |
|---|---|
| 1.01 | A record's allele fractions summing to more are not used |
| 0.5% | A `--tree` file must fit rCRS or RSRS as its root: it is refused when more than 0.5% of its substitutions restate the state already present from both |
| 10 substitutions, 20% | Without `--root`, a `--tree` file's root is inferred only when at least 10 of its substitutions fit one root only and at most 20% as many fit only the other; else the tree is refused |
| 300 levels, 100,000 nodes | The deepest and largest mitoLeaf JSON tree read |

**Reading a consumer-array export**

| Value | Meaning | Option |
|---|---|---|
| 20 bases | Single-base calls an export needs before its coordinate table is chosen by fit; with fewer it is read as rCRS, and `ARRAY_COORDINATES_UNKNOWN` is warned if a call lies at 310 or above | none |
| 10 points | How much larger a share of bases another table (Yoruba, or the old shift) must match than rCRS to be chosen | none |
| 80% | Below this share of bases matching rCRS under the chosen table, `ARRAY_REFERENCE_MISMATCH` is warned | none |
| 310 | First position the old 23andMe build-36 shift moves (one of the three tables tried) | none |
| 9 positions | In an HSD line, a dash (`8281-`) directly followed by a deletion written with `d` or `del` fewer than this many positions on, and not its neighbour, is refused as a range with a space in it (`docs/notation.md`). 9 is the longest deleted run of the bundled trees (`8281-8289d`) | none |

**Making a call**

| Value | Meaning |
|---|---|
| 20 sites | Fewest informative tree positions that must be seen; fewer gives `NA` (`TOO_FEW_SITES`) |
| weight 5 | The weight of a mutation the weights file does not list, in the middle of the 1 to 10 range. A tree with no weights (an XML tree loaded without a weights file in Python) gives every mutation this weight: unweighted |
| weight 10, weight 1 | A mitoLeaf tree's weights, derived from the tree: a mutation written on one branch weighs 10 and the tree's most repeated one weighs 1, with `10 - 9 ln(n) / ln(n_max)` between them for a mutation on `n` branches (the 9 is 10 less 1), rounded half up to hundredths, then to tenths. Haplogrep's weights files follow the same rule ([method.md](method.md#scoring-and-back-off)) |
| mean read depth 5x | On a mitoLeaf tree, BAM or CRAM reads whose mean depth (the row's `depth`, over the positions observed) is below this are scored with every mutation weighing the same, not with the derived weights, and the row carries `UNWEIGHTED_LOW_DEPTH`; exactly 5 is scored with the weights. The depth is the mean over the positions that pass `--min-depth`, so `--min-depth 5` or higher makes every read sample weighted (1,500 simulated samples at a true depth of 2 to 4 read with `--min-depth 5`: all weighted, 0 calls differ between the two scorings). Input that is not reads is always scored with them, whatever depth it states. From the truth simulation of the pinned mitoLeaf tree, the same 40,000 samples scored both ways: the derived weights gave 30 more exact calls and 30 more wrong ones (73 against 43), 32 more in reads of nominal depth 0.1x to 2x, none more at 5x and above, and 2 fewer for input that is not reads (wrong calls with and without: 0.1x 28 and 15, 0.5x 22 and 11, 1x 15 and 10, 2x 3 and 0; 5x, 10x, 20x and 30x 0 and 0; input that is not reads 5 and 7, with 22 more exact calls) ([design/mitoleaf-weights.md](design/mitoleaf-weights.md#the-read-depth-floor)). The owner's ruling (2026-12-29): weights for complete, high-coverage input, unweighted scoring for low-coverage reads. On the `rsrs` tree the same floor chooses between its two weights files (TASKS.md A44, owner's ruling of 2027-01-01): reads below it are scored with Haplogrep's `weights-rsrs.txt`, as before 2.0, and the row carries `LOW_DEPTH_WEIGHTS`; everything else with `weights-rsrs-branch-counts.txt`. From the truth simulation of the `rsrs` tree, the same 40,000 samples scored with each file: the branch-count weights moved 12 VCF calls (10 wrong and 2 ancestor calls to exact) and 17 read calls, all in cells of nominal depth 0.1x to 2x, where wrong calls went from 73 to 75; with the floor none of the 17 moves, nor any of 100 AADR read sets, 27 of them below 5x ([design/rsrs-weights.md](design/rsrs-weights.md)). A VCF is not asked its depth (owner's ruling of 2027-01-02): on 3,600 sparse VCFs made from simulated 0.5x to 2x reads the new file took wrong calls from 50 to 54 with a callable BED and from 597 to 607 without one, a known limit |
| 10⁻⁹ | Scores closer than this are tied |
| 1 site | An own-branch site must be observed for a haplogroup to be reported; otherwise the call backs off to an ancestor |
| 1 conflict, 3 supports | On input that is not complete (the next row), one site against a branch is tolerated if at least three sites support it. Chosen on simulated sets, not real data (TASKS.md A1) |
| 99% of the genome, mean read depth 15x | Complete input: at least 99% of the 16,569 positions shown (the row's `coverage`; a plain VCF states none and counts as showing all) and, for BAM or CRAM, a mean read depth (the row's `depth`) of at least 15. On complete input a branch with sites against it is supported when more sites are for it than against, whatever their number: there a site against a branch is the sample's own state, not a gap or a misread base. And on complete input a conflict with an ancestor's branch holds a call back only for a sample no nearer the best-scoring haplogroup than the reference, with one exception (fewer than 10 branches, below). Every other rule applies as on any input. On the 2,534 complete sequences of 1000 Genomes phase 3 the rule before left eveHap less specific than Haplogrep 3 for 173 (`rcrs`), each a back-off from Haplogrep 3's node, which eveHap also scored best; in none did the sample lack every site of that node's branch. On the 80,000-sample truth simulation the count rule moved 25 of 12,926 complete samples, 23 from an ancestor to the exact node, 1 to a nearer ancestor and 1 from no call to exact, and none for the worse ([results](../validation/results/a42/README.md), TASKS.md A42). In the simulation's complete cells a sample shows 99.77% to 100% of the genome and in no other cell more than 88%; 15x lies between its 10x and 20x cells. The floors are not derived from real data |
| 1 base of an indel | An insertion or deletion of several bases is one site. It supports a branch if at least one of its bases is seen for the branch and at most one against; otherwise it is against it. With a base against it and fewer than three for it, it supports the branch only beside another supporting site |
| 2 sites | In BAM/CRAM, a haplogroup whose parent's branch has no observed site needs two of its own |
| fewer than 10 branches | A conflict counts against an ancestor only at a site the tree changes on fewer than 10 branches. On complete input (99% of the genome, mean read depth 15x, above) a conflict with an ancestor holds a call back only for a sample no nearer the best-scoring haplogroup than the reference: one with no more variants than differences from what that haplogroup expects. That comparison has no value of its own. One exception keeps the back-off for such a sample: the haplogroup is refused when no site for it below the contradicted ancestor is at a state the tree changes to on fewer than 10 branches, and the sites for it do not outnumber the sites against over the stretch the rule would have backed off (H's sites with 182T, a recurrent site, and without H3's 6776C is H, not H3am; [results](../validation/results/a42/cumulative/README.md)). The 10 there is this same value, asked of a site for the haplogroup (TASKS.md A42) |
| 2 reads | With `--damage-filter`, a C to T or G to A change within 20 bases of a read end needs at least two reads to count as support |
| 2 sites, 95% | To report the root, each branch just below it needs two sites seen in the root's state, among those that at least 95% of its descendants keep |
| 33 differences | The most a sample may differ from the root over the whole genome; scaled by the share of the genome shown. More gives `NA` (`ROOT_TOO_DISTANT`) |
| 3 private variants | The most `extra_mutations` a sample may list against the reference's own haplogroup (H2a2a1, the rCRS) for that haplogroup to be reported after the back-off placed nothing (`REFERENCE_HAPLOGROUP_FALLBACK`); every listed variant counts, whether the tree knows it or not. More leaves the row `NA` (`NO_SUPPORTED_NODE`). Without the limit, rCRS carrying only the HVS-I variants of each of the `rcrs` tree's 189 L0 nodes was H2a2a1 for 75, with 8 to 14 listed (74 were `NA` at the last release), and with a random tenth of each node's variants for 109, with 2 to 15 listed (all `NA` at that release). A limit of 3 stops 75 of the 75 and 104 of the 109; 2 would stop 107 and 5 only 89. The four GenBank records the rule was written for list 1 or 2. rCRS plus 1, 2, 3, 4, 5 random variants of the tree, 500 each, took the rule 8, 2, 0, 0, 0 times ([results](../validation/results/a36/README.md)). Not derived from real data |
| 80% | If at least 80% of those differences are C to T or G to A, a BAM/CRAM sample refused as too distant also carries `DAMAGE_SUSPECTED` |

**Reporting**

| Value | Meaning |
|---|---|
| score 0.9 and 0.7 | Quality `high` at 0.9 or more, `medium` at 0.7 or more, otherwise `low` (applies to the printed value) |
| 0.899 | Highest score of a call that backed off to an ancestor, a root partly shown, or a call supported only at hotspots: one printed step (0.001) below 0.9, so its quality is at most `medium` |
| 20 branches | A call whose own branch is supported only at sites the tree changes on 20 or more branches (16311C, 16189C) is at most `medium` |
| coverage 50%, 25%, 10% | The score is multiplied by 1.0 at 50% or more, 0.7 at 25% or more, 0.5 at 10% or more, 0.3 below |
| coverage below 50% | `LOW_COVERAGE`, on a row with a call |
| depth below 10x | `LOW_DEPTH`, on a row with a call |
| 3 minor alleles | Measured mixed sites (BAM/CRAM, or VCF with allele fractions) with a base as the minor allele needed before the minor alleles are classified as one haplotype; fewer gives `minor_verdict` `too_few_sites` |
| 3 and 75% of the minor alleles | The minor haplogroup must carry at least this many, and this share, of the minor alleles (and differ from the call) for `minor_verdict` `second_haplotype` |

**`evehap damage`**

| Value | Meaning |
|---|---|
| 3% | Excess over the interior rate that makes the verdict "ancient" (its 95% interval, z = 1.96, must be above 3%); "no damage" needs the interval below it |
| 50 bases | Terminal bases needed for the interval to be narrow enough to decide |
| 10 bases from both ends | Where the interior rate is measured |
| 5 positions | Positions from each read end reported one by one |
| 10,000 reads | Reads sampled per file |
| 3% and 10 bases | The library fit names a library when its own signal is above 3% and the other's at or below, each from at least 10 bases |
