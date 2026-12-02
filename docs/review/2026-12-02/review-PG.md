# eveHap review — PG (population genetics / mtDNA phylogenetics / aDNA)

Scope: scientific correctness of classification, and currency/correctness of the bundled reference data.
The repository was not modified (this file is the only thing written inside it).

Environment: `main` at `01b3117` (v0.1.1), `.venv/bin/evehap` and `.venv/bin/python` (3.12, editable install).
The released wheel `evehap-0.1.1-py3-none-any.whl` was also downloaded from PyPI into a scratch venv
(`$PG/whl/venv`) to test the artefact users actually get.
`$PG` = `/private/tmp/claude-501/-Users-alaina-projects-eveHap/7ef170e9-8609-4f79-aa17-5081311a65fa/scratchpad/PG`.
All scripts named below are in `$PG` and run as `.venv/bin/python $PG/<script>`.

Method. `$PG/sim.py` builds samples from the tool's own trees: for a chosen node it walks root → node
with a parser I wrote independently of eveHap's (back mutations revert, deletions delete, insertions
insert), produces the variant set relative to rCRS, and writes it as bgzip+tabix VCF, full-sequence FASTA,
HSD, 23andMe-style text (3,000 tree positions, all `rs` IDs) and BAM (tiled 100-bp reads with exact
CIGARs). Classification goes through the same adapters and `Classifier` the CLI uses; headline cases were
re-run through the CLI. "Truth" is therefore the best case the tool can be asked to handle. `rsrs`
samples start from `RSRS.fasta` (fetched with `evehap download`); mitoLeaf is the `tree.json` the same
command fetched on 2026-12-02 (6,409 nodes, Last-Modified 2026-08-19).

Outcome classes: **exact**; **ancestor** (call is on the truth's root path: conservative);
**descendant** (over-call below the truth); **other** (off the path: wrong lineage).

Counts: **10 P0, 13 P1, 9 P2.**

Baseline, perfect data, 30 named backbone/major nodes + 150 random nodes per tree (`exp1.py 150`,
log `$PG/e1_full.log`). Exact-node recovery, n = 180 per cell:

| tree | VCF | FASTA | BAM 20x | HSD | 23andMe-style |
|---|---|---|---|---|---|
| `--tree-type rcrs` | 177 (98.3%) | 176 (97.8%) | 177 (98.3%) | **86 (47.8%)** | **122 (67.8%)** |
| `--tree-type rsrs` | 171 (95.0%) | 170 (94.4%) | 171 (95.0%) | **77 (42.8%)** | **130 (72.2%)** |
| `--tree mitoleaf_tree.json` | 153 (85.0%) | 153 (85.0%) | 153 (85.0%) | **88 (48.9%)** | **122 (67.8%)** |

Complete, clean, full-coverage input in VCF/FASTA/BAM against the two bundled trees is the one regime
that works. Everything below is about what happens outside it, and about the HSD, microarray, mitoLeaf,
`--method traversal` and `--damage-filter` paths, which do not work.

---

## P0 — wrong results, or silent failure presented as success

### P0-1. A VCF the adapter cannot read is classified as "all reference": `H2a2a1`, confidence 0.96, quality `high`

`evehap/adapters/vcf.py:141-143, 151-161, 235-237, 326-327`; `evehap/core/profile.py:190-191`

`vcf.fetch(mt_contig)` needs an index and a known contig. When either is missing pysam raises
`ValueError`, which line 235 catches with the comment "Contig not in VCF, all reference". The profile is
created with `assumes_full_coverage=True`, so an empty profile means "16,569 covered reference bases".
The same happens for explicit no-calls (`GT=.` → `continue`, line 151/160) and hom-ref records. A VCF is
variant-only, so the tool has no way to know coverage, and it reports `coverage 1.0000` every time.

Evidence: `reviewer-verified` (`expA_make.py`, then the CLI). Truth is U5b1 (23 variants) in every row:

```
$ evehap classify <file> --tree-type rsrs -q        (rcrs tree gives H77 0.0713 low for the same rows)
U5b1.vcf.gz          U5b1    0.9866 high 1.0000     bgzip + tabix: correct
U5b1.plain.vcf       H2a2a1  0.9579 high 1.0000     same records, plain text .vcf
U5b1.noindex.vcf.gz  H2a2a1  0.9579 high 1.0000     bgzip, no .tbi
U5b1.rCRS.vcf.gz     H2a2a1  0.9579 high 1.0000     contig named "rCRS" (the name in the bundled FASTA)
U5b1.nocall.vcf.gz   H2a2a1  0.9579 high 1.0000     every variant site GT=.
nomt.vcf             H2a2a1  0.9579 high 1.0000     one record on chr1, no mtDNA at all
multi.vcf.gz --sample-id S_missing   H2a2a1 0.9579 high 1.0000   sample that is ./. everywhere
```

Exit status is 0 and nothing is printed to stderr. A plain `.vcf` is the README's listed format, so the
most ordinary input produces the rCRS haplogroup for every sample. `README.md:316` shows `H2a2a1g 1.0000
high` as the example output for HGDP00582; I could not check that sample, but it is the signature of this
family of failures (see also P0-5).

Fix: iterate the file when no index exists (`for record in vcf` with a contig filter); raise if no mtDNA
contig is found or no record was read for the sample; treat `GT=.` as *uncovered*, not reference; count
called sites and report "no call" when the sample has zero called mtDNA records. Stop reporting coverage
1.0 for variant-only VCFs: report `NA`, or accept a callable-regions BED / gVCF reference blocks.

### P0-2. `--method traversal` (the README's ancient-DNA recipe) returns wrong haplogroups at confidence 1.0

`evehap/core/classifier.py:523-641`; `README.md:42, 278-280`

`README.md:42` recommends `--damage-filter --method traversal` for ancient DNA. The traverser is greedy,
takes the child with the best derived/(derived+ancestral) ratio, and never uses the reference fill, so
for a VCF every reference-state position is "uncovered" and a single hotspot decides the branch. In the
rCRS-rooted tree it walks away from H2a2a1 by one step and stops.

Evidence: `reviewer-verified`, `expT.py`, 100 random nodes per tree, perfect data:

```
tree=rcrs  traversal vcf       exact=12 ancestor=1  other=87  wrong labelled high/medium/low=80/7/0
           e.g. G1 -> H2a* (1.0 high), L1b1a8 -> H2a2a1g (1.0 high), U4a2e -> H2a* (1.0 high)
tree=rcrs  traversal fasta     exact=14 ancestor=5  other=81  wrong high/medium/low=31/50/0
tree=rsrs  traversal vcf       exact=3  ancestor=97 (mtMRCA, confidence 0.0)
tree=rsrs  traversal fasta     exact=55 ancestor=25 descendant=5 other=15
tree=rsrs  traversal fasta, 80% N    exact=1 ancestor=96 other=3
tree=mitoleaf traversal fasta  exact=0  other=100 (all "root", confidence 0.0)
```

An L1b1a8 genome reported as H2a2a1g at confidence 1.0/high is the worst output I saw from the tool.
`classifier.py:652-656` already says "Traversal method has issues with rCRS trees (returns wrong
haplogroup)" and sets the auto threshold to 0 so `auto` never selects it, but the option and the README
recipe remain. The README statement that traversal is the "default for low-coverage" is also false.

Fix: remove `--method traversal` from the CLI and README until it is rewritten (score whole root-to-node
paths, use the reference fill, back off on conflict) and passes a truth simulation; at minimum refuse it
with `--tree-type rcrs`.

### P0-3. HSD input: under half of perfect samples are called correctly; H is called L0a2c, quality `high`

`evehap/cli.py:177-178`; `evehap/adapters/hsd.py:84-96, 266-286, 326`; `evehap/core/classifier.py:276-290`

The CLI builds `HSDAdapter(reference_path=...)` with `fill_reference=False`, so the profile holds only
the listed polymorphisms and is not marked full-coverage. The scorer skips every expected mutation whose
position has no observation, so a haplogroup is never penalised for mutations the sample lacks. Any node
whose motif *contains* the sample's variants scores 1.0, and the tie goes to the deepest node in the tree.
The range column (`1-16569`) is parsed and ignored.

Evidence: `reviewer-verified`, `exp1.py`, baseline table above: 86/180, 77/180, 88/180 exact. In the rcrs
tree 93 of the 94 wrong calls are labelled `high`.

```
truth H      -> L0a2c      0.3000 high      truth HV -> L0a2c  high     truth R -> L0a2c  high
truth H1     -> L0a4       0.3000 high      truth U5b1 -> U5b1b1g1a  0.3000 high
$ evehap classify $PG/a/U5b1.hsd --tree-type rcrs -q
U5b1  U5b1b1g1a  0.3000  high  0.0014  kulczynski  LOW_COVERAGE
```

HSD is Haplogrep's native exchange format and the format most published mtDNA datasets are distributed
in; a full-range HSD is complete information, yet the tool reports coverage 0.0014.

Fix: honour the range column. Positions inside the range and not listed are reference; build the profile
that way (or set a covered-range mask the scorer consults). Reject or warn on an absent range.

### P0-4. Missing data is rewarded: uncovered positions drop out of the score, so partial data over-calls and mis-calls, labelled `high`

`evehap/core/classifier.py:276-290, 323-329, 813-818, 894-905`

Same mechanism as P0-3, for every adapter. An expected mutation at an uncovered position is removed from
both numerator and denominator, so deep nodes whose extra mutations happen to be uncovered tie with the
truth; the depth bonus (line 324) then prefers the deeper node, and `min(1.0, score)` (line 329) turns
many candidates into exact ties. `quality` is computed from the *unadjusted* score (line 813), so a call
whose reported confidence was cut to 0.30 for low coverage is still labelled `high`.

Evidence: `reviewer-verified`, `exp2.py 100 rcrs,rsrs` (log `$PG/e2_auto.log`), rcrs tree, 100 random nodes:

| input | exact | ancestor | descendant | other | wrong (desc+other) labelled high / medium / low |
|---|---|---|---|---|---|
| FASTA, 0% N | 96 | 4 | 0 | 0 | 0 / 0 / 0 |
| FASTA, 20% of positions N | 82 | 3 | 10 | 5 | **15** / 0 / 0 |
| FASTA, 50% N | 68 | 2 | 17 | 13 | **30** / 0 / 0 |
| FASTA, 80% N | 37 | 0 | 18 | 45 | **63** / 0 / 0 |
| FASTA, 95% N | 9 | 0 | 7 | 84 | **81** / 0 / 10 |
| FASTA, 99% N | 1 | 0 | 0 | 99 | 45 / 0 / 54 |
| FASTA, one 50% block N | 58 | 2 | 23 | 17 | **40** / 0 / 0 |
| BAM 0.2x | 33 | 0 | 17 | 50 | **67** / 0 / 0 |
| BAM 0.5x | 56 | 2 | 19 | 23 | **42** / 0 / 0 |
| BAM 1x | 75 | 2 | 13 | 10 | **23** / 0 / 0 |
| BAM 2x | 89 | 3 | 4 | 4 | 8 / 0 / 0 |
| BAM 5x | 96 | 4 | 0 | 0 | 0 / 0 / 0 |
| BAM 1x, 1% substitution error | 79 | 1 | 13 | 7 | 0 / 20 / 0 |
| BAM 1x, 30% end damage | 76 | 4 | 14 | 6 | 0 / 15 / 5 |

A classifier for incomplete data should move toward the *ancestor* column as data are removed. This one
moves toward descendant and other, and almost never toward ancestor. The microarray column of the
baseline table is the same failure (3,000 covered positions; 40 descendant and 17 other of 180 in rcrs).
CLI examples: `U5b1.halfN.fasta -> U5b1f1 0.7000 high`, `U5b1.hvonly.bam -> U5b1d1b 0.3000 high`
(reads only on 16000-16569), `U5b1.lowcov.bam -> U5b1b1g 0.7000 high`. The 2 kb fixture
`tests/fixtures/ERR1341819.chrM.bam` (327 covered positions, depth 1) is called `L1c2b1b*1`.

Fix: a node may only be reported if every branch on its path has at least one *observed* derived allele
(or back off to the deepest ancestor for which that holds); break ties toward the shallower node; remove
the depth bonus; derive `quality` from the adjusted confidence and from the gap to the best candidate in
a different lineage; report "no call" below a minimum number of informative observed positions.

### P0-5. The PyPI wheel classifies BAMs differently from the repository, and wrongly, at confidence 1.0

`evehap/adapters/bam.py:21-22, 28-39, 427-451`

`_get_reference_sequence` only returns a sequence if the BAM's contig name is a contig in the reference
FASTA. The bundled FASTA's contig is `rCRS`, never `chrM`/`MT`, so it always returns `None`. The fallback
`DEFAULT_REFERENCE` is `Path(__file__).parent.parent.parent / "data/reference/rCRS.fasta"`: the
repository-root `data/` directory, which exists in a checkout and not in an installed package
(`site-packages/data/reference/rCRS.fasta`, absent). The final fallback sets the reference allele to the
sample's own major allele, so no position is ever a variant, `weight_sample_all` is 0, and the sample
term of the Kulczynski score collapses.

Evidence: `reviewer-verified`, `expW.py` / `expW2.py`: 60 random rcrs nodes, 15x BAM, 3 private
mutations each, the same files given to both executables:

```
dev checkout (.venv, editable)   {'exact': 59, 'ancestor': 1}
PyPI wheel 0.1.1 (scratch venv)  {'exact': 45, 'ancestor': 10, 'other': 5}
truth=L0d2c1*2  dev=L0d2c1*2 0.9629 high | wheel=H2a2a1g 1.0000 high
truth=U2d1*     dev=U2d1*    0.9657 high | wheel=H2a2a1g 1.0000 high
truth=L3e1a3a   dev=L3e1a3a  0.9877 high | wheel=N       1.0000 high
truth=D5a2a1*   dev=D5a2a1   0.9225 high | wheel=H2      1.0000 high
```

The repository's tests and validation run against the checkout, so none of them can see this. BAM is the
first example in the README.

Fix: load the reference once from the package (`importlib.resources`), fetch it by index rather than by
the BAM's contig name, delete the "use the sample's allele as the reference" fallback (raise instead),
and add a CI job that installs the built wheel into a clean environment and runs a truth test.

### P0-6. Back mutations are silently dropped from every tree (3.8% / 8.8% / 8.2% of all defining mutations)

`evehap/core/phylotree.py:36-38, 66-74, 292-294, 396-398`; `evehap/core/classifier.py:190-195`

`_parse_mutation_string` looks for a *leading* `!`. The Haplogrep XML writes back mutations with a
*trailing* `!` (`152C!`), which fails the `$`-anchored regex and raises `ValueError`; both loaders catch
it with `pass`. Even if one were parsed, the scorer removes `(position, m.ancestral)` and `ancestral` is
always `"N"` (`RCRS_REFERENCE` is an empty dict), so nothing would be removed.

Evidence: `reviewer-verified`, `polys.py`, `bang.py`, `expE.py`:

| tree | polys in file | parsed | dropped | nodes with a dropped poly on their own branch | nodes with one somewhere on their root path | nodes left with zero mutations |
|---|---|---|---|---|---|---|
| rcrs (FU 1.2) | 17,590 | 16,924 | 666 (623 `!`, 15 IUPAC, 28 other) | 543 | 1,477 / 6,380 | 57 |
| rsrs (17.0) | 13,384 | 12,205 | 1,179 (all `!`) | 1,020 | 5,277 / 5,435 | 215 |
| mitoLeaf | 18,114 | 16,630 | 1,484 | 1,000 | 6,409 / 6,409 | 95 |

Effect when the truth is a node whose own branch carries a back mutation (120 sampled per tree, perfect
VCF): rcrs 101 exact, 19 ancestor (all `high`); rsrs 94 exact, 22 ancestor, 4 other. Examples:
`D4h3a+@152 -> D4h3a 0.997 high`, `V+@72 -> V`, `M32'56 -> M`, `H1+16189! -> L3d3a`,
`L4 -> W3a1d 0.551`. Nodes left with zero mutations (57 / 215 / 95) are indistinguishable from their
parent and can never be the reason for a call.

The RSRS file also mixes two conventions that the parser must tell apart: in 866 cases `posX!` follows an
earlier `posX` on the path (revert to the root state, Haplogrep's convention); in 305 cases it follows a
*different* allele (`L0` has `263A`, `L0a'b'f'g` has `263G!`), i.e. the letter is the resulting state.

Fix: parse the trailing `!`/`!!`, and compute each node's expected state by replaying the path
(position → current allele), not by taking a set union of `(position, derived)`. Fail the load, loudly,
on any poly that cannot be parsed, and print the parsed/total count.

### P0-7. The mitoLeaf tree is mis-parsed: H, HV and R0 are called L3y; the rCRS itself is called M39

`evehap/core/phylotree.py:217-300`; `README.md:17, 44-46, 84, 93-95`; `evehap/cli.py:66-72, 768-772`

mitoLeaf writes back mutations as `A263` (allele first), deletions as `8281-`, removed insertions as
`-5899.1`, unstable sites as IUPAC (`16519Y`) and some alleles in lower case (`315.1c`). eveHap's parser
drops 688 `X123` reversions, 339 `123-` deletions and about 450 IUPAC entries, turns `-5899.1` into a
mutation at position −5899, and keeps `315.1c` as an insertion of the string `1c`. mitoLeaf's root
`mt-MRCA` lists the 52 rCRS/RSRS differences as mutations and the H2a2a1 lineage undoes them with
`A263`, `A750`, `A2706`, …; with those dropped, every descendant still "expects" the RSRS state.

Evidence: `reviewer-verified`, backbone run in `$PG` (perfect VCF, `--tree mitoleaf_tree.json`):

```
truth=N   -> mt-MRCA 0.767 medium      truth=R   -> mt-MRCA 0.754 medium
truth=R0  -> L3y     0.742 medium      truth=HV  -> L3y     0.734 medium
truth=H   -> L3y     0.719 medium      truth=H2  -> L3y     0.711 medium
truth=H2a2a -> M39   0.683 low         truth=H2a2a1 -> M39  0.021 low
truth=L3  -> L3y     0.798 medium      truth=H1  -> H1c15   0.724 medium
```

Baseline: 153/180 exact, 19 descendant, 6 other. The README calls this tree "most comprehensive" and
`evehap version` advertises it. It is also only reachable as `--tree-type rcrs --tree file.json`, which
applies the FU weights file to a different tree.

Fix: write a mitoLeaf-specific poly parser (`X123`, `123-`, `-123.n`, lower case, IUPAC as "unstable,
do not score"), add `mitoleaf` as a `--tree-type` with its own weights (or none), pin and record the
downloaded tree's date/ETag in the output, and gate the feature on a truth simulation.

### P0-8. Insertions are matched against the base at the anchor position, so reference samples "carry" them

`evehap/core/phylotree.py:53-63`; `evehap/core/profile.py:166-180`; `evehap/adapters/vcf.py:224-228`; `evehap/adapters/hsd.py:226-243`

`12310.1A` is stored as `Mutation(position=12310, derived="A")` and tested with
`profile.is_derived(12310, "A")`. rCRS has A at 12310, so every sample covering 12310 "has" the
insertion. When the inserted base differs from the anchor base (`42.1G`, anchor T) no sample can have it.
`.XC` insertions are stored with derived `"XC"` and never match.

Evidence: `reviewer-verified`, `expE.py` and `expC.py`. Truth = the *parent* of every node defined only
by an insertion whose first base equals the rCRS base, perfect VCF:

```
rcrs:     8/8  called the insertion child, all high    H1c -> H1c15 1.000, U4a1a -> U4a1a1, C4 -> C4a'b'c,
                                                         R0a -> R0a+60.1T, C5 -> C5b, M7c1c3 -> M7c1c3i
rsrs:     9/9  (8 high)   H6b -> H6b1 0.986, H40 -> H40a, L2b -> L2b3, C4 -> C4a'b'c
mitoleaf: 10/10
truth H1a3a2 (42.1G): called H1a3a (ancestor) in VCF, FASTA and BAM; "42G" scored absent in all formats
```

C4 → C4a'b'c is a call that changes a population-level conclusion (East Asian/Siberian C4 substructure).
The poly-C length variants (`315.1C`, `309.1C`, `16193.1C`, `573.XC`, `5899.XC`) get the same treatment:
the rCRS base at 315, 309 and 16193 is C, so those three are "present" in every sample. HSD stores the allele as `"+C"`, which matches nothing, so HSD disagrees with the other formats.

Fix: represent insertions as their own event keyed `(position, ".1", bases)`; have each adapter emit
insertion observations (VCF: ALT longer than REF; BAM: CIGAR `I`; FASTA: reference-gap columns; HSD: as
written); score an insertion only when the adapter can observe insertions, otherwise leave it out.
Exclude Haplogrep's hotspot list (below) from scoring.

### P0-9. `--damage-filter` does nothing

`evehap/cli.py:333, 360-363`; `evehap/core/classifier.py:716-718`; `evehap/core/damage.py:160-161`; `evehap/adapters/bam.py:184, 263-272`

The CLI creates a `DamageFilter` and hands it to `Classifier`, which calls
`filter_profile(profile)`. `filter_profile` returns the profile unchanged unless
`remove_potential_damage=True`, and nothing passes that. The read-level filter in the BAM adapter
(`should_filter`) is only used when the filter is passed to `adapter.extract_profile(...)`, and the CLI
calls `adapter.extract_profile(input_file)` without it. The JSON field `damage_filtered` stays `false`.

Evidence: `reviewer-verified`, `expD.py`. BAM with 30% C>T / G>A at read ends, 5x, 60-bp reads:

```
$ evehap classify mix.md.bam --tree-type rcrs -q --output-format json                  > nf.json
$ evehap classify mix.md.bam --tree-type rcrs -q --output-format json --damage-filter  > df.json
$ cmp nf.json df.json        # identical; also identical for --method traversal and for --tree-type rsrs/traversal
"damage_filtered": false
```

(The `rsrs`/auto pair differed only in the 16th decimal of one alternative's score; see P2-2.) The README
tells aDNA users that the flag will "automatically detect and filter potentially damaged bases". It is a
silent no-op, and at 1x with 30% end damage 20% of calls are wrong (P0-4 table).

Fix: pass the filter to `extract_profile` for BAM/CRAM, set `damage_filtered`, and report how many bases
were masked. Do not ship `filter_profile(remove_potential_damage=True)` as written: without a reference
it removes *every* observation whose allele is T (line 196-199), and with one it removes every C>T and
G>A variant in the genome, which deletes most haplogroup-defining transitions. Fix the strand logic first
(P1-1). Refuse the flag for VCF/FASTA/HSD/microarray input, where there are no reads to filter.

### P0-10. Any ALT allele in a VCF is treated as the sample's allele, whatever its fraction

`evehap/adapters/vcf.py:159-187, 268-280`

For a genotype `0/1` the loop skips allele index 0 and stores only the ALT allele in `alleles`, so
`major_allele` is the ALT even when `AD` says it is 2% of reads. `FILTER` is never read. There is no
`HETEROPLASMY` warning because only one allele was stored.

Evidence: `reviewer-verified`, `expA_make.py`. A VCF in which every U5b1-defining site is
`GT:AD:DP 0/1:98,2:100` (a sample that is 98% rCRS), and one in which every record has `FILTER=LowQual`:

```
U5b1.het2pct.vcf.gz    U5b1  1.0000  high  1.0000  100.0  kulczynski  (no warning)
U5b1.filtered.vcf.gz   U5b1  1.0000  high  1.0000         kulczynski  (no warning)
```

Mitochondrial callers (Mutect2 mitochondria mode, mity, mtDNA-Server) report low-level heteroplasmies and
NUMT artefacts as `0/1` with `AF`/`AD`; this adapter promotes every one of them to a fixed difference.
`star.vcf.gz` shows the same code turning `ALT=G,*` with `GT=2` into mutation `73*` and `<NON_REF>` into
`150<` in `extra_mutations`.

Fix: build the allele-frequency dict from `AD`/`AF` including the reference allele; call the major
allele; flag sites between 10% and 90% as heteroplasmic and leave them out of scoring (or score with
both); skip records whose `FILTER` is not `PASS`/`.` by default; ignore `*` and symbolic alleles.

---

## P1 — misleading output, crashes, unverifiable claims

### P1-1. `evehap damage` assigns the wrong substitution to reverse-strand reads, and reports "modern DNA" when it could not measure

`evehap/core/damage.py:111-131, 268-278, 292-299, 314-336, 341-342`; `evehap/cli.py:464-489`

For a reverse-strand read the code swaps the ends and then still looks for reference C / read T at the
5' end. In BAM (reference) orientation a double-stranded library shows C>T at the alignment's left end
and G>A at its right end on *both* strands; a reverse read's 5' end is the right end, where the damage
appears as G>A. Half the damage is therefore invisible. `should_filter` has the same logic.

Evidence: `reviewer-verified`, `expD.py`. Simulated 30% / 15% / 7.5% at the three terminal positions
(expected mean over the 3-base window ≈ 17.5%):

```
all-forward reads   C>T 5' 17.98%   G>A 3' 16.73%   ANCIENT
50/50 strands       C>T 5'  8.90%   G>A 3'  8.05%   ANCIENT     (half the true rate)
all-reverse reads   C>T 5'  0.15%   G>A 3'  0.37%   "consistent with modern DNA"
no MD tag           Reads analyzed: 1,384   0.00% / 0.00%   "consistent with modern DNA"
contig NC_012920.1  Reads analyzed: 0       0.00% / 0.00%   "consistent with modern DNA"
```

The last two are silent failures: `get_aligned_pairs(with_seq=True)` needs MD, the exception is swallowed
and the read still counted; the contig list omits `NC_012920.1`; a bare `except Exception: pass` wraps
the whole loop. The 3% `is_ancient` threshold is applied to a 3-base average with no minimum count.

Fix: in reference orientation count C>T at the left end and G>A at the right end regardless of strand
(for single-stranded libraries, C>T at both ends on the forward strand and G>A at both on the reverse:
make library type an option). Use the reference FASTA rather than MD. Print "could not estimate" when no
informative bases were seen, give per-position rates and counts, and exit non-zero on failure.

### P1-2. The `rcrs` tree is PhyloTree-FU 1.2, not PhyloTree Build 17, and nothing says so

`evehap/cli.py:29-42, 186, 730-749`; `evehap/data/phylotree/tree-rcrs.xml`; `README.md`

Checksums against the public Haplogrep tree releases (`$PG/hg3`):

```
evehap/data/phylotree/tree-rcrs.xml   07275e7a32f2d9dd…  == phylotree-fu-rcrs 1.2 and 1.3 tree.xml (6,380 haplogroups)
                                                          != phylotree-rcrs 17.0–17.3 tree.xml (5490d37565036540…, 5,435)
evehap/data/phylotree/weights-rcrs.txt 5328a963015f1715…  == phylotree-fu-rcrs weights.txt
evehap/data/phylotree/tree-rsrs.xml   6f517e79d3148abe…  == phylotree-rsrs 17.0–17.2 tree.xml (5,435)
evehap/data/phylotree/weights-rsrs.txt c58538f6cb76cf53…  == phylotree-rsrs weights.txt
evehap/data/reference/rCRS.fasta      identical to phylotree.org/resources/rCRS.fasta (16,569 bp, N at 3107)
```

So the files are intact, and the rcrs tree is the Forensic Update of Dür et al. 2021. That is a
reasonable default (it is Haplogrep 3's), but: the README and CLI never name it or cite it; 945 of its
6,380 names carry `*` (`H1ay*2`, `K1a4c1*1a`, `H2a1*`), which are FU cluster labels and not PhyloTree
Build 17 haplogroups; `evehap version` prints "~2400 haplogroups" for it; `--version` and `version` print
0.1.0 for release 0.1.1; and no output format records which tree, tree version or weights were used.
A user comparing against AADR or literature calls (Build 17 names) will see `*` names with no
explanation, and the two bundled trees do not share a name space (`--tree-type rsrs` has no `*` names).

The trees are also not current: PhyloTree Build 17 is from 2016; Haplogrep's registry now also lists
FamilyTreeDNA Mitotree 2026.05.06 (non-commercial), and mitoLeaf is updated continuously.

Fix: document tree identity, version and citation (Dür et al. 2021; van Oven 2015) per `--tree-type`;
explain `*`, `+`, `+@`, `(…)` and `!` in emitted names; print tree name/version/checksum in JSON and as a
TSV comment line; correct the node counts and version strings; add an `--tree-type rcrs-build17`.

### P1-3. Deletions: left-aligned VCFs, FASTA and HSD ranges are not normalised to PhyloTree nomenclature

`evehap/adapters/vcf.py:213-223`; `evehap/adapters/fasta.py:92-103, 229-248`; `evehap/adapters/hsd.py:63-67, 245-260`; `evehap/adapters/bam.py:334-345`

PhyloTree places indels at the 3' end of a repeat (`8281-8289d`, `249d`, `523-524d`). VCF normalisation
(`bcftools norm`, GATK) places them at the 5' end (`8271-8279`). Haplogrep ships `rules.csv` for exactly
this (`8271d … 8279d → 8281d … 8289d`); eveHap bundles neither that file nor an equivalent.

Evidence: `reviewer-verified`, `expC.py rcrs`: 16 nodes whose own branch carries an indel:

```
vcf (3'-placed, as the tree writes it)  exact 15, ancestor 1
vcf-leftaligned                         exact 9,  ancestor 7     H27e -> H27, T2f -> T2+16189, H2a5b1 -> H2a5b
fasta (pairwise aligner)                exact 8,  ancestor 8     T2b15 -> T2b, H1f1a -> H1f1 (conf 1.000)
bam                                     exact 15, ancestor 1     deletions never observed (positions "uncovered")
hsd                                     exact 13, descendant 1, other 2
```

The Asian/Polynesian 9-bp deletion (B4'5) is the best-known mtDNA marker there is, and a left-aligned VCF
or an unaligned FASTA loses it. In BAM, `count_coverage` ignores deletions and insertions entirely, so no
indel-defined branch can ever be confirmed from reads. In HSD, `8281-8289d` is recorded at 8281 only,
while the tree lists nine single-base deletions (`uncovered=8`).

Fix: normalise every adapter's indels to PhyloTree placement (3' shift within the repeat, or apply
`rules.csv`); expand range deletions; read CIGAR `D`/`I` in the BAM adapter; treat a deleted base as an
observation of `-`.

### P1-4. `quality` contradicts `confidence`, and a coverage of 0.14% is still called `high`

`evehap/core/classifier.py:760-763, 813-818, 882-905`

`quality` uses `best_score`; `confidence` uses the coverage-adjusted value. Hence
`U5b1b1g1a 0.3000 high 0.0014 LOW_COVERAGE` and every `high` in the P0-3/P0-4 tables. `confidence` is a
similarity score, not a probability, and does not fall as candidates tie: the top five candidates in the
aDNA file the project's own validation produced are all 0.4506. The clamp `min(1.0, score)` creates exact
ties whose winner depends on dict order.

Fix: one quality rule based on the adjusted confidence, the number of informative observed sites, and
the margin to the best competitor outside the called node's path; emit the tied set (or their MRCA) when
the margin is zero.

### P1-5. The rCRS sequence itself cannot be called `H2a2a1` with the rCRS tree

`evehap/core/classifier.py:251-252`

`H2a2a1` is the root of the FU tree and has no mutations, so its score is hard-wired to 0.0.

Evidence: `reviewer-verified`: `evehap classify $PG/a/rcrs_self.fasta --tree-type rcrs -q` →
`rCRS  H77  0.0713  low  0.9999`. (With `rsrs`: `H2a2a1 0.9579 high`. With mitoLeaf: `M39 0.021 low`.)

Fix: score the root as a perfect match when the sample has no tree-informative variants.

### P1-6. RSRS tree: confidence depends on distance from rCRS, and backbone nodes are mis-called

`evehap/core/classifier.py:199-224, 263-310`; `README.md:300`

The sample is compared with rCRS while the tree's mutations are RSRS-polarised. Variants that are simply
the RSRS state (73G, 263G, 750G, …) are "sample variants" that no RSRS-tree node expects, so they dilute
`sample_weight` for lineages far from H, while rCRS-state alleles on the H path are "found" by reference
fill. The README says the tool "automatically handles the translation"; there is no translation.

Evidence: `reviewer-verified`, perfect VCFs, `--tree-type rsrs`:

```
truth=mtMRCA        -> L3d3a  0.317 low        truth=L1'2'3'4'5'6 -> L3d3a 0.447 low
truth=L3            -> W3a1d  0.887 medium     truth=L0  -> L0 0.701 medium
truth=M  -> M 0.863 medium    truth=K1a -> K1a 0.881 medium    truth=H -> H 0.954 high   truth=U5b1 -> U5b1 0.987 high
```

Baseline quality labels for *correct* calls: rcrs 177/177 `high`; rsrs 123 `high`, 47 `medium`, 1 `low`.
The label tracks the haplogroup's distance from the European reference, not the data.

Fix: convert the sample to RSRS-relative variants (apply the 52 rCRS→RSRS differences) before scoring
against an RSRS tree, or convert the tree to rCRS polarity at load.

### P1-7. FASTA: only the first record is classified; fragments, rotated and reverse-complemented sequences are not detected

`evehap/adapters/fasta.py:60-72, 119-138, 399-419, 229-275`

Evidence: `reviewer-verified` (`expA_make.py`, CLI, both trees):

```
U5b1.multi.fasta   -> first_is_rCRS  H2a2a1 0.9579 high      second record never mentioned
U5b1.hvs1.fasta    -> H27e 0.2329 low  coverage 0.9999        377-bp HVS-I fragment; gaps counted as covered deletions
U5b1.rot.fasta     -> U5a'b 0.3803 low coverage 0.9999        same genome starting at position 8001
U5b1.revcomp.fasta -> "No samples successfully classified"   (alignment error)
random.fasta       -> "No samples successfully classified"
allN.fasta         -> unknown 0.0000 low                      (correct)
```

A multi-FASTA is the normal way to distribute mtDNA genomes; classifying one record and exiting 0 is a
silent data loss. Global alignment of a fragment marks all 16,192 unaligned reference positions as `-`,
which the profile counts as coverage. IUPAC codes are split into equal frequencies and the tie is broken
alphabetically (`profile.py:58-62`), so `R` is read as `A` and `Y` as `C` (suspected, from reading).

Fix: classify every record; use semi-global alignment and mark unaligned reference ends as uncovered;
try the reverse complement and a rotation when identity is low and say so; treat IUPAC ambiguity as
uncovered (or heteroplasmic), never as a base.

### P1-8. No check that the input is in rCRS coordinates (hg19 chrM / NC_001807)

`evehap/adapters/bam.py:136-141, 215-217, 279-320`; `evehap/adapters/vcf.py:306-327`; `evehap/core/profile.py:40-43`

hg19's chrM is the Yoruba sequence NC_001807 (16,571 bp). Aligning it to rCRS (`$PG` scratch run) gives
offsets +2 for rCRS 310–3106, +1 for 3108–16182, +2 for 16183–16569. The BAM adapter takes whatever
contig is called chrM, compares by index with rCRS, and reports the result.

Evidence: `reviewer-verified`, `expY.py`: reads drawn from NC_001807 itself, header `chrM LN:16571`
(truth for that genome: `evehap classify yoruba.fasta --tree-type rcrs` → `L3e2b1a1 0.9318 high`):

```
yoruba_hg19_full.bam  --tree-type rcrs -> H2a2a1e 0.5005 low     (info: "Variants from reference: 11574")
yoruba_hg19_full.bam  --tree-type rsrs -> M51b1b  0.1883 low
```

No warning. A position above 16569 raises `ValueError('Position 16570 out of range')` inside the
adapter, which the CLI reports as a per-file error (suspected for a BAM that covers the last two bases;
the constructor behaviour is verified).

Fix: check `@SQ LN` (16569) and, when present, `M5`
(rCRS = `c68f52674c9fb33aef52dcf399755519`); for VCF check the `##contig` length; refuse 16571 with a
message naming NC_001807, or lift over with the fixed offset table.

### P1-9. Recurrent/hotspot positions are scored like any other; the hotspot list is not bundled

`evehap/core/phylotree.py:190, 483-492`; `evehap/output/result.py:15-23`

`Phylotree.hotspots` is always empty and `HOTSPOT_VARIANT` is never emitted. Haplogrep's tree YAML
excludes `315.1C 309.1C 309.1CC 523d 524d 524.1AC 524.1ACAC 3107d 16182C 16183C 16193.1C 16193.1CC
16519C`; the copy of that YAML in the repository's `data/phylotree/` is unused and not packaged.

Evidence: `reviewer-verified`, `exp2.py`, rcrs tree, 100 nodes: toggling the state of 1 / 2 / 3 of
{16519, 152, 195, 146, 16311, 16189, 16129, 150} gives exact 95 / 91 / 89 with 1 / 4 / 6 wrong calls
labelled `high` (baseline 96, 0 wrong). Five private transitions at non-tree positions change nothing.

Fix: load the hotspot list from the tree's YAML, exclude those polys from scoring, emit the warning.

### P1-10. 23andMe / AncestryDNA adapter

`evehap/adapters/microarray.py:184-190, 212-215, 222-225, 248, 285`

- `reviewer-verified`: with 3,000 tree positions genotyped perfectly and all probes named `rs…`, exact
  recovery is 68–72% (baseline table); wrong calls are labelled `medium`.
- `suspected`: `rsid_only=True` discards every probe whose ID does not start with `rs`. On real 23andMe
  chips most mtDNA probes are internal `i…` IDs, so the real-file marker count will be far below my test.
- `suspected`: the "build 36" correction subtracts 1 from every position above 310. If build-36 files are
  in Yoruba coordinates the correct offsets are −2 / −1 / −2 by segment (P1-8); the detection also
  triggers on the substring "hg18" or "build 36" anywhere in the header.
- `reviewer-verified` (code + JSON): `ref_allele="N"` makes every genotyped position a "variant", so
  `extra_mutations` lists reference alleles as private mutations.
- AncestryDNA: only chromosome `26` is read, although `MT_CHROMOSOMES` lists five names.

Fix: use the rCRS base as `ref_allele`; keep `i` probes; validate coordinates by checking that most
genotypes equal the rCRS base at the stated position, and pick the offset table that maximises it;
report the number of mtDNA markers used; apply the P0-4 fix so sparse data backs off to an ancestor.

### P1-11. Multi-sample VCFs: one sample per run, silently

`evehap/adapters/vcf.py:115-125`; `evehap/cli.py:233, 360-367`

Evidence: `reviewer-verified`: `evehap classify multi.vcf.gz --tree-type rcrs -q` (3 samples) prints one
row, `S_U5b1`, exit 0. 1000 Genomes and gnomAD-style chrM VCFs are multi-sample.

Fix: classify all samples by default; `--sample-id` to restrict.

### P1-12. Contig naming is inconsistent between adapters

`evehap/adapters/vcf.py:19`; `evehap/adapters/bam.py:18`; `evehap/core/damage.py:272`; `evehap/data/reference/rCRS.fasta`

Evidence: `reviewer-verified`: VCF and BAM accept `chrM`, `MT`, `chrMT`, `M`, `NC_012920.1`; `damage`
does not accept `NC_012920.1` (P1-1); a VCF whose contig is `rCRS` (the name in the tool's own
reference) is treated as having no mtDNA (P0-1). The sample ID for `U5b1.NC.bam` is `U5b1.NC` while
`U5b1.MT.bam` becomes `U5b1`.

Fix: one shared contig resolver (names plus "the only contig of length 16569"), used everywhere, that
raises when nothing matches.

### P1-13. Tree-file IUPAC and odd polys are dropped without a count

`evehap/core/phylotree.py:66-74`

15 heteroplasmy-coded polys (`16172Y`, `16241R`, …) and 28 bare-number polys (`8289`) in the FU tree, and
about 450 IUPAC polys in mitoLeaf, are discarded silently. The regex class `[A-CGTUN]` also accepts `B`,
`U` and `N` as alleles. Evidence: `reviewer-verified` (`polys.py`).

Fix: an explicit grammar with a named outcome for each form, and a load-time summary.

---

## P2 — quality, structure, tests

- **P2-1. Emitted names contain trailing spaces and typographic quotes** (`tree-rsrs.xml`, passed through
  untouched): `'L0a1a+200G '`, `'R+16189T! '`, `'U4b1+146T! 152C! '`, `'M4’’67'`. `reviewer-verified`.
  Strip and normalise at load; they break joins on the TSV.
- **P2-2. Scores vary in the last decimal between runs** (`classifier.py:273`, iteration over a set of
  `(int, str)` tuples under hash randomisation): `0.9728563506063946` vs `…949` for identical commands.
  `reviewer-verified`. With exact ties (P1-4) this can change the reported haplogroup; sort before summing.
- **P2-3. Every VCF takes the "microarray" weighting** (`classifier.py:316-321`): the switch is
  `len(profile.observations) < 1000`, and a VCF profile only ever holds variant sites. `suspected` effect.
- **P2-4. `HETEROPLASMY` fires at depth 2** (`profile.py:70-80`, `classifier.py:923-928`): one discordant
  read of two is 50%. The fixture `ERR1341839` (mean depth 1.2) gets the warning. Require a minimum depth
  and minor-allele read count. `LOW_DEPTH` is a mean over covered positions only; depth prints unrounded.
- **P2-5. `Mutation.weight`, `Mutation.ancestral` and `RCRS_REFERENCE` are dead** (`phylotree.py:18, 71,
  382`): ancestral is always `N`; weights are looked up again by string in the scorer, with 5.0 for misses.
- **P2-6. `3107`**: a VCF record `3106 CN>C` becomes private mutation `3107-`; `3107d` is in Haplogrep's
  hotspot list. `reviewer-verified` (`star.vcf.gz`).
- **P2-7. Circular genome**: no adapter handles reads or sequences spanning 16569/1, or BAMs aligned to a
  shifted/doubled reference; not tested here beyond the rotated FASTA (P1-7). `suspected`.
- **P2-8. `rsrs` and `rcrs` calls disagree on the same sparse data** with no indication which to trust:
  fixture `ERR1341839` → `K1a1b1*2` (rcrs) vs `H5a2a` (rsrs), both `low`. `reviewer-verified`.
- **P2-9. No truth-based test in the suite.** The simulation in `$PG/sim.py` + `exp1.py` (about 250
  lines) would have caught P0-2 through P0-8. Add it, per tree and per adapter, to CI, and run it against
  the installed wheel.

---

## Data integrity summary

| file | status |
|---|---|
| `tree-rcrs.xml`, `weights-rcrs.txt` | byte-identical to Haplogrep `phylotree-fu-rcrs` 1.2 / 1.3 (2021-11-29); unlabelled (P1-2) |
| `tree-rsrs.xml`, `weights-rsrs.txt` | byte-identical to Haplogrep `phylotree-rsrs` 17.0–17.2 (Build 17, 2016-02-18) |
| `rCRS.fasta` | byte-identical to phylotree.org; 16,569 bp, `N` at 3107; contig named `rCRS` |
| `RSRS.fasta` | not bundled (only a stray `.fai` in the repo-root `data/`); download works; 52 differences from rCRS, `NN` at 523–524 |
| mitoLeaf `tree.json` | downloads (16.0 MB, 6,409 nodes, 2026-08-19); unusable with the current parser (P0-7) |
| Haplogrep `rules.csv`, hotspot list | not bundled (P1-3, P1-9) |

## Not done

- Real data. The 1000 Genomes / AADR / Haplogrep3 material on the owner's Linux machine was listed but
  the copy step was blocked by the session's permission policy, so nothing here is compared against
  Haplogrep3 output or published calls. The listing showed `aadr_comprehensive_calls.tsv` with eveHap
  HSD calls such as ground truth `U5b` → `U5b2b3a1a` with five candidates tied at 0.4506, consistent
  with P0-3/P0-4; that deserves a proper comparison.
- A side-by-side run of Haplogrep 3 on the simulated inputs.
- CRAM, FASTQ adapter, AncestryDNA files, real 23andMe exports, NUMT-contaminated BAMs, mixed-sample
  (contamination) BAMs, single-stranded-library damage, reads spanning the origin.
- The `rsrs` half of the degradation table (P0-4) had only reached the VCF rows when this was written
  (perfect 96 exact; +5 recurrent transitions 95; 3 hotspots toggled 94); the FASTA-missingness and
  low-depth BAM rows for `rsrs` will be in `$PG/e2_auto.log`.
- `validation/` scripts and their accuracy thresholds were not run.
