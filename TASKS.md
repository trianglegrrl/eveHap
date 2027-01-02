# eveHap Review Tasks

Merged findings from five reviewers (2026-12-02), against `01b3117` (v0.1.1).
Tracker: https://claude.ai/artifact/UGuLspUA9bvWvxzhPKu6Gc (built from this file by `docs/review/build_tracker.py`).
Status lives there; this file is the source list.

Evidence: `reviewer-verified` = a reviewer ran it and saw the failure; `suspected` = from reading the code.
"Lead reproduced" = the merging session re-ran it on 2026-12-02 and saw the same result.

Reviewers: PG population-genetics / mtDNA bioinformatician, PR emeritus professor of statistical genetics,
PD CS postdoc, AI AI-built-code expert, SR security/reliability/release engineer.
Full reports are in `docs/review/2026-12-02/`. Finding ids below (for example `PG P0-4`) point into them.

## What works today

Complete, clean, full-coverage input as indexed VCF, FASTA or BAM, run from a source checkout against the
two bundled trees: 98-99% exact on the rCRS tree and 95-98% on RSRS, on error-free samples built from the
tool's own trees (PD, all nodes; PG and PR agree). Everything else on this list is outside that regime.

| Input (error-free synthetic) | rCRS tree exact | RSRS tree exact | Source |
|---|---|---|---|
| Indexed VCF | 98.9% | 95.4% | PD, all nodes |
| FASTA | 98.0% | 96.1% | PD, 1,000 nodes |
| BAM, checkout | 99.2% | 97.7% | PD, 600 nodes |
| BAM, PyPI wheel | 72.0% | not run | PD, 300 nodes |
| HSD | 54.2% | 53.9% | PD, all nodes |
| 23andMe-style, `i*` probe ids | 35.1% | 27.1% | PD, 1,000 nodes |
| 23andMe-style, all `rs*` ids | 77.4% | 73.3% | PD, 1,000 nodes |
| `--method traversal`, VCF | 13.0% | 3.5% | PD |
| mitoLeaf tree, VCF/FASTA/BAM | 85.0% | n/a | PG, 180 nodes |

## Decisions

Made by the owner on 2026-12-02:

- **Full five-role review**, as yallHap had.
- **Target version 1.0.0.**
- **Licence becomes MIT**, provided the bundled data allows it. SR found that it does, on condition that the
  upstream MIT notice ships with the package (L3). Earlier releases stay under PolyForm Noncommercial.
- **History is rewritten at release**, not before, and pushed with the release (L12). Ask again before any
  force-push.
- **Validation datasets:** 1000 Genomes against Haplogrep3, AADR ancient samples, HGDP BAMs (C3).

Made by the owner on 2026-12-02, after the review:

- **No-call rule (A1):** back off to the ancestor, `NA` at the floor. Never report a node whose own defining
  mutations were unobserved; report the deepest ancestor with observed derived support, or the common
  ancestor of tied nodes; report `NA` below a minimum number of informative sites. Thresholds come from the
  simulation tables (C4).
- **`--method traversal` is removed for 1.0.0 (A5)**, with its README recipe.
- **mitoLeaf (A9) and consumer arrays (A12) are both fixed for 1.0.0**, not labelled experimental. A12 needs
  a real 23andMe or AncestryDNA export to test against; none was available to the reviewers.
- **`--tree-type` defaults to `rcrs` (D1).** `--tree-type rsrs` selects the other bundled tree; `--tree PATH`
  stays for custom files.
- **A 0.1.2 hotfix ships first (L13)** with the B1 reference-loading fix alone, because the released 0.1.1
  gives wrong BAM calls. The owner approves the tag and upload.
- **Work happens on `review-fixes`**, one task per commit, failing test first. Nothing is pushed without the
  owner's say-so.

Made by the owner on 2026-12-03, after the review of the damage and BAM batch:

- **`--min-depth` stays at 1 (A19).**
- **The damage verdict for no excess reads "no terminal damage detected"**, not "consistent with modern DNA"
  (A14): a UDG-treated ancient library shows none either.
- **The read-end filter stays reference-free (A7):** it drops every T at a read's left end and every A at
  its right end, whatever rCRS has there.
- **A library-type option is added for 1.0.0 (H6):** single-stranded libraries carry C>T at both ends, and
  the estimate and the filter must follow the library.
- **An HSD line with no range still has its deletions moved to the tree's placement (A24)**, unless a
  variant listed on the line is in the way: reporting a deletion means that stretch was sequenced.
- **CRAM is decoded with the bundled rCRS under the file's own contig name (B15)** once the contig has been
  checked to be rCRS, so no `--reference` is needed; to be confirmed first on a 1000 Genomes CRAM.

Made by the owner on 2026-12-03, after the review of the damage follow-up batch:

- **The damage verdict value is `no damage`** (renamed from `modern`), with the wording above.
- **`--min-major-fraction 1.0` means every read agrees:** the one-discordant-read allowance does not apply
  at 1.0.
- **Duplicate and QC-fail reads are not votes in the BAM consensus (A28):** fix for 1.0.0.
- **`evehap damage` measures both the double-stranded and the single-stranded model and says which fits
  (H6).** It does not switch `--library-type` on its own.
- **Deletion shifting wraps across the origin (A24):** `16569d` and a deletion at position 1 are the same
  event where the sequence allows it.

Made by the owner on 2026-12-03, after the review of the back-off round 2 and adapter batches:

- **The damage-like rule stays, within 20 bases of a read end (A1, A31)**, not 10: with damage that decays
  over 20 bases, 10 gave 28 wrong calls against 12 at 20. A test fixes the value. The filter's mask stays
  at 3 bases. Both to be checked on real libraries (C3).
- **A backed-off call's confidence number is capped as its label is (G9)**, so that filtering on the number
  does not read it as "high".
- **Contradicted ancestors (A30) are not in 1.0.0:** the measured rule costs more exact calls than it
  removes wrong ones; it waits for A17's weights.
- **Soft-clipped bases count towards the distance from a read end (A29)**, as now; documented.
- **`evehap damage` names a library from at least 10 terminal bases (H6)**, as now.
- **`classify --damage-filter` warns when the measured fit disagrees with `--library-type` (H6).** A
  warning only; nothing switches.

- **The root is `NA` unless it is positively supported (A26):** a root reached because nothing below it had
  evidence is not a call; the root is reported only when the sites defining the branches just below it
  were observed and the sample is ancestral at them (the RSRS itself).
- **A library's signal counts as absent only when measured on at least 10 bases (H6)**, as for naming one;
  ERR1341839 becomes "cannot tell".
- **1.0.0 requires Python 3.10 or newer (L):** 3.8 and 3.9 are past end of life, click 8.2 (which the
  tests need) does not install on them, and yallHap already requires 3.10. `click>=8.2`; CI runs 3.10
  upwards; the changelog says so.
- **`backed_off_to` stays as a JSON field (A26)** on rows whose back-off ended at an unconfirmed root.
- **`evehap damage` still exits 1 when the requested library model measured nothing (H6):** it does not
  report the other model's numbers instead. Only the message changes: it names the model that measured
  nothing and, when the other model counted bases, says how many and that `--library-type` will report
  them. The case needs a file of a handful of reads, where any rate would be noise.
- **The confidence is printed to three decimals in every format, JSON included (G13)**, and the quality
  label is read from that printed value, so a number and its label cannot disagree. The changelog says so.
- **An HSD range field with a stray comma before `;` (`16024,;16569`) is read as two positions (A6)**,
  provided the review of that change finds it safe: it is not a lost range dash.
- **A root call is "high" only when every site that confirms the root was observed (A26);** otherwise it
  is capped like a backed-off call.
- **The root's difference limit scales with the share of the genome observed (A32)**, so that a distant
  sample with part of its sites missing is not called the root. To do after the review of the root rule.

Made by the owner on 2026-12-04, after the reviews of the input-handling and release batches:

- **Every row names its input file (B3, B6):** an `input` field, first column in TSV, holding the path as
  typed. A whole-file failure leaves `sample_id` empty rather than putting the path there.
- **A sample id repeated within a file fails every row with that id (B3);** nothing is renamed with a
  suffix, since that would put ids in the output that are not in the file.
- **A tree that loads with only a warning does not change the exit code (B6):** the code says whether the
  inputs were classified. A strict mode is a separate option nobody has asked for.
- **An interrupted `classify` writes the rows it has finished and exits 130 (B6).**
- **HSD lines starting with `#` are comments (B3).**
- **The sdist does not ship the tests (L5):** a working suite would also need the repository's data and
  helpers; the tests are run from a clone.
- **Text output prints the confidence as the same three-decimal number as TSV and JSON (G13)**, not as a
  percentage, so a number and its label cannot disagree in any format. The changelog says so.

Made by the owner on 2026-12-05, after the review of the `--tree-type` default:

- **Every row records which tree was used (D1):** a `tree` field in TSV, JSON and text, holding `rcrs`,
  `rsrs`, or the path of a custom tree as typed. With the default in place the output otherwise carries
  no record of the tree, and the pipelines hide the stderr line with `-q`. It is its own field, not part
  of `method`, which names the scoring method.

Made by the owner on 2026-12-05, accepting the lead's recommendations on eight open questions:

- **The root difference limit stays scaled by the share of the genome observed (A32).** The stricter
  limit is kept.
- **Coverage is printed to five decimals and depth to two decimals rounded down (G13).** The changelog
  says so.
- **A FASTA fragment loses 40 bases at each end.** The margin is counted in the sample's own bases.
- **A sequence 10–25% diverged from every node is not refused.** The refusal rule is not tightened. A
  warning for a sequence far from every node is wanted, and is not yet written.
- **A damaged root gets a `DAMAGE_SUSPECTED` hint (A32).** The count of differences from the root is
  not changed: every called non-rCRS base still counts.
- **Indels are read in the tree's notation before scoring (A21).** This blocks 1.0.0.
- **The BAM reader is to read insertions and deletions from reads (A21).** This is a 1.0.0 item.
- **Smaller points:** the test files stay formatted with black; no Codecov upload for 1.0.0; the lost
  hint "Make sure the tree file is valid…" is not restored; the Nextflow parameter is named `tree_type`;
  JSON coverage may print as `6e-05`.

Made by the owner on 2026-12-07, accepting the lead's recommendations unless noted:

- **Scoring fix (A17, A25, A30):** for BAM input, a node whose parent branch is wholly unobserved needs
  at least 2 strong supporting states of its own (gap2). For every input, a node is refused below an
  ancestor branch with no support and a conflict, counting conflicts only at states on fewer than 10
  branches (a30r10; replaces A30's rule as written). A17's literal fixes follow, remeasured on the VM. A
  call supported only by hotspot states (on 20 or more branches) is never labelled "high", instead of
  the rec20 rule.
- **BAM indel thresholds are accepted as they are:** a 15% read share for a minor allele, reads under
  50 bases not used to set an indel's region, and a read starting inside a run not counted toward its length.
- **Warnings are split:** `AMBIGUOUS_BASE` for an IUPAC code in FASTA or HSD, `HETEROPLASMY` for a VCF
  0/1 genotype.
- **Sample names keep their escaping:** control and invisible characters (joiners, direction marks) are
  printed escaped in TSV and text.
- **Validation (C3) runs on fresh public downloads on the popmix-fast VM**, with source URLs and
  checksums recorded, not on the Razorback copies.
- **Consumer arrays (A12) are checked on Razorback**, where the owner's real 23andMe and AncestryDNA
  exports are. Only a summary (haplogroup, counts, warnings) leaves it; the files and genotypes never go
  to the VM or into the repository.

- **1.0.0 is gated on A, B, C and G:** every wrong-results, crash and input-handling, validation and
  honest-reporting task, plus the D and L tasks needed to publish. E, F, H, I and K go to 1.x unless one
  blocks a gating task.
- **0.1.2 is published (L13):** the owner added the PyPI trusted publisher (release.yml, environment
  `pypi`); the failed v0.1.2 release run was rerun and uploaded the wheel and sdist with provenance.
- **1.0.0 is relicensed to MIT (L3)**, after E1 ships the upstream notices.
- **Author identities (L12): a `.mailmap` only, no history rewrite.** Published commits and the tags
  PyPI was built from stay as they are.

Still to be agreed with the owner at the end: the go-aheads to push, archive on Zenodo, tag, release and
update bioconda.

Made by the owner on 2026-12-09, after 1.1.0 was tagged:

- **1.2.0 is gated on every open task but H2 (the likelihood posterior):** trust (M3, M4, M5),
  features (H1, H3, H7), cleanup (E4-E7, F2, I1-I5, I9, I13, K4-K6), agents and errors (M7, M8,
  M9), and G15 (found in M5's review). D7 (a short README) was added on 2026-12-10.
- **M4's golden set bundles a small subset of the public 1000 Genomes mt FASTA** (about 100-200
  records, with source URL and checksum) in the repository, so CI runs it offline. This is an exception
  to the rule that no person's genotypes are committed, for open, consented 1000 Genomes data only.
- **No cap on the `--damage-filter` minority (I14)** until users ask for one.
- **A bare VCF `0/1` is a mixed site (M5):** a genotype of two or more base alleles with no usable
  `AD` or `AF` is counted in `mixed_sites`, warned `HETEROPLASMY` (the 2026-12-07 split), and not
  scored, as an ambiguity code in FASTA or HSD is.

Made by the owner on 2026-12-10, after the review of b-data (E4-E7):

- **PhyloTree Build 17 rCRS is bundled (E6):** `--tree-type rcrs17` ships in the package like
  `rcrs` and `rsrs` and works offline with no `--tree`; `evehap download` does not fetch it, as
  it no longer fetches RSRS. The Nextflow and Snakemake pipelines offer it too.
- **The test BAMs stay (E7):** public INSDC data from ancient individuals, now documented, is
  enough.

Order: (1) wrong results A, each with a failing test first (K1); (2) crashes and input handling B;
(3) reference data E; (4) validation C; (5) honest reporting G; (6) structure I and performance F;
(7) docs D, packaging L, workflows; (8) features H.

## A. Wrong results (P0)

- [x] **A1** Missing data is rewarded; the scorer never declines to call _(PR, PG, PD, AI; reviewer-verified)_  
  `classifier.py:273-290, 323-329, 371-373, 749-753`: an expected mutation at an uncovered position leaves
  both numerator and denominator, the depth bonus prefers the node with the longest mutation list, and
  `min(1.0, score)` creates exact ties. Error-free data at 60% breadth: 21% wrong, confidence 1.000, 100%
  "high" (PR). FASTA with 50% N: 30 of 100 wrong, all "high"; BAM at 1x: 23 of 100 (PG). Fixture
  `ERR1341819` (6 reads) gets `L1c2b1b*1` from 1 of 99 expected mutations. Fix: report only nodes with
  observed derived support on their own branch, back off to the ancestor or the LCA of tied nodes, remove
  the depth bonus, add a first-class `NA` with a documented exit code (decided: see Decisions).
  _Progress:_ the depth bonus is gone (A22). The call backs off (`core/backoff.py`, 178e97a): start at the
  best-scoring node, or the common ancestor of nodes tied within 1e-9; walk up the phylogenetic tree
  (re-rooted at the RSRS-equal node, mt-MRCA) to the first node whose own branch has at least one observed
  added state and no observed contradiction; `BACKED_OFF` with `backed_off_from` in JSON (TSV columns
  unchanged). Fewer than 20 informative tree positions observed is `NA` with `TOO_FEW_SITES`; no supported
  node is `NA` with `NO_SUPPORTED_NODE`. FASTA N-masked, 400 nodes, rcrs/rsrs, before -> after
  (exact/ancestor/wrong/NA): 50% 285/1/114/0 -> 291/109/0/0 and 268/2/130/0 -> 253/147/0/0; 10% 71/0/329/0
  -> 74/323/1/2 and 84/0/316/0 -> 61/337/0/2; 2% 14/0/386/0 -> 9/257/1/133 and 12/0/388/0 -> 5/263/1/131.
  The three wrong calls left are "low" (R0a2j -> H57 from 64T alone). Full coverage: indexed VCF loses only
  `.X`-defined children (U5a2b1, U4a1a1, now their parent); BAM loses insertion-defined children (A13).
  `ERR1341819` is `NA`. Left: a backed-off call can score 0 (G9); A17 weights untouched.
  _Progress (review fixes, a-backoff):_ one contradiction is tolerated with at least three supporting
  states (2b8b4ac): +15-19 exact on perturbed full VCF/BAM, none becomes wrong on 25 input sets x 2 trees.
  With `--damage-filter`, a C>T/G>A change seen on fewer than 2 reads is not sole support (93c07d2): the
  reviewer's damaged BAMs read with the filter go from 5/97 to 1/3 wrong (rCRS tree, ~1x/~0.1x) and
  12/106 to 0/1 (RSRS tree); without the flag nothing changes (see A25). The root asymmetry did not
  reproduce; the root stays a reportable call on both trees, pinned by a test (ba939ec; see A26).
  `best_haplogroups` lists every tied best node when the call is not one of them, and `backed_off_from`
  is where the walk started (a235dd8). A tree with no RSRS-equal node warns `ROOT_ASSUMED` (ac015b1).
  Degraded truth tests have regression floors an always-NA classifier fails (c1cbb9b).
  _Progress (review fixes round 2, a-backoff2):_ with `--damage-filter`, a C>T/G>A change on one read is
  weak only within 10 bases of a read end (368dbc1; the BAM adapter records each called site's
  `read_end_distance`, soft clips counted as the filter counts them, see A29), and a weak change against a
  branch counts as unobserved, as one for it does (13bb09f). Totals over the reviewer's flat (dmg1x,
  dmg01x) and decaying-rate (ds ~1x, ~0.3x, ss ~1x, with `--library-type`) sets, both trees, wrong/exact:
  rule anywhere 12/1,545, no rule 243/1,890, within 5 bases 20/1,850, within 10 18/1,775, within 20
  16/1,606; a 5-base mask with no rule 18/1,904 (its gain is all on the flat sets, whose damage stops at 5
  bases; on the decaying-rate sets 18 wrong against 11). `ERR1341839 --damage-filter` is `L3'4'6` on both
  trees (was NA): its 4104A is 42 and 43 bases from its read's ends. Weak support no longer counts towards the
  three states that outweigh a conflict (3bb6841). Every `BACKED_OFF` row names `backed_off_from`: a tie
  resolved at its common ancestor names the best node (70f4d8e). `ROOT_ASSUMED` is documented as it
  behaves: on results the back-off decides, including `NO_SUPPORTED_NODE` (89be1e1). Floors tightened to
  the measured values with small margins (859d07b); always-NA, always-root, one-level-up, tolerance-off and
  damage-rule-off classifiers fail 449, 421, 413, 6 and 6 tests. Not done: contradicted ancestors (A30),
  the 10-base cut-off and mask width (A31).
- [x] **A2** A VCF that cannot be fetched is classified as all-reference _(all five; reviewer-verified; lead reproduced)_  
  `vcf.py:141-143, 235-237`: `fetch` raises "fetch requires an index" for every plain `.vcf`, unindexed
  `.vcf.gz`, unindexed BCF or unrecognised contig name (including `rCRS`, the name in the bundled FASTA);
  the handler swallows it. Result: `H2a2a1 0.9579 high` (rsrs) or `H77 0.0713 low` (rcrs), coverage 1.0,
  exit 0. The same 11-variant file gives `R 1.0000 high` once indexed. Fix: iterate the file when there is
  no index; raise when no mtDNA contig or no record for the sample is found.
  _Progress:_ unindexed files are read whole; a header that declares other contigs but not the mtDNA one
  falls back to matching record names; `.bcf` and `.vcf.bgz` are detected; htslib's missing-index line is
  no longer printed.
- [x] **A3** VCF no-calls and absent records count as reference; coverage is always 1.0 _(PR, PG, PD, AI; reviewer-verified)_  
  `vcf.py:128-132, 151-161`, `profile.py:190-191`: `./.` is skipped, then read as reference because
  `assumes_full_coverage=True`. An all-no-call sample, an empty VCF and a VCF with records only on `chr1`
  all give `H2a2a1 0.9579 high`. Fix: a missing genotype is an unobserved position; report coverage as
  unknown for variant-only input unless the user states completeness (flag, gVCF blocks or callable BED);
  zero called mtDNA records is `NA`.
  _Progress:_ no-calls are unobserved; zero called records is `NA` with `NO_CALLED_RECORDS` (which tells the
  user an rCRS-identical sample writes the same file); every no-call is `NA` (`NO_MATCH` replaces
  `unknown`). Reported coverage for a variant-only VCF is now unknown (empty in TSV, `null` in JSON,
  "unknown (variant-only VCF)" in text and `info`); scoring still assumes unlisted positions are reference.
  Records outside 1-16569 are skipped with `OUT_OF_RANGE_RECORDS`. Honouring gVCF blocks or a callable BED
  remains H1.
- [x] **A4** Any ALT allele in a VCF becomes the call, whatever its fraction or FILTER _(PR, PG, PD, AI; reviewer-verified; lead reproduced)_  
  `vcf.py:159-187, 268-280`: only non-reference alleles are stored, so a 3% allele is the major allele and
  no `HETEROPLASMY` warning can fire. A homoplasmic U5a1a1 sample with J1c2 variants at AD 970,30 is called
  `J1c2`; a 98% rCRS sample is called `U5b1 1.0 high`. `FILTER` is never read; `*` and `<NON_REF>` become
  mutations. Fix: build the observation from AD/AF including the reference allele, call the major allele,
  leave sites between two thresholds out of scoring, honour FILTER by default.
  _Progress:_ AD, then a recognised caller's own fraction (mutserve AF, Mutect2 AF, mity VAF; sources cited
  in `vcf_callers.py`), else GT; AF from an unrecognised caller is not read. FILTER honoured
  (`--include-filtered`). Records that name different alleles at one position leave it unobserved; a
  `GT 0` and a `GT 1` record for the same allele do too (A23).
- [x] **A5** `--method traversal` returns wrong haplogroups on error-free data _(all five; reviewer-verified; lead reproduced)_  
  `classifier.py:523-641`. Exact recovery 13.0% (rcrs VCF, 797 of 870 wrong calls "high") and 3.5% (rsrs
  VCF) (PD); `L1b1a8 -> H2a2a1g 1.0 high` (PG). `README.md:42` recommends it for ancient DNA, and
  `classifier.py:652-656` already says it "returns wrong haplogroup". Fix: remove the option and the README recipe (decided).
  _Progress:_ removed (5064f44): `TreeTraverser`, `auto` selection, the README recipe and the Nextflow
  `ancient` profile's `method`. `--method` accepts `kulczynski` and `auto` (the same); `--method traversal`
  exits 2 saying it was removed in 1.0.0. The `method` column stays. SPEC.md still describes it (D5).
- [x] **A6** HSD input ignores the range column and over-calls _(PG, PR, PD, AI; reviewer-verified; lead reproduced)_  
  `cli.py:177-178`, `hsd.py:84-96, 266-286`: `fill_reference=False`, so only listed polymorphisms are
  observed and A1 applies in full. 2,920 of 6,380 rcrs nodes wrong with quality "high", confidence 0.30
  (PD); `H -> L0a2c high` (PG). `--sample-id` is ignored for HSD and unparseable tokens are dropped
  silently. Fix: positions inside the range and not listed are reference; reject or warn on an absent range.
  _Progress:_ the range is read (f1a60e1): unlisted positions in it are rCRS, positions outside it are
  unobserved, coverage is the range's share. `16024-576` wraps; a bad range is an error for the sample. An
  empty, `?` or `.` range observes only the listed polymorphisms and warns `HSD_NO_RANGE`. Unreadable tokens
  are skipped with `HSD_SKIPPED_POLYS`. 400 nodes, rcrs/rsrs: full range 227 -> 400 and 223 -> 400 exact;
  control region only 132 -> 208 and 119 -> 207 exact, the rest an ancestor, none wrong (was 268 and 281
  wrong at "high"). An empty full-range line is H2a2a1. Left: `--sample-id` (B3).
  _Progress:_ ranges as Haplogrep writes them (`1-16569;`, quoted, commas or spaces between segments) are
  read; a line with no haplogroup column keeps its polymorphisms (7ac5794).
  _Progress (a-backoff2):_ two single positions separated by whitespace alone (`16024 16569`) are an error
  naming the range again, not two positions (321dcf8; was NA `TOO_FEW_SITES`, exit 0).
  _Progress (a-backoff3):_ a comma between two single positions (`16024,16569`) is refused the same way
  (8f0853a). Haplogrep separates segments with `;` only, single positions included (genepi/haplogrep3
  `docs/input-formats.md` and example data, `16024-576;1119;8281-8289;8392`); a comma next to a range
  (`16024-16569, 1-576`) still separates.
  _Progress (a-py310):_ 8f0853a refused unambiguous lists (`73,263,315`, `16024-16569,73,263`, with the
  advice "73-263") and still read `16024,,16569`, `16024, ,16569` and `16024,;16569` as two positions. Now
  only a field of exactly two single positions joined by a space or comma (empty segments included) is
  refused: "write 16024-16569 for a range or 16024;16569 for two positions" (ce23f1d). Three or more
  positions, or positions beside a range, are a list as before 8f0853a; that also reads `1-576;16024 16569`,
  refused since 321dcf8, as a range and two positions.
  _Progress (a-root-fix2):_ by lead decision the refusal applies to each `;`-separated segment (b6bd5e2):
  `1-576;16024 16569` and `1-576;73,263` are refused again, same text; a segment of three or more positions
  or with a range beside its positions is a list. `16024,;16569`, refused before for its mixed separator,
  is now two one-position segments and read as two positions (owner to confirm).
  _Note 2026-12-03 (a-fix-km, review-k 2):_ two positions joined by a space or comma of which one is
  outside 1-16569 (`0 5`, `5 16570`, `1-576;0 5`) are reported as outside the range, not as a lost `-`.
- [x] **A7** `--damage-filter` does nothing _(all five; reviewer-verified; lead reproduced)_  
  `cli.py:333, 360-363`, `classifier.py:716-718`, `damage.py:160-161`: the filter never reaches the BAM
  adapter and `filter_profile` returns the profile unchanged. Output is byte-identical with and without the
  flag; `damage_filtered` is always `false`. Fix: pass the filter to `extract_profile` for BAM/CRAM, set
  the field, report bases masked, refuse the flag for input without reads. Depends on A14.
  _Progress:_ done with A15 (c6dfe16): the flag reaches the BAM adapter, which drops a T within 3 bases
  of an alignment's left end and an A within 3 of its right end (read 5' C>T / 3' G>A on either strand),
  without consulting rCRS (a deaminated C where the sample is C and rCRS T would match rCRS). JSON gains
  `damage_masked_bases`; non-BAM input with the flag exits 2. 5x, 30/15/8/4/2% damage, 200 nodes, with the
  flag: rcrs 198/2/0/0 exact/anc/wrong/NA, spurious extras 8.06 -> 0.29 per sample; rsrs 197/3 -> 198/2, 8.19
  -> 0.32. Undamaged: same calls; coverage can drop slightly (5x 0.9960 -> 0.9944: sites seen only through a
  terminal T/A).
  _Note (a-damage2):_ the two published figures for the filter are both right, measured at different
  commits on the same 200-node 5x damaged set (same inputs and scoring script). c6dfe16's message gives
  8.06 -> 0.73 (rsrs 8.19 -> 0.82): the filter alone, at c6dfe16. The figure above, 8.06 -> 0.29 (rsrs
  0.32), was measured at c526f9f, after A19's 90% consensus rule and A20's hotspot exclusion were also
  in; without the flag that state gives 3.17 (rsrs 3.16).
- [x] **A8** Back mutations are dropped from every tree _(PG, PR, PD, AI; reviewer-verified; lead reproduced)_  
  `phylotree.py:36-38, 66-74, 396-398`: the parser tests for a leading `!`; the XML writes a trailing one,
  the regex fails and `except ValueError: pass` hides it. 623-626 of 17,590 polys on rcrs and 1,179-1,182
  of 13,384 on rsrs; 57 and 215 nodes are left with no mutations. Also dropped: 15 IUPAC and 28
  bare-position polys. The RSRS file mixes two `!` conventions (866 revert-to-root, 305 resulting-state).
  Fix: parse `!`/`!!`, build each node's expected state by replaying its path, fail the load on any
  unparsed poly, and test that parsed equals total.
  _Progress:_ done on `review-fixes`: every poly parses (one grammar, load fails on anything else) and each
  node's expected state is its path replayed (3afcd84). Back mutations with nothing earlier on the path to
  revert are listed once at load as `Phylotree.unresolved_back_mutations` and printed by `evehap info
  tree.xml`, with no warning: none on rcrs; 8 on rsrs (16233C! x6, 1438A! on D5a2, 5899.1C! on L3x1a1).
  Replay reads them as setting their letter. Left: whether those 8 are tree errors (ask PhyloTree).
- [x] **A9** The mitoLeaf tree is mis-parsed _(PG, PD, AI; reviewer-verified)_  
  `phylotree.py:217-300`: 1,484 of 18,114 tokens dropped (688 `A263` reversions, 339 `8281-` deletions,
  about 450 IUPAC); `-5899.1` becomes position -5899; `315.1c` becomes an insertion of `1c`. Truth `H`,
  `HV`, `R0` are called `L3y`; rCRS itself is called `M39`. It is reachable only as `--tree-type rcrs
  --tree file.json`, which applies the FU weights to a different tree. Fix (decided, for 1.0.0): a mitoLeaf-specific poly parser, `mitoleaf` as a `--tree-type` with its own
  weights or none, the downloaded tree pinned and recorded, gated on the truth simulation.
  _Note 2026-12-07 (a-cleanup10):_ the JSON parser also reads a range deletion such as `522-523d` as its
  first position only. The parser fix must read the whole range.
  _Progress (a-wrong18, 2026-12-07):_ done. `core/mitoleaf_polys.py` reads mitoLeaf notation (`A263` a return to
  the rCRS base, all 688 of them; `8281-` one deleted position; `-5899.1` the loss of the insertion set above it
  on the path; lower case, 12 polys whose meaning mitoLeaf does not document, unscored; IUPAC unscored) and
  PhyloTree notation otherwise (`522-523d` is the whole range); an unknown poly is an error. The tree is replayed
  from rCRS with Haplogrep's hotspots, like the XML trees; H2a2a1 replays to rCRS (checked on load). The
  union-of-path reading is gone. `--tree-type mitoleaf` (needs `--tree`); a JSON tree is unweighted.
  `evehap download` takes the tree from mitoLeaf commit 25b6076 and checks its sha256. Gate: the truth FASTA
  (bundled rCRS tree) of every node whose states both trees agree on, 3,855 of 5,429 shared names, classified
  on the downloaded mitoLeaf tree: 3,851 of 3,851 resolved nodes exact (4 unresolved in the truth); at fa4c1da
  6 of 7 checked (H2a2a1, H, HV, R0, H1, U5b1) were NA. rCRS is `H2a2a1`. Fixture: a 56-node fragment
  (`tests/fixtures/mitoleaf/`, MPL-2.0, source recorded).
  _Progress (a-wrong18, review fixes, 2026-12-07):_ `info` reads a JSON tree and both formats report unscored polys,
  as does the classify progress line (4e0c1f6; 469 in the pinned tree); an existing `mitoleaf_tree.json` that is
  not the pinned file is fetched again, and classify warns of one (3d3b14c); `--tree-type mitoleaf` refuses a
  non-.json tree and rcrs/rsrs a .json one (f34b7c1); the hotspot comment and CHANGELOG (ba10e3b); a lost insertion
  matches its own node's earlier polys and never a slot already lost, else it is unscored and counted (136b3ea);
  the fixture is listed in the README's third-party section (4649e88).
- [x] **A10** Insertions are matched against the anchor base _(PG, PR, PD; reviewer-verified)_  
  `phylotree.py:53-63`, `profile.py:166-180`: `12310.1A` is stored as "A at 12310", which every sample has.
  Parents of insertion-defined nodes are called as the child in 8/8 (rcrs), 9/9 (rsrs) and 10/10 (mitoLeaf)
  cases: `C4 -> C4a'b'c`, `H1c -> H1c15`. Where the inserted base differs (`42.1G`) the node can never be
  found. HSD stores `+C`, which matches nothing. Fix: insertions as their own event; each adapter emits
  them; score them only for inputs that can observe them.
  _Progress:_ done (3c59c58): insertions are keyed (anchor, index, bases) and scored only where the input
  can show them. Insertions in the tree and in every adapter are now right-aligned to one placement
  (8082455). Left: BAM still never reports insertions (A13); `.X` insertions are unscored and the depth
  bonus still counts them (A22).
  _Progress (ticks15, 2026-12-07):_ done. The two items that were left are done: BAM reports insertions (9d7e096, A21) and the
  depth bonus is gone (494cf51, A22). An insertion is keyed (anchor, index, bases) and scored only where the
  input can show it (3c59c58, 8082455); VCF, FASTA, HSD and BAM round-trips of C4a'b'c and H1c15 are tested
  (`tests/test_truth/test_indel_placement.py`; BAM: `tests/test_truth/test_unevaluated_depth.py::
  test_bam_tells_an_insertion_child_from_its_parent`; HSD: `tests/test_insertions.py:34`).
- [x] **A11** The rCRS sequence cannot be called `H2a2a1` on the rCRS tree _(PR, PG, PD, AI; reviewer-verified; lead reproduced)_  
  `classifier.py:251-252`: a node with no expected mutations scores 0. The bundled `rCRS.fasta` gives
  `H77 0.0713 low`. Fix: score an empty expected set by the sample's unexplained variants. Do with A10.
  _Progress:_ done (b9115c5): the root (no expected states) is scored on evidence, the weighted fraction of
  informative positions the sample shows as reference; no evidence scores 0 and the depth bonus is not added
  to a zero score. rCRS.fasta is `H2a2a1 1.0000 high` on both trees; cov2pct.bam went `H2a2a1 0.3000 high`
  -> `0.0124 low`. The HSD line `s 1-16569 ? 16519C` went to `NA` only because the range was ignored
  (A6); with the range read it is `H2a2a1` at "high", confidence just under 1 (16519 is informative,
  16519A). Reviewer findings on b9115c5, fixed: chip input compared genotypes with the adapter's `N`, so an
  rCRS chip was `NA` (59cd78f, now H2a2a1 with 263 probed, else an ancestor); the root was scored over
  uncovered states too, so 90% reference-only coverage was H2a2a1 `0.8782 medium` (851130d, now `1.0000
  high`, with the A1 floor and back-off applying to it as to every node).
- [x] **A12** Consumer-array input discards most probes and over-calls _(PD, PG, AI; reviewer-verified on synthetic files)_  
  `microarray.py:184-225, 248`: `rsid_only=True` drops every `i*` probe and the CLI cannot change it;
  `ref_allele="N"` makes every genotyped position a variant; a comma-separated file or a `chrM` chromosome
  column gives `unknown`, exit 0; AncestryDNA reads chromosome `26` only. Suspected: the build-36 "-1 above
  310" shift is wrong for Yoruba-coordinate files. Fix (decided, for 1.0.0): use the rCRS base as `ref_allele`, keep `i*` probes, validate coordinates against
  rCRS and pick the offset table that fits, report markers used; test on a real export.
  _Progress:_ `ref_allele` is the rCRS base and positions outside 1-16569 are skipped (59cd78f). Simulated
  23andMe-format chips (600 tree sites plus the path's sites, both trees): H2a2a1 exact; J1c2, U5a1, L3e1
  the truth or an ancestor; H1 is H (3010A recurs). The rest of the fix is open.
  _Progress:_ a two-base genotype (23andMe `AG`, AncestryDNA `A/G`) is a heteroplasmic site, unobserved
  (d564d11); it was resolved alphabetically to one base.
  _Note (reviewer, round 2):_ half-calls (`A-`, `AN`, `G`/`0`) are read as the one base with no warning.
  _Decided (2026-12-07):_ consumer arrays are checked on Razorback, where the owner's real 23andMe and AncestryDNA exports
  are. Only a summary (haplogroup, counts, warnings) leaves it; the files and genotypes never go to the VM or
  into the repository (the decisions block "Made by the owner on 2026-12-07").
  _Progress (array24, 2026-12-07):_ done (e90fbda). Every probe is kept (`i*` too); tab- and
  comma-separated files and chromosomes `MT`, `M`, `chrM`, `26` are read; positions go to rCRS by the
  table most bases fit (rCRS, Yoruba NC_001807, or the old -1 above 310 shift), not the header's
  build; half-calls are read with `ARRAY_HALF_CALLS`; disagreeing probes leave a position unobserved;
  stderr reports rows read, used and skipped by reason. On Razorback, two real 23andMe exports (build
  36 header, chromosome MT, ~2,500 mtDNA rows each) fit Yoruba: 98.3% and 98.7% of bases match rCRS,
  against 84.5%/84.9% under the old shift and 28% unshifted. Positions read 438 -> 2,422 and 536 -> 2,404;
  both calls became more specific (`low`, LOW_COVERAGE). No AncestryDNA export was
  available; its layout is tested on synthetic files only.
- [x] **A13** Deletions are lost outside PhyloTree placement, and BAM never sees indels _(PG, PD, PR; reviewer-verified)_  
  `vcf.py:213-223`, `fasta.py:229-248`, `hsd.py:245-260`, `bam.py:334-345`: a left-aligned VCF or a FASTA
  puts the 9-bp deletion at 8271-8280 and B4 is called `R+16189 high`. `count_coverage` ignores CIGAR `D`
  and `I`. HSD records `8281-8289d` at 8281 only. Fix: normalise indels to PhyloTree placement (3' shift or
  Haplogrep's `rules.csv`), expand ranges, read CIGAR indels.
  _Progress:_ deletions and insertions are moved to their 3'-most placement against rCRS in the tree and in
  VCF, FASTA and HSD input (`core/indels.py`, `adapters/deletions.py`; 8082455); a deletion is only moved
  across positions the sample shows as reference. Range deletions delete every position, in the tree and
  HSD (f55b8af). Left-aligned VCF of every node with an indel on its path: rcrs 1569 -> 1611/1611, rsrs 1256
  -> 1301/1301; FASTA sample of 400: rcrs 395 -> 399, rsrs 392 -> 399. Left: BAM CIGAR indels; the FASTA
  aligner's non-equivalent placements (A21).
  _Progress (ticks15, 2026-12-07):_ done. Every part is done: indels are moved to one placement in the tree and in VCF, FASTA and HSD
  input (8082455); range deletions delete every position (f55b8af); HSD insertions keep every inserted base
  in a repeat (ab785d8); BAM and CRAM read insertions and deletions from the reads' CIGAR and sequence
  (9d7e096, d4ea15f). The aligner's non-equivalent placements are A21's.
- [x] **A14** Damage estimation and filtering use the wrong substitution on reverse-strand reads _(PG, PR, PD, AI; reviewer-verified)_  
  `damage.py:111-131, 292-342`: reverse reads are tested for C>T at the right end, so half the signal is
  missed (30% simulated prints 9-14%; all-reverse reads print 0.15%, "modern DNA"). A BAM without MD tags,
  an unreadable file, a FASTA or contig `NC_012920.1` all print 0% and "modern DNA", exit 0. Undamaged data
  is declared ancient in 10.5% of runs at 30 reads. Fix: work in reference orientation, take reference
  bases from the FASTA, report counts and an interval, subtract the interior rate, refuse a verdict below a
  minimum, exit non-zero when nothing was measured.
  _Progress:_ done (f4d7461): reference orientation on both strands, rCRS from the bundled FASTA (no MD),
  per-position counts 1-5 with Wilson intervals, interior (>= 10 from both ends) subtracted; verdict
  ancient / modern / inconclusive (excess over 3% with 95% confidence; inconclusive below 50 terminal C/G
  bases); reads sampled over the whole contig; nothing measured exits 1. All-reverse, no-MD and
  NC_012920.1 BAMs now read 30% at 30% (were 0%). ERR1341839 is "inconclusive". Left: single-stranded (H6).
  _Progress (a-damage2):_ no excess now reads "no terminal damage detected" (owner decision); the
  verdict value is `no damage`, not `modern` (eb37615). The test BAM writer damages each molecule in
  its own orientation and stores reverse reads reverse-complemented (0d52f0a); for a double-stranded
  library that is the same distribution as before, and the strand tests pass unchanged. Single-stranded
  done under H6.
- [x] **A15** The profile-level damage filters delete true variants _(PR, PG, PD; reviewer-verified via the API)_  
  `damage.py:181-232`: with removal on, every C>T and G>A variant in the genome goes (every `T` allele when
  there is no reference). `filter_profile_strict` doubles the wrong-branch rate and reports the highest
  confidence. Not reachable from the CLI today. Fix: filter at read level only, or drop the position
  entirely for both alleles. Do before A7 turns the flag on.
  _Progress:_ done with A7 (c6dfe16): `filter_profile` and `filter_profile_strict` are deleted; filtering
  is read-level only. The Classifier no longer takes a damage filter.
- [x] **A16** RSRS tree: the sample is compared with rCRS while the tree is RSRS-polarised _(PG, PR; reviewer-verified)_  
  `classifier.py:199-224, 263-310`, `reference.py` (no callers): `mtMRCA -> L3d3a`, `L3 -> W3a1d 0.887
  medium`; no sample can reach confidence 1.0 and the quality label tracks distance from rCRS.
  `README.md:300` says translation is automatic; nothing does it. Fix: convert the sample to RSRS-relative
  variants (the 52 differences) or the tree to rCRS polarity at load.
  _Progress:_ done: the tree is read in rCRS polarity from its root sequence (3afcd84, 3f6e9ce). The root
  is now chosen by evidence, not by the top node's name: the root whose forward substitutions least often
  repeat the state already present (rcrs tree 20 of 16,429 vs 1,337; rsrs 0 of 11,801 vs 216); a tree
  fitting neither (over 0.5%) fails the load. The RSRS differences ship as `RSRS_ROOT_DIFFERENCES`
  (e83374c). Left: a tree without H2a2a1 still cannot be verified (warning).
- [x] **A17** The score is not the documented Kulczynski measure, and differs by input format _(PR, PD, AI; reviewer-verified)_  
  `classifier.py:316-321`: fewer than 1,000 observations selects 0.33/0.67, so every VCF and HSD is scored
  as "microarray". `:73-80`: `rstrip("!")` overwrites 151 forward weights with back-mutation weights
  (`152C` 1.0 becomes 4.1). `:129`: 160-491 mutations get a default 5.0. `:48`: `Classifier(phylotree)`
  loads the RSRS weights whatever the tree. Fix: one formula keyed on what was observed; weights belong to
  the loaded tree; `X` and `X!` are separate keys; raise when weights are missing.
  _Progress (ticks15, 2026-12-07):_ one formula for every input (0.5/0.5; no sparse-data 0.33/0.67) and `X` and `X!` as separate keys
  (68baff9); a forward mutation with no line of its own takes its back mutation's weight (b3d9201); a call
  resting only on hotspot states is never "high" (09ec227). Left: loading the weights that match the loaded tree
  (`Classifier(phylotree)` still takes the bundled weights unless told otherwise), and an error when the weights
  file is missing (`load_mutation_weights` still returns `{}`).
  _Decided (2026-12-07):_ the scoring fix follows the owner's list in the decisions block "Made by the owner on 2026-12-07": A17's literal fixes,
  remeasured on the VM, and a call supported only by hotspot states (on 20 or more branches) is never "high",
  instead of the rec20 rule.
  _Progress (a-wrong18, 2026-12-07):_ done. A tree carries its weights (`Phylotree.weights_path`): a bundled
  tree its own bundled file, any other tree the file it is loaded with, or none (every mutation weighs the
  same); `Classifier`/`KulczynskiScorer` score with the tree's weights unless given a path. A custom `--tree`
  on the CLI is scored with the `--tree-type` weights (rcrs by default), as the progress line says. A
  missing weights file raises `FileNotFoundError` (CLI: exit 3); the repo-root `data/` fallback is gone
  (`core/weights.py`, B1). The CLI already passed each bundled tree its own weights, so CLI calls do not move
  (`tests/test_core/test_tree_weights.py`).
  _Progress (a-wrong18, review fixes, 2026-12-07):_ a missing weights file is named in its own message (14986e1);
  `Phylotree.load` of a non-bundled XML tree without weights raises an `UnweightedTreeWarning`, documented in the
  load docstring and the README API section (1e26557); the bundled weights file names live only in
  `core/weights.py` (9863079).
- [x] **A18** No check that the input is in rCRS coordinates _(PG, PD; reviewer-verified)_  
  `bam.py:136-141`, `vcf.py:306-327`: an hg19 `chrM` BAM (NC_001807, 16,571 bp) is classified in shifted
  coordinates: truth `L3e2b1a1`, called `H2a2a1e`, "11,574 variants", no warning. Fix: check `@SQ LN` and
  `M5`, and the VCF `##contig` length; refuse 16,571 by name or lift over.
  _Progress:_ VCF half done: a declared mtDNA contig length other than 16,569 is an error naming NC_001807
  and rCRS. The BAM check remains.
  BAM half done (2b0e7ae): an mtDNA `@SQ` with LN other than 16,569, or an M5 other than rCRS's
  (c68f52674c9fb33aef52dcf399755519, computed from the bundled FASTA), is an error naming NC_001807 and
  telling the user to realign to rCRS (hg38 chrM, GRCh37 MT); `evehap damage` checks it too. No lift-over.
- [x] **A19** BAM consensus has no depth or allele-fraction rule _(PR; reviewer-verified for the consequences)_  
  `bam.py:54, 283-295`, `profile.py:50-62`: one read is a call; ties go to the alphabetically first base;
  `adaptive_quality` lowers quality thresholds where coverage is lowest. With 1% read error: 79% exact at
  mean depth 1, 90% at 2, 97% at 3. None of it is exposed on the CLI. Fix: `--min-depth` and a minimum
  major-allele fraction; ties and sub-threshold sites are unobserved.
  _Progress:_ done (839d5d3): a site needs 90% of its reads on one base (the VCF adapter's
  `MIN_MAJOR_ALLELE_FRACTION`); below it, or on a tie, it is a heteroplasmic site, reported and unobserved.
  `--min-depth` (default 1) and `--min-major-fraction` (default 0.9), BAM/CRAM only (exit 2 otherwise). 1%
  error, 200 nodes: rcrs 2x wrong 1 -> 0, spurious 85 -> 45 per sample; rsrs 2x wrong 2 -> 1; 3x spurious
  58 -> 25. The damaged 5x set without the flag: spurious 8.1 -> 3.2, 3 more ancestors. Owner's call: a
  default `--min-depth 2` for ancient DNA. `adaptive_quality` stays unexposed and off.
  _Progress (a-damage2):_ one discordant read is tolerated from 4 reads up (51e092c,
  `adapters/consensus.py`): call the commonest base at >= `--min-major-fraction` (0.9) of the reads, or
  when one read disagrees and depth >= 4; never a tie. 1:1 and 2:1 stay mixed; 3:1, 4:1, 8:1 are called.
  100 nodes per tree, 2-10x, 0.5/1% error, damaged and not: no new wrong calls, spurious extras within
  0.04 per sample (51e092c's message says 0.03; rsrs 5x 0.5% damaged is 6.26 -> 6.30), true variants
  found up (5x 1% damaged rcrs 26.51 -> 28.36 of 28.97; sites called at 10x 1% damaged 15,627 ->
  16,357). A binomial rule (1% error) did as well at 2-5x and slightly better at 10x but needs an error
  rate the file does not give; not chosen. `--min-depth` stays 1.
  _Progress (a-adapter):_ owner decision applied (cd8958c): at `--min-major-fraction 1.0` every read must
  agree; the one-discordant-read allowance applies only below 1.0. Between 0.9 and 1.0 unchanged (4:1 is
  still called at 0.95). The help text states the rule.
- [x] **A20** Recurrent hotspots are scored like any other site _(PG; reviewer-verified)_  
  `phylotree.py:190, 483-492`: `Phylotree.hotspots` is always empty. Toggling 3 of {16519, 152, 195, 146,
  16311, 16189, 16129, 150} gives 6 wrong "high" calls in 100. Fix: load Haplogrep's hotspot list from the
  tree YAML and exclude those polys from scoring.
  _Progress:_ done (242ccc5): Haplogrep's 13 hotspot polys (`core/hotspots.py`, matching the YAML) are
  removed from every sample before scoring (the exact poly: 16519A, 16193T, 309d stay), with
  `HOTSPOT_VARIANT`. rCRS + 16519C + 315.1C: H2a2a1 0.9998 -> 1.0000. None of the 13 is in either bundled
  tree. The reviewer's toggled sites (152, 195, 146, 16311, 16189, 16129, 150) are recurrent tree positions,
  not on the list: they remain A17's (weights).
- [x] **A21** FASTA: the aligner's indel placement is not always equivalent to the tree's _(lead; found in A13 work)_  
  Around 57/60 and 309/315 the alignment of a node's sequence puts a gap or insertion where no shift of the
  tree's indel reproduces it, so normalisation cannot meet: R0a+60.1T (rcrs), T2f, M62b1a1 (rsrs) and N9b4
  are not exact from FASTA (`tests/test_truth/test_indel_placement.py`, strict xfail). Fix: realign
  locally around homopolymers against rCRS, or compare sequences rather than placements in those windows.
  Also not FASTA-only (reviewer): sample-side and tree-side placement diverge whenever a substitution or a
  no-call sits inside the repeat (L3f3 15944d, N9b4, B4d3, R24; a no-call inside 8271-8289), in VCF too;
  M1a1d, M39 and W5a1a1a are further FASTA cases. Fix: compare locally reconstructed sequences.
  _Progress (ticks15, 2026-12-07):_ done for the FASTA aligner's spellings and for BAM: a sequence the tree writes another way is read
  in the tree's notation before scoring (a8987d0, `core/tree_spellings.py`); BAM reads indel regions as FASTA
  reads the same sequence (d4ea15f, 9d7e096). R0a+60.1T, T2f, M62b1a1 and N9b4 are exact from FASTA
  (`test_indel_placement.py`). Left: L2b3a*2 on the rCRS tree, whose insertion is stored past its own 15945T in
  the tree and in samples, so FASTA calls L2b3a (a strict expected failure,
  `test_tree_spellings_round_trip.py`, `MOVED_PAST_ITS_OWN_STATE`).
  _Progress (a-wrong18, 2026-12-07):_ done (owner's lead chose option B). Keys are unchanged: the tree and samples
  still store an insertion at its 3'-most rCRS placement. The tree-spelling step now reads each tree combination's
  sequence from states whose insertions stop before the node's own states (`expected.replay_sequence`,
  `Phylotree.sequence_mutations`) and writes the keys; a sample already in a keyed combination keeps it (L2b3a*2's
  keys 15945T + 15946.1C spell L2b3a's sequence). L2b3a*2 is the only node of either tree whose keys and sequence
  states differ. It is called L2b3a*2 from FASTA, VCF, HSD and BAM (FASTA and BAM called L2b before; the strict
  xfails are now plain tests, plus a four-input round trip). The alternative (option A: no insertion moved past
  a node's or sample's own state, on both sides) was not taken.
  _Decided (2026-12-07):_ the BAM indel thresholds are accepted as they are: a 15% read share for a minor allele, reads under 50
  bases not used to set an indel's region, and a read starting inside a run not counted toward its length
  (the decisions block "Made by the owner on 2026-12-07").
- [x] **A22** The depth bonus counts polys the profile cannot evaluate _(lead; found in A11/A13 work)_  
  `classifier.py` adds 0.00001 per path mutation, including unscored `.X` insertions and insertions on BAM
  or array input. A child defined only by those ties its parent on evidence and wins on depth: U5a2b (both
  trees) and U4a1a (rsrs) from indexed VCF; on BAM or array input the same happens to insertion-defined
  children (H1a3a, C4 and others). Fix: count only mutations the profile evaluated. Belongs with A1.
  _Progress:_ fixed (494cf51): no depth bonus; ties on score break on evaluated states, then the shallower
  node. Children defined only by unevaluated states (`.X`, or insertions on BAM) are now called as the
  parent: the evidence cannot tell them apart.
- [x] **A23** A GT 0 and a GT 1 record at one VCF position: ALT wins _(lead; reproduced)_  
  Two records at 73 (A>G), one GT 0 and one GT 1, give `{'G': 1.0}` in either order. Fix: a conflict
  makes the position unobserved, as for an SNP inside a called deletion.
  _Progress:_ fixed (59f24d0): a GT 0 record refuses its own ALT; a GT 1 record for that allele at the same
  position makes it unobserved and counts in `vcf_conflicting_positions`. A GT 0 record for a different ALT
  (a multi-allelic site split by `bcftools norm -m-`) does not conflict.
- [x] **A24** HSD deletions are placed as if every unlisted position were reference _(reviewer; by reading)_  
  `hsd.py` calls `right_align_deleted(..., absent_is_reference=True)`. Since A6 that holds only inside the
  range: a deletion next to the range's edge, or on a line without a range, can be moved across positions
  that were not observed. Fix: pass the positions outside the range (all, without one) as unobserved.
  _Progress:_ done (c526f9f): positions outside the range (all, without one) are unobserved for
  placement. `s 1-570 ? 568d` stops at 570 (was 573, outside the range); with no range it stays at 568.
  Truth sets (full and control-region range, 400 nodes per tree) unchanged.
  _Progress (a-damage2):_ owner decision applied (2e344a7): with no range the deletion is moved to the
  tree's placement through unlisted positions, stopped only by a variant listed on the line (`? 568d`
  -> 573d; `? 568d 571T` -> 570d). With a range, unchanged. B4's substitutions with a left-aligned
  `8272-8280d` and no range: NA (too few sites) -> B4 on both trees.
  _Progress (a-adapter):_ owner decision applied (20d3787): placement wraps across the origin (rCRS 16569
  and 1 are both G), so `16569d` is placed at 1 in the tree's expected states and in HSD, VCF and FASTA
  input (all use `adapters/deletions.right_align_deleted`). Before: HSD `16569d` and VCF `16568 TG>T`
  stayed at 16569; a FASTA missing its last G read 16569d, one missing its first G read 1d. A variant
  listed at 1, or 1 outside the HSD range, keeps it at 16569. Runs are still not joined across the
  origin (`16569d 1d` stays two events; see H4). Neither bundled tree has a deletion there.

- [x] **A25** Low-coverage BAM without `--damage-filter` still gets wrong calls from damage and hotspots _(a-backoff; measured)_  
  Reviewer's simulated sets, 400 nodes per tree, wrong calls after A1's fixes: damaged ~0.1x 133 (rCRS
  tree) and 145 (RSRS tree), ~1x 14 and 20; hotspot-flipped ~1x 9 and 18, ~0.1x 12 and 11. The one-read
  damage rule applies only with the flag. On every BAM it gives 6/5 wrong on damaged ~0.1x but costs 51
  and 42 exact calls on undamaged 1x and 0.1x BAMs (rCRS tree). Needs a damage signal that does not depend
  on the user's flag, or a hotspot-aware branch rule (A17 weights).
  _Progress (ticks15, 2026-12-07):_ done by the scoring fix merged in ebaf1dc, as the owner decided on 2026-12-07: in BAM or CRAM input a
  node whose parent's branch is wholly unobserved needs two strong states of its own (gap2, 6d60a27), and a node
  is refused below an ancestor branch the sample is off (a30r10, cda8a0b). On the simulated sets (70,400
  samples, both trees) wrong calls fell from 1,308 to 201 after gap2, nearly all in BAM below 2x, then to 156
  with a30r10, and 171 after the one formula (68baff9), the final figure. The "damage signal that does not depend on the flag" option was not taken.
  _Decided (2026-12-07):_ settled by gap2: for BAM input a node whose parent branch is wholly unobserved needs at least 2 strong
  states of its own (the decisions block "Made by the owner on 2026-12-07"). No damage signal independent of the flag was added.
- [x] **A26** Decide whether the root is a call _(a-backoff; owner decision)_  
  A sample with too little evidence for any branch below the root is reported as the root (mt-MRCA on the
  rCRS tree, mtMRCA on the RSRS tree): e.g. 323 of 400 on the reviewer's 30-probe chip (rCRS tree), 51
  of 400 on 2% FASTA. Both trees behave alike (ba939ec). `NA` was tried and breaks
  `test_rsrs_backbone_is_called_as_itself` (a full RSRS sequence must be mtMRCA); a rule that tells "the
  RSRS" from "nothing below it" is needed if the root should be NA.
  _Progress (a-root):_ done as decided (404c585): a root the back-off reaches is reported only if each
  branch just below it (L0, L1'2'3'4'5'6) has at least one site observed in the root's state and none,
  other than weakly, in its own (`MIN_ROOT_ANCESTRAL_SITES`, `root_is_confirmed`); else `NA` with
  `NO_SUPPORTED_NODE` (text updated), `backed_off_from` and `best_haplogroups` set and a new JSON field
  `backed_off_to` naming the root; text output "Back-off stopped at: ROOT (not confirmed)"; TSV columns
  unchanged. 25 review-c + 8 review-g input sets x 2 trees (26,400 samples, none at the root): the 823
  root calls become NA, nothing else changes (exact 13,784, non-root ancestor 8,063, wrong 550 before
  and after; NA 780 -> 1,603); one, two or every site per branch give the same there. They differ on the
  RSRS N-masked at random (40 seeds, both trees alike): root kept on 40/26/13 of 40 at 50/20/10% shown
  with one site, 40/13/4 with two, 0/0/0 with every site. Full RSRS is still the root on both trees in
  VCF, FASTA and BAM. One floor moved: back-off rsrs-fasta-0.1 0/4/5.75 -> 0/3/3.67, floor 0/3/4.2.
  _Progress (a-root-fix2):_ review-j F1 reproduced (`D1g4_60.fasta` mt-MRCA on the rCRS tree; the H2a1
  file masked except 182 the root "high"). A child-branch site counts only if at least
  `MIN_KEPT_SHARE` = 0.95 of the branch's descendants in the loaded tree keep its state, hotspot polys
  never (`kept_root_child_states`); `MIN_ROOT_ANCESTRAL_SITES` = 2 (1fed207). Kept sites on both trees:
  L0 1048 3516 5442 6185 9042 9347 10589 12007; L1'2'3'4'5'6 4312 10664 10915 13276 16230 (shares 1.0 to
  0.97; out: 12720 0.94, 11914 0.93, 146 0.86, 263 0.69, 182 0.04). review-j's probes, 8,000 per tree and
  K, non-root nodes called the root, K = 30/60/200/1000: rCRS tree 0/3/6/1 -> 0/0/0/0, RSRS tree 0/3/13/0
  -> 0/0/0/0. Nodes a sparse sample could confirm as the root (one / two reverted kept sites): rCRS tree
  6,112 / 1,141 -> 54 / 0, RSRS tree 5,219 / 880 -> 44 / 0; with two sites, shares 0.90 and 0.99 also
  leave 0, and 0.95 keeps a tenth of 0.90's nodes one error away (54 against 504). RSRS N-masked at
  random (40 seeds, both trees alike) stays the root 40/26/13 -> 32/6/1 of 40 at 50/20/10% shown; full
  RSRS FASTA/VCF/HSD/BAM is the root, "high", on both trees. A profile of the root's 49 differences from
  rCRS alone is now NA (L0 shown only at 263G; test changed). A confirmed root further than
  `MAX_ROOT_DIFFERENCES` = 33 observed sites from the sample (the longest branch on either tree changes
  31/33 states) is NA with the new warning `ROOT_TOO_DISTANT` (d32a265): RSRS + k transitions, full,
  is the root for k <= 33 and NA for 34, 50, 100, 400; at 50% shown only what is shown counts (k = 50 root
  15 of 20, k = 100 refused 18 of 20). A root not shown at every kept site is capped as a backed-off call
  (0.899, "medium"): RSRS at 50% shown 22 "high" -> 0. The NA row's `backed_off_from` no longer names the
  root it stopped at: when the best-scoring node is the root the field is empty and text shows only
  "Best-scoring" and "Back-off stopped at" (260524b; review-j F6); the row is built whole. review-j's
  surviving mutants (own-state clause, weak support, weak=None, check_library) are killed (1eeda93).
  25 review-c + 8 review-g sets x 2 trees: no call changes in any of these commits.
  _Note 2026-12-04 (a-root-fix3, review-l):_ a root call capped because it is shown at only some of its
  kept sites (0.899, "medium") now carries the new warning `ROOT_PARTLY_SHOWN` (QC_WARNINGS, README), in
  every format; nothing else on the row changes.
  _Note 2026-12-04 (a-root-fix3, review-l):_ `tests/test_core/test_kept_sites.py` pins, per bundled
  tree, every (descendants keeping, descendants) count behind the root-confirming sites and requires each
  to be at least one descendant from `MIN_KEPT_SHARE`; a tree update that moves one fails with a message
  saying to re-derive the threshold. Synthetic trees kill review-l's two surviving mutants (hotspot
  exclusion; `>` for `>=` at exactly 19/20). The counts come from the new `branch_keeping`; the
  classifier holds one `Rooting` (parents, kept sites, root assumed) built whole, so parents without kept
  sites cannot occur. Outputs identical.
- [x] **A27** The damage estimate ignores base quality; the adapter uses Q20 _(a-damage2; reproduced)_  
  `damage.py` `_DamageCounts.add_read` counts every aligned base. A synthetic BAM whose reads all start
  with a Q2 `T` at a reference C reads 100% C>T, verdict ancient; the BAM adapter drops those bases.
  Fix: apply the adapter's base-quality threshold in the estimate.
  _Progress (a-wrong18, 2026-12-07):_ done. One constant, `MIN_BASE_QUALITY` (20, `adapters/alignments.py`), is
  the adapter's default and the rule of the estimate and of the library fit (`core/library_fit.py`, which counts
  bases the same way): a base below it is not counted (`is_counted_base`). Reads with a Q2 `T` at a reference C
  at the 5' end and a Q2 `A` at a G at the 3' end, interleaved with clean Q40 reads: 50% C>T and G>A before, 0%
  now, both counters (`tests/test_core/test_damage_base_quality.py`).
  _Progress (a-wrong18, review fixes, 2026-12-07):_ the one divergence, `adaptive_quality` (off, not on the CLI)
  lowering the adapter to Q10/Q15 while the estimate stays Q20, is written at both constants (07b5f42).
- [x] **A28** Duplicate and QC-fail reads are independent votes in the BAM consensus _(a-damage2; reproduced)_  
  `bam.py` read filters (both the `count_coverage` callback and the read loop) skip unmapped, secondary,
  supplementary and low-MAPQ reads only; the damage estimate also skips duplicates and QC-fail. One
  primary `G` read and nine duplicate-flagged (or QC-fail-flagged) `A` reads: the site is called `A`,
  depth 10. Fix: skip `is_duplicate` and `is_qcfail` as the estimate does.
  _Progress (a-adapter):_ done (b962c55): one read predicate skips duplicates and QC-fail reads in the
  `count_coverage` path, the read loop and the adaptive-quality pass. 1 primary G + 9 duplicate (or
  QC-fail) A: called A at depth 10 before, G at depth 1 now, on both paths; heteroplasmy and
  `read_end_distance` come from the same reads (tested).
- [x] **A29** Soft-clipped bases count towards the distance from a read end _(a-damage2; convention to confirm)_  
  Both the estimate and `--damage-filter` measure distance on the stored read, soft clips included (by
  reading: `damage.py` `add_read`, `should_filter`; `bam.py` read loop), so a base just inside a 5-bp
  clip is 5 from the end, not 0. Right if the clip is part of the molecule (adapter remnant trimming
  aside); wrong if the aligner clipped real terminal bases. Decide and document.
  _Progress (a-backoff3):_ decided (clips count); pinned by a BAM adapter test (10S30M, variant 2 into
  the alignment, distance 12) and stated in the `--damage-filter` help (c5229dd).
- [x] **A30** A call can sit below an ancestor whose branch the sample contradicts _(review round 2; measured)_  
  The back-off tests only the reported node's own branch. HSD `1-16569` with only `73G` is `H3+73` on the
  rCRS tree although 6776T is observed against H3 (a best-scoring call, not backed off). Rule measured:
  also refuse a node below an ancestor branch with no support and at least one conflict, and back off
  above that ancestor. It costs exact calls on every full-coverage set (rCRS/RSRS tree: VCF 400 -> 382 and
  387, FASTA 398 -> 379 and 399 -> 385, BAM 398 -> 380 and 399 -> 386; perturbed VCF 377 -> 322), mostly
  A2 descendants backed off to A and similar hotspot-defined branches; over all 64 set/tree combinations
  1,330 fewer exact, 80 fewer wrong, 621 more NA. Not implemented. Needs a rule that tells a recurrent
  or back-mutated site from a contradicted branch (with A17's weights).
  _Progress (ticks15, 2026-12-07):_ done (cda8a0b, merged in ebaf1dc). The rule as measured here (no support and any conflict) was
  replaced by a30r10, as the owner decided on 2026-12-07: a node is refused below an ancestor branch with no
  strong support and a conflict at a state the tree changes on fewer than 10 branches; a conflict at a recurrent
  state, at a change a later branch on the path undoes, or on the root's branch refuses nothing. rCRS with
  5459T is no longer D4a1g, nor rCRS with 73G H3+73. Wrong calls fell from 201 to 156 for 122 exact calls,
  none on complete data. The final figure is 171, after the one formula (68baff9).
  _Decided (2026-12-07):_ the rule above is replaced by a30r10: refuse a node below an ancestor branch with no support and a
  conflict, counting conflicts only at states on fewer than 10 branches (the decisions block "Made by the owner on 2026-12-07").
- [x] **A31** Confirm the damage-like cut-off and the mask width _(review round 2; owner decision)_  
  A one-read C>T/G>A change is weak within 10 bases of a read end (`MAX_DAMAGE_LIKE_END_DISTANCE`, see A1
  round 2). 5 bases gave more exact calls (1,850 against 1,775) for 2 more wrong (20 against 18); the
  simulators damage only the last 5 bases, so 10 was chosen as the conservative value. Widening the
  filter's mask from 3 to 5 bases with no rule gave 18 wrong and 1,904 exact, better on the flat-damage
  sets and worse on the decaying-rate ones (18 wrong against 11); it changes the filter default (A7), so
  it is the owner's call. Both choices should be checked on real libraries (C3).
  _Progress (a-backoff3):_ the cut-off is 20 (2165310), pinned by a test with literal distances (19 weak,
  20 not; 5, 10 and 30 each fail it). With --damage-filter and the matching --library-type, both trees,
  exact/ancestor/wrong/NA, 10 -> 20: review-g decaying-rate sets 861/611/28/0 -> 783/705/12/0; review-c and
  review-e sets 1775/1587/18/20 -> 1606/1753/16/25. The reviewer's g00232 (rsrs ds03x) is N (was H89).
  Truth floor: simulated damaged BAM, RSRS tree, filtered 36 -> 33 (measured 35, was 38). ERR1341839 stays
  L3'4'6. An end-aware rule (a one-read T counts as damage-like only near the end where the library makes
  C>T, an A only near the G>A end) gave, at 20, 1775/1585/24/16 and 865/621/14/0: more exact on every set
  but more wrong on 7 of 16 set/tree pairs, so not implemented. Mask width unchanged (3).
- [x] **A32** The root's difference limit counts only what is shown _(a-root-fix2; measured)_  
  `MAX_ROOT_DIFFERENCES` (33) compares the differences observed; an outgroup-like sequence shown in part
  passes: RSRS + 50 random transitions at 50% shown is the root 15 of 20 times (differences 20-34). Scaling
  by the share shown would refuse it but turn a few errors in sparse data into a refusal. Decide with C3
  data (an archaic or non-human mtDNA, a mixture).
  _Note 2026-12-04 (a-root-fix3):_ done as decided. A sample showing a share f of the genome
  (`coverage_fraction`: positions with a call over 16,569) may differ from the root at
  `root_difference_limit(f)` = 33 f to the nearest site, half up (a full FASTA shows 16,568, since no input
  calls 3107, and must keep 33); no floor (a floor of 1 or 2 changed no probe: at low f the kept-site
  requirement already refuses). RSRS + k off the root's child sites, 40 seeds, both trees alike, root
  before -> after at 75/50/20% shown: k=33 40/31/10 -> 21/14/7, k=34 40/32/6 -> 20/15/4, k=50 4/30/9 ->
  0/1/2, k=100 0/0/2 -> 0/0/0; k <= 20 unchanged but for 1 of 2 at 10% (k=20); k=0 unchanged everywhere;
  no other call. review-l probes: 18 root -> NA, nothing else. review-c + review-g sets: no change.
  _Note 2026-12-04 (a-root-fix3, review-l):_ a `ROOT_TOO_DISTANT` row's text said "Back-off stopped at:
  ROOT (not confirmed)" though the root was confirmed; it now says "(confirmed, but the sample is too far
  from it)". JSON and TSV already carried the warning and are unchanged. The back-off lines moved from
  cli.py to `result.backoff_text_lines` (cli.py 596 -> 591 lines).
- [x] **A33** 1000 Genomes chrMT VCF and FASTA calls differ for 189 of 2,534 people _(lead; measured)_  
  The VCF calls were less specific at hotspot-named branches (R for R+16189, A2 for A2+(64)). Cause: the
  VCF writes overlapping records (16182 AACCCCCT>CCCCCCCC, 16183 ACCCCCT>CCCCCCC, 16187 CCT>TCC and 16189
  T>C all change 16189), each sample GT 1 at one and GT 0 at the rest; A23's GT 0 refusal, applied base by
  base, made the carried base a conflict and left it unobserved. Fix (f652dbd, e2ca7ab): a GT 0 record
  conflicts only with a record calling exactly its ALT. Disagreements 189 -> 7 (FASTA calls unchanged: the
  change is in the VCF adapter only). The 7 are the VCF's data: it lacks 16304C (HG00136, NA07000,
  NA12763), 16189C (HG02465) and 16194G/16195C (NA19083) that the FASTA has, writes 56-60 deleted where the
  FASTA deletes 3 bases (HG03870), and overlaps a deletion with an MNP at 16183-16189 (NA11894).
  Simulation (70,400 samples, both trees): no call changed by either commit.

- [x] **A34** A multi-base indel counts once for each base _(found by the mtDNA diversity session, 2026-12-29)_  
  Not yet reproduced in this repository. On released 1.3.2 with the mitoLeaf tree
  (`25b60760`), FASTA input: a record without the 9-bp deletion gets nine supporting sites
  for B4b1a2g (reversal of 8281-8289d), which outweigh the one coding mutation that places
  it in a sister branch (ten GenBank records, KF540519.1 among them); the other way,
  MN848575.1 is called A2h because A2af's 6-bp deletion 106-111 counts as six misses. The
  report, with accessions and the command, is
  `~/projects/mitoleaf-enrichment/state/reports/evehap_findings_2026-12-29.md`. Reproduce
  from the public accessions, check the bundled PhyloTree trees for the same effect, and
  ask the owner before changing how an indel is counted: it moves calls.
  _Found (worktree, 2026-12-29):_ reproduced, 11 of 11 records. Root cause: `expected._per_position`
  makes a range deletion one deleted state for each position, and a mitoLeaf insertion is one slot
  for each base; `scorer._scored_states` weighed each state, `_expected_weights` and
  `_table_score` counted each as evaluated, `precompute_sample_info` weighed each deleted
  position of the sample, and `branch_evidence` counted each as a supporting or conflicting
  state (a reverted 9-bp deletion: nine supports, enough to outweigh a conflict). The bundled
  trees have it too: 584 `rcrs` nodes (464 on `rsrs` and `rcrs17`) expect a run of deleted
  positions, 452 of them 8281-8289, and the weights do not damp it: Haplogrep's files weigh
  each base (`8281d` to `8289d` 5.0 each, 45 for the event against 10 for the rarest
  substitution). Haplogrep 3 counts each base too, by its own calls: for golden records that
  lack their lineage's deletion its `rcrs` calls and scores are those of eveHap before the
  fix (NA18541 R+16189 0.8342, HG01369 C 0.8956, NA19732 C 0.9280). No bundled tree reverts a
  multi-base deletion; mitoLeaf does on 2 branches. No decision block says indels count by base.
  Fix (`core/indel_events.py`): the states of a run of deleted positions, and the insertions at
  one anchor, share one event's weight and count once as evaluated, in the node and in the
  sample; a branch counts each such event once, for it when a base is seen for it and at most
  one against (571 rcrs nodes with one deleted base shown: 569 exact before A34, 571 now),
  against it otherwise. Mutation lists unchanged. Moved: the 11
  records (to mitoLeaf's placement, KF540810.1 to its parent); golden set 12 of 387 calls
  (HG01323, HG01369, NA18541, NA19732 on each tree); fast simulation slice 0 of 680. See
  CHANGELOG. Left for the lead: the full simulation and validation on the VM;
  `tests/fixtures/scoring_golden.json` (HG00543's three FASTA rows change, not its call) and
  `tests/fixtures/golden/explained.tsv` are not re-recorded, so their tests fail; a
  DEVIATIONS.md entry for the new difference from Haplogrep 3 on `rcrs` and `rcrs17`. A
  second commit counts events in `backoff.differences_from` (the root's 33-difference limit),
  `root_damage.root_changes` and `root_support`'s kept-site total: 0 calls moved on the same
  inputs. Still by position: `informative_sites` and `_reference_evidence`. A35 and A36
  are not addressed; A35's cases were not rerun.
  _Done (evehapUpdate, 2026-12-29):_ approved by the owner; c3a6f02 (the count by event),
  8a830fe (the root's limit and kept sites) and 364d33e (a partly contradicted event is weak).
  The rule: a run of deleted positions, and the insertions at one anchor, are one event, in a
  node, a sample and a branch. In the score its bases share one weight, the mean of theirs, and
  part of it earns that share. In the back-off it is one site: for a branch when a base is seen
  for it and at most one against (`TOLERATED_STATES_AGAINST`, for a deletion an aligner places
  one base off), against it otherwise; with a base against it and fewer than three for it, it
  is weak support, which cannot place a sample alone (one inserted C of L1b1a16*'s two; one or
  two deleted bases of H27e's nine beside an undeleted one). Proof on the VM at 364d33e, base
  4481b05 (`validation/results/a34/`): real data, 15,344 calls, 252 moved (FASTA 43 rcrs, 40
  rsrs, 45 rcrs17; VCF 42, 39, 43; the 140 BAMs 0), 1,762 rows differ; all with c3a6f02, the
  other two commits 0 rows each. Hand check of the 42 moved on the VCF on rcrs, from the VCF's
  genotypes and the tree: each old call is an ancestor of the new; the VCF, which calls these
  deletions for most carriers (8281-8289d in 175 samples, 290-291d in 33, 106-111d in 2),
  gives each of the 42 an explicit reference genotype at its lineage's; 37 carry every defining
  substitution between the calls, 5 are without one or two (HG02164 5894C; HG02374 5894C and
  150T; HG01341, HG01369, HG02256 194T). The 30x NYGC reads of all 42 show the deletion in
  essentially every read spanning it (HG00729 13,705 with, 0 without; the most without,
  HG02164, 19,380 and 34): the phase 3 VCF's reference genotype there is wrong for all 42, and
  the deeper call is the lineage. Concordance cost: Haplogrep 3 has the old call for 41 of the
  43 FASTA rcrs moves and 40 of the 42 VCF ones, the new for 2 each; on rsrs FASTA old 24, new
  6, neither 10; VCF old 0, new 9, neither 30 (DEVIATIONS.md D16; golden set now 108, 74 and
  114 of 129, from 110, 70 and 116). Simulation at 364d33e (committed as
  `tests/truth/simulation/results/`): 80,000 calls, 50 rows differ, all BAM cells at 0.1x to
  5x, 24 in their quality label only; exact 54,964 to 54,965, ancestor 22,147 to 22,146, NA
  2,717 to 2,716, wrong 172 to 173, wrong-high 11 to 11, high 41,880 to 41,866. Low-coverage
  cost: a B4 sample whose reads do not show the deletion can back off one branch further (R or
  N for B4'5; L2a1m1a to an L2a1 ancestor), since the deletion is one supporting site where it
  was up to nine; one new wrong call (L0a1a3 at 0.1x, 2% errors: NA to L0a2c, "low"). Speed:
  the 2,534-sample VCF on rcrs17, one core, 143.2 s to 150.9 s (5%); memory the same. The
  mitoLeaf records: 10 of the 11 at mitoLeaf's placement, KF540810.1 on its parent B4b1a2b.
  `scoring_golden.json` and `explained.tsv` are re-recorded. Still by position:
  `informative_sites` (the count behind `TOO_FEW_SITES`) and `_reference_evidence` (the score
  of a node that expects nothing, H2a2a1 on rcrs); a run across the origin is not joined. Not
  re-recorded: `validation/results/1kg-phase3` and the real-data rows of `docs/accuracy.md`,
  which still give the calls of b9cabb9.

- [x] **A35** On an unweighted tree a reversal weighs as much as a new mutation _(found by the mtDNA diversity session, 2026-12-29)_  
  Not yet reproduced here. Same run as A34: on the mitoLeaf tree, which has no weights, a
  branch defined by a back mutation at a control-region site is preferred to a sister whose
  coding mutation the record carries (DQ282418.1 and MZ386932.1: `A2+(64)+@16111` over A2d's
  6308T; JN655806.1; and W4a, K1a26, X2m'n over nodes with more supported sites). 760 calls
  in the run rest on reversals alone, and 6% of those disagree with mitoLeaf's own placement
  against 0.35% of all calls. Reproduce, then put the options to the owner (weights for
  mitoLeaf, or a rule for reversals): it moves calls and bears on which tree is the default.
  _Decision (owner, coord R-26, 2026-12-29):_ "yes, build the mitoLeaf weights rule": score a
  mitoLeaf tree with weights derived from its own tree, list every moved call, and leave the
  score formula and the bundled trees alone.
  _Done (evehapUpdate, 2026-12-29):_ a mitoLeaf JSON tree loaded without a weights file is
  scored with weights derived from its own branch counts (`evehap/core/derived_weights.py`,
  design `docs/design/mitoleaf-weights.md`): a poly written `n` times weighs
  `10 - 9 ln(n) / ln(n_max)`, rounded half up to hundredths and then to tenths, a mutation and
  its reversal counted apart. That is the rule Haplogrep's files follow, checked against the
  bundled trees' own poly counts: 5,269 of 5,270 lines of `weights-rcrs.txt`, 4,560 of 4,560 of
  `weights-rcrs17.txt`, 4,555 of 4,588 of `weights-rsrs.txt`
  (`tests/test_core/test_derived_weights.py`). `weights_sha256` records the sha256 of the
  derived table as text. Fixed, on the pinned tree as FASTA: DQ282418.1 and MZ386932.1 are
  A2d and JN655806.1 is L3b1a2, each mitoLeaf's placement. Calls moved, base `f1f312c` against
  the change (`validation/results/a35/`): the report's 23 records, 6; 3,000 GenBank records,
  70 (55 to mitoLeaf's placement, 7 away, 8 between other nodes; agreement 2,768 to 2,816);
  golden set on the mitoLeaf tree, 3 of 129; golden set on the three bundled trees, 0 of 387,
  0 rows differing in any field. A cost to know of: on the 3,000, high-quality calls on
  another branch from mitoLeaf's placement (neither ancestor nor descendant) went from 2 to
  12, while those at the placement went from 2,087 to 2,219 and those at an ancestor from 37
  to 28. HQ012090.1 is fixed, MG660534.1 remains, and 11 are new, each medium before: six
  J1c3 records that carry 188G too are now J1c2 at high (KY409512.1, KY408223.1, KY409480.1,
  KY409486.1, KY409169.1, KJ445894.1; J1c3 is the better-supported placement, so these are
  probably wrong calls); KY408465.1 and KY408539.1, H1+152 to H23; HQ012049.1, A+152+16362
  to `A2+(64)+@153`; OM489695.1 and OM489720.1, `M65a+@16311` with the label now high. The
  bundled trees call the same 11 the same way at high (rcrs 11, rcrs17 10, rsrs 8 of 11).
  Whether a near-tie with another branch should cap the label is a separate question, being
  measured on the simulation. Not fixed: the weights make a missed rare mutation costly
  too (JX171088.1, H11a2 to H24) and can tie two nodes exactly (PV621636.1); one scored state
  (`15946.1C`) has no derived weight. Not rerun: the session's whole run (the 760 calls
  resting on reversals alone and their 6%), the 80,000-sample simulation (it uses the bundled
  trees, whose calls do not change) and anything on the VM. The owner's question of which
  tree is the default is still open.
  _Decision (owner, coord R-39, 2026-12-29):_ "ship weights only for complete, high-coverage
  input and keep unweighted scoring for low-coverage reads." From the truth simulation run on
  the pinned mitoLeaf tree (40,000 samples scored both ways): derived weights 27,999 exact
  and 73 wrong (4 labelled high), unweighted 27,969 and 43 (1); the 33 samples wrong only
  with the weights are all reads of nominal depth 0.1x to 2x.
  _Done (evehapUpdate, 2026-12-29):_ on a tree with derived weights, BAM or CRAM reads whose
  mean depth (the row's `depth`) is below 5 (`WEIGHTS_MIN_READ_DEPTH`,
  `evehap/core/classifier.py`, `docs/thresholds.md`) are scored with every mutation weighing
  the same; the row carries `UNWEIGHTED_LOW_DEPTH` and an empty `weights_sha256`. Exactly 5
  is weighted. Input that is not reads is always weighted, a VCF with a low DP included (the
  simulation has no low-depth VCF; not measured). No gate on the share of the genome
  covered: the simulation's 2,800 partial samples that are not reads have the same outcome
  counts either way. The minor haplotype is scored as its sample's call was. Checked on the
  laptop against `4d9d4db`: the 23 records, 23 rows, 0 differ; 3,000 GenBank records, 3,000
  rows, 0 differ; golden set on the mitoLeaf tree, 129 rows, 0 differ; golden set on the
  three bundled trees, 387 rows, 0 differ (every field, provenance included). The fixture
  BAM ERR1341839 (depth 1.20) on the pinned tree: the row of `f1f312c` plus the warning. A
  2,500-sample slice of the simulation scored three ways (`validation/results/a35/README.md`):
  every row equals the run its warning names; 89 samples of nominal 5x, all read with
  `--damage-filter`, measure below 5 (4.81 to 4.99) and are scored unweighted. Not done: the
  full simulation with the floor (for the VM), the J1c3 records with 188G (finished
  sequences, still weighted), and any cap on "high" for near-ties, which was measured on
  the 80,000-sample simulation of the bundled trees and rejected (a cap at 0.005 caught 0 of
  11 wrong calls labelled high and demoted 11 correct ones; at 0.02, 4 and 3,516).
  _Done (evehapUpdate, review fix, 2026-12-29):_ a read row that no score decided
  (`TOO_FEW_SITES`, `NO_MATCH`) carried `UNWEIGHTED_LOW_DEPTH` and an empty
  `weights_sha256`. It now carries neither: the warning says a scoring was unweighted, and
  none was used; its `weights_sha256` is the run's, the derived table's, as a `NO_DATA` row's
  already was and as such a row on a bundled tree names the tree's weights file. A
  `NO_SUPPORTED_NODE` row was ranked by the scorer and keeps the warning. From the CLI on
  the one read of `tests/fixtures/ERR1341839.chrM.bam` in its first 1,500 positions, pinned
  mitoLeaf tree: `NA TOO_FEW_SITES`, `weights_sha256` `9a7af58c...` (before: with
  `UNWEIGHTED_LOW_DEPTH`, empty). No call changes; such rows' `warnings` and provenance do.

- [x] **A36** A sequence two or three differences from rCRS gets no call and empty lists _(found by the mtDNA diversity session, 2026-12-29)_  
  Not yet reproduced here. MZ459543.1, MZ459720.1, MZ459980.1 and MZ460456.1 return NA,
  `NO_SUPPORTED_NODE`, score 0.0 and empty found, extra and missing lists, on the mitoLeaf
  tree and on the default one, where H2a2a1 with private mutations is expected (rCRS itself
  is called H2a2a1). Reproduce from the accessions and find which rule refuses the call.
  _Done (evehapUpdate, 2026-12-29):_ reproduced on all four trees at `cdbaa65`. The records
  are rCRS with 5563A and 14106C (two of them), 3555C, and 2759C with 10420G; each omits
  position 3107, which changes nothing. Cause: no rule refuses H2a2a1; the score never
  starts there. H2a2a1 expects nothing, so it explains none of the sample's variants and
  scores at most 0.5 (0.4998 for MZ459543.1 on `rcrs`), below any node that carries one of
  them (L0a1b2, 2 of its 86 mutations shown, 0.5136). The back-off from that node tests 12
  nodes up to the root and none is supported, so the row is `NA`; the lists are empty
  because they are read against a called node. rCRS with a variant no node carries was
  already H2a2a1 at 1.000, and with three or more spread over unrelated nodes H2a2a1 at
  0.5 low: only the samples nearest the reference had no call. Fix (rule C): when the
  back-off places nothing, the reference's own haplogroup (the scored node that expects
  nothing, read from the tree) is tested by the back-off's own rules and reported if it
  passes as it stands, with `REFERENCE_HAPLOGROUP_FALLBACK`, its own score (about 0.5),
  quality `low` and never `high`, `call_status` `called`, the private variants in
  `extra_mutations` and the best-scoring nodes in `best_haplogroups`. Not tested for
  `ROOT_TOO_DISTANT`, which says the sample is unlike any lineage of the tree. The rule
  runs wherever a call is made, so also in the pass that places a deletion beside an
  ambiguity code and in the minor-haplotype summary. Moved: the four records, `NA` to
  `H2a2a1 0.500 low` (mitoLeaf and `rcrs` 4 of 4; `rcrs17` and `rsrs` 3 of 4, MZ459720.1
  being H2a2a1 there already). Unchanged: golden set 387 rows, 0 differ; 3,000 GenBank
  records on mitoLeaf, 0 differ; `all23.fasta` 23 rows, only the four. The owner asked for
  both candidate rules to be measured before choosing; rule B (start again from the
  next-best tie group) was measured on the 80,000-sample simulation and rejected
  (`validation/results/a36/`; popmix-fast, 21.9 minutes on 40 workers, every attempt
  recorded in one run that equals the baseline on 80,000 rows; 2,716 no-calls, 2,690
  `NO_SUPPORTED_NODE` and 26 `ROOT_TOO_DISTANT`). No-calls given a call, as exact,
  ancestor, wrong: C 0, 0, 0; B stopping at the 2nd group 5, 69, 46; 3rd 6, 95, 68; 4th 6,
  104, 101; 5th 7, 108, 116; 10th 7, 115, 175; 10th with a score floor of 0.9: 0, 23, 15.
  Every wrong one is labelled low and no row with a call changes under any variant. B
  needs the 4th group to call two of the four records on `rcrs`, where it adds 101 wrong
  calls to 173. The harness is on branch `a36-nocalls`, commit `3ed2710`. Run at
  the fix's commit against its base on popmix-fast, 2026-12-29: 15,344 real-data calls and
  80,000 simulated ones, 0 differ (`validation/results/a36/README.md`). Haplogrep 3 was
  not run on these records; the ranking itself is A40.
  _Done (evehapUpdate, review fix, 2026-12-29):_ the rule had no limit on distance: rCRS
  carrying only the HVS-I variants of an L0 node was H2a2a1 by it for 75 of the `rcrs`
  tree's 189 L0 nodes (8 to 14 variants listed; 74 `NA` at 1.3.2), and with a random tenth of
  each node's variants for 109. Now refused, the row staying `NA NO_SUPPORTED_NODE`, when the
  row would list more than 3 `extra_mutations` at the reference's haplogroup
  (`REFERENCE_FALLBACK_MAX_PRIVATE`, `evehap/core/backoff.py`; the count is the printed list,
  `evehap.core.reported.private_count`, tree-known or not, hotspot polys not listed and not
  counted). Remaining: 0 of 75 and 5 of 109 (2 or 3 listed). Against `0013ea3`: golden 387
  rows, `all23.fasta` 23 rows (the four records still H2a2a1, 1 or 2 listed), 3,000 GenBank
  records on mitoLeaf: 0 differ. From the CLI: `/tmp/r3job/revc/l0.vcf` (eight HVS-I variants of L0d1,
  variant-only) `H2a2a1 0.499` before, `NA` now (`validation/results/a36/README.md`).

- [x] **A37** The branch with fewer supported mutations wins _(found by the mtDNA diversity session, 2026-12-29)_  
  Four of the 19 faults in that session's report have no indel and no reversal, and A34 leaves
  them as they were (run at `364d33e` on the mitoLeaf tree `bc881ced`, all quality high):
  JQ702358.1 and MZ387429.1 are called W4a (143A, 192C; no 196C, no 16286Y) and carry 14097T
  (W9); MZ387642.1 is called K1a26 (4113A; no 16192Y) and carries 1187C and 6357T of K1a36;
  MZ920407.1 is called X2m'n (226C) and carries 16255A and 15314A of X2c > X2c2. In each the
  mutation that places the record ends up in `extra_mutations`. Not diagnosed. First to
  test: whether the score charges the longer path's missing sites more than it credits the
  extra sites found, and whether the same happens on the weighted PhyloTree trees. A fix
  moves calls: bring the owner the rule before changing it. Wanted for 2.0.0rc1 (coord
  ruling R-10 names A34 to A36; this is the part of that report they do not cover).
  _Found (2026-12-29):_ the raw score decides, by 0.0004 to 0.010: with every mutation
  weighing the same, a node that explains one mutation fewer and misses none beats one that
  explains one more and misses one. The weighted PhyloTree trees do not do it.
  _Done (evehapUpdate, 2026-12-29):_ by A35's derived weights, one change. Fixed: JQ702358.1
  and MZ387429.1 are W9 (high), mitoLeaf's placement. Partly: MZ387642.1 now scores K1a36
  best, but K1a36's branch has two sites for it (1187C, 6357T) and one against (6182A), and a
  branch with a conflict needs three, so the call is K1a+195, medium; that gate was left
  alone. Not fixed: MZ920407.1 is still X2m'n (it has X2m'n's 226C, written twice in the
  tree, and of the X2c2 path 16255A and 15314A but not 227G; X2m'n 0.927, X2c2 0.914).
  JQ044839.1 is A38.

- [x] **A38** An uninterrupted 16189 C-tract is spelled `16189d` _(found diagnosing A37, 2026-12-29)_  
  JQ044839.1 on the mitoLeaf tree is called `L2a1+143+@16309` where mitoLeaf places it at
  `L2a1+143+16189+(16192)+@16309`: its C-tract at 16184-16193 has no T, is one base short and holds
  an N (`CCCCCCCNC` for rCRS `CCCCCTCCCC`), the FASTA aligner writes that `16189d`, and the
  tree's `16189C` then reads as not carried (`16189d` is in `extra_mutations`). Not worked.
  Find what Haplogrep and mitoLeaf read there, and whether a tract without its T carries
  16189C; a fix changes the profile and can move calls on every tree, so bring the owner
  the rule first.
  _Done (fasta-alignment, 2027-01-02), with A39:_ a length-variant region with one or two
  unread bases is spelled for each base they may be; a position every spelling agrees on
  is written, the others are left unread and not covered. `CCCCCCCNC` carries `16189C`
  and claims nothing at 16191-16193 (the deletion is at 16193 if the N is a C, at 16191 with
  `16192T` if it is a T). JQ044839.1 is `L2a1+143+16189+(16192)+@16309` on `rcrs`, `rcrs17`
  and mitoLeaf, where mitoLeaf's list has it, and the `rsrs` tree's name for that node on
  `rsrs`. Of the 73,165 public sequences, 89 on `rcrs` have such a region that is read
  anew. `tests/test_length_variant_readings.py`, `tests/test_core/test_length_variants.py`.

- [x] **A39** The 303-315 C-tract insertion is spelled `309.1CT` beside `310C` _(found diagnosing A37, 2026-12-29)_  
  The FASTA aligner writes `309.1CT` and `310C` where PhyloTree writes `309.1C` and `315.1C`
  (eight Cs, T, six Cs for rCRS's seven, T, five; seen on JQ702358.1, MZ386932.1 and
  MZ387429.1, in `extra_mutations` before and after A35). The hotspot exclusion lists `309.1C`, `309.1CC` and `315.1C` and catches neither
  spelling, so both are scored as private mutations. Not worked. Fixing the spelling changes
  the profile and could move calls: measure on the golden set and the simulation, and ask
  the owner before changing it.
  _For 2.0.0 (owner, 2026-12-30: "we should def fix citations, and yes, all four.", R-162):_
  the papers settle the spelling. The ISFG guidelines (Parson et al. 2014, section 3.2:
  indels 3' in the tract; "the long C tracts ... should always be scored with 16189C and
  310C") and Dür et al. 2021 (section 2.4.2) write eight Cs, T, six Cs as `309.1C 315.1C`.
  Reproduced on 2.0.0rc2 from a FASTA of rCRS with those two insertions: `R 0.515 low`,
  `BACKED_OFF`, extra `309.1CT 310C`; rCRS with `315.1C` alone is `H2a2a1 1.000 high`.
  `310C` is a poly on 6 mitoLeaf branches, so the wrong spelling can also credit a branch.
  _See B23 (2027-01-01):_ the same fault in six more published sequences (SWGDAM's examples
  9, 14, 27, 32 and 35, and `16189C 16193.1C` read as `16188.1C 16189C`), each a strict
  `xfail` in `tests/test_empop_notation.py` under "gap 6"; B23's plan puts the fix here.
  Still measure on the golden set, the 2,534 phase 3 sequences and the simulation, and list
  every call that moves.
  _Done (fasta-alignment, 2027-01-02), with A38 and B23's gap 6; FASTA only:_ designed in
  `docs/design/fasta-alignment.md` (reviewed, and the review challenged, before the build).
  When a FASTA record is classified, the bases of eleven regions (Huber 2018's Table 2
  hotspots and the two regions of its section 3.1) are spelled as the cheapest series of
  events on Huber's cost scale with the tree's own rates, and the spelling replaces the
  reader's under a guard: the reader's has an indel nobody publishes, or the new one has
  fewer differences (each repeat unit counted, eveHap's choice), or as many in the two C
  tracts; `16189C` is never given up, `310C` only for the T; no more than 18 bases inserted
  (`evehap/core/length_variants.py`, `evehap/core/length_variant_profiles.py`,
  `Classifier.read_length_variants`). An HSD line and a VCF are read as before (B25).
  **Against the sources**, by tree (`rcrs`, `rsrs`, `rcrs17`, mitoLeaf): SWGDAM's 36
  examples on three backgrounds, 108, 105, 105 and 102 of 108, and the 36 records on
  `rcrs`; Huber 2018 3.1, 15, 11, 11 and 14 of 17; all 46 profiles of Bandelt 2008's
  Table 1, 44, 45, 45 and 42, none that was right broken on `rcrs`; Haplogrep's
  `rules.csv`, 41 of 42 on `rcrs` (41 on each of the others, the challenge's count).
  SWGDAM's misses off `rcrs` are example 32 on `rsrs` and `rcrs17` (`310.1T 315.1C` for
  `311T 315.1CC`) and examples 9 and 15 on mitoLeaf (`16183C 16187.1T 16189C`; `16183d
  16189C 16194C 16195C`): the spelling depends on the tree. The first notes gave "108 of 108"
  and "15 of 17" with no tree. Each miss on `rcrs` and `rsrs` of Huber's and Bandelt's
  is named in `tests/test_length_variant_sets.py`. 98 of B23's 100 gap 6
  expected failures are plain tests; the two left print `456T 456.1T` for `455.1T 456T`
  (the name, B25). 24 planted faults (V1 to V24).
  **Calls moved**, on all 73,165 public complete sequences (razorback, the step on against
  the step off), each listed beside mitoLeaf's haplogroup in
  `validation/results/a39/moved_calls.tsv`: 26,224 records (36%) are listed differently
  on `rcrs` and 185 calls move: 128 nearer mitoLeaf's haplogroup, 2 as far, 27 the
  near-reference back-off (A45), 8 `16188.1C` read as SWGDAM's example 14, 1 where the
  published spelling exposes a scorer tie (JX128061.1, H5a to H5a1a; three more of that
  group on `rsrs`, losses, named in A45), 19 not judged. `rsrs` 176, `rcrs17` 130,
  mitoLeaf 155 (111 nearer). No record loses `16189C` on any tree. The 2,534 phase 3
  records, which carry no insertion: 20, 18, 18 and 20 rows differ on `rcrs`, `rsrs`,
  `rcrs17` and mitoLeaf, and 2, 3, 3 and 1 calls move (NA19654 B2 to B2*1, B2z on
  mitoLeaf, where mitoLeaf lists it; HG04209 M39'70 to M39c; HG03787 and HG03963 M39'70 to
  M39b). A FASTA record against an HSD line in the new spelling: 0 calls differ of 2,533
  and of 2,289. **Cost:** the step's own CPU time inside a run of the 2,534 on `rcrs` is
  0.87 to 1.23 s of 60 to 62 s (1.4 to 2.0%; razorback, three runs), 0.46 to 0.81 s of
  it the first call, which is mostly the scorer's first-use setup that the first record
  pays without the step too; 2.8 s of 108 s on 3,000 GenBank records, which have
  insertions; a one-record run is 0.94 s at base and at the build (median of five pairs,
  laptop).
  **Timed end to end by the lead on the VM** (the speed gate's method: `kg2534.fasta`,
  `rcrs`, 1 worker, one core, 5 interleaved pairs, load 1.4 to 2.0): base `eeda120` median
  52.59 s, head `7620cdf` 53.42 s (+0.83 s, +1.6%), peak 171 and 173 MB. Haplogrep 3's
  recorded 73.95 s was not timed again that day.
  **The simulation** (lead, VM, at `7620cdf`): 80,000 samples, 0 calls moved; its FASTA
  cell has no length variant, so it does not exercise this change (A46).
  _Owner's ruling R-336 (2027-01-02, board topic evehap-fasta-alignment; to the lead's
  question, her words: "Go with your recommendations."):_ the three `rsrs` records with a
  worse call (MT554219.1, OL505327.1, PX366965.1) are accepted as named losses in the
  changelog, the cause being the `rsrs` scorer (A45).
  _After the review of the build and its challenge (fasta-alignment, 2027-01-02):_
  **Lost bases, fixed.** The model could put an insertion of its own at the position
  before a region, where the reader may have written one of the record's, and the
  record's was written over: the rCRS with `301.1G 303.1A` was listed `301.1C 309d` and
  went from H2a2a1 1.000 high to R 0.515 low. A spelling is now taken only if it gives
  the region's bases back (`_decided`; planted fault V24). Of 7,920 made profiles with an
  insertion before a region and one change in it, 73 of the 5,245 whose reader's profile
  has that insertion lost bases on `rcrs` and 72 on `rsrs`; none does now
  (`tests/test_length_variant_bases.py`). No record of the 73,165 had lost a base.
  **The Bandelt set was 30 profiles of the table's 46**, and the notes called it the whole
  table; it is now all 46.
  **Undisclosed, now in the changelog:** the quality and the warnings change for records
  whose call stays (on `rcrs` 866 from medium to high, 53 from high to medium, 5,974 gain
  `HOTSPOT_VARIANT`).
  **Known issues, left for later:** a long insertion cut into pieces (A45, with the two
  records whose score falls); `HSD_UNALIGNED_INDEL` on an HSD line already in the
  published spelling (B25).
  **Follow-up, not for 2.0.0: the guard's clause for `310C`.** Planted fault V4 (`310C`
  may become anything, not only the rCRS's T) is killed only by a unit test that restates
  the clause. A sequence does reach it: seven C, G, six C at 303-315, which is listed
  `309.1G 310C` and with V4 `310G 315.1C`. No source publishes that sequence, so no test
  pins either listing, and the clause may be the worse reading there: `315.1C` is the
  tract's usual state (Bandelt and Parson 2008, p. 18), so `310G 315.1C` is one rare
  change where the kept reading has two. None of the 73,165 records is decided by the
  clause (6 have an A or G in the tract). To settle: drop the clause for 302-318, or let
  `310C` become any read base, on a published case.

- [ ] **A40** The reference's own haplogroup cannot outrank a node that explains one private variant through a contradicted path _(found in A36, 2026-12-29)_  
  Not worked. H2a2a1 expects nothing, so the half of the Kulczynski score that asks how much
  of the sample a node explains is 0 for it, and its score is at most 0.5 once the sample
  has a variant the tree knows; a node that carries the variant gets that half in full
  however much of its own path the sample contradicts (L0a1b2: 2 of 86 mutations shown,
  0.5136, against H2a2a1's 0.4998). A36 calls H2a2a1 only when the back-off from that node
  places nothing. When it places an ancestor the row is that ancestor: rCRS with 5459T is
  `L3 0.518 low`, backed off from D4a1g (`rsrs` 0.521), and rCRS with 73G is `H 0.539
  low`, backed off from H32 (`rsrs` 0.554), where the tree's call is H2a2a1 with one
  private variant. `tests/test_core/test_backoff_contradicted_ancestor.py` pins only that
  they are not D4a1g and not below H3; `tests/test_core/test_backoff_reference.py` pins L3
  and H as they are. A sparse read sample of rCRS with 5563A and 14106C can also be placed
  on the other node's lineage (one read over 200-399, 5500-5699 and 14000-14199: `L0 0.195
  low`). A fix changes the ranking, which moves calls and bears on A37: bring the owner the
  rule first.

- [x] **A41** Warn when a complete sequence's coding region is the reference's _(owner, 2026-12-30; found running 2.0.0rc1 beside Haplogrep 3 on the live registry)_  
  For 2.0.0 final. Of 73,163 public records called on mitoLeaf, 74 were placed on
  the reference's lineage (H2a2, H2a2a, H2a2a1) where Haplogrep 3 placed them outside R0.
  The other session's by-hand look found 62 of the 74 are not full genomes in substance: 54
  hold the rCRS coding region (577-16023) verbatim beside real control-region variants, and
  8 are the reference with one or two changes written in; three studies hold all 62. Ten
  were re-run here (fetched from NCBI, aligned to rCRS): six differ from rCRS only at 263G,
  the 303-315 insertion and 16519C; two carry a control-region motif of another haplogroup
  on a coding region identical to rCRS. eveHap's call is right for the sequence as
  deposited, and its quality does not show the problem: 9 of its 10 `high` calls among the
  74 are filled records, because a copy of the reference fits the reference's lineage
  exactly.
  **Scope, as put to the owner:** a warning on FASTA input only; no call, score or quality
  moves. To settle when worked: the rule (no difference from rCRS over 577-16023, or fewer
  than about three), whether it needs control-region variants beside it, what it does on
  the `rsrs` tree, and that a sound H2a2a1 genome is not flagged without cause: 12 of the 74
  were sound reference-lineage genomes with 0 to 3 private coding changes. Prove on the
  golden set and the 3,000 GenBank records that no row but `warnings` differs, and list
  every row that gains the warning.
  _Done (a41-gzip-vcf, 2027-01-02):_ built as scoped: a warning on FASTA records,
  `CODING_REGION_IS_REFERENCE`, and no call, score, quality or other field moves
  (`evehap/adapters/fasta_reference_coding.py`, added to the record's profile by
  `FASTAAdapter._profile`, so both FASTA readers and any worker count give it).
  **The rule, settled here (the lead's to confirm with the owner):**
  - **Exact, not "fewer than about three".** Every position of 577-16023 at which the rCRS
    has a base was read as that one base: no N, no ambiguity code, no deletion, no position
    a fragment does not reach or does not read at its ends; no base written at the rCRS's
    placeholder, 3107; no base inserted between two positions of the region. One coding
    difference and it is not given: a sound H2a2a1 genome with a private change cannot be
    told from a copy with a change written in, and the 12 sound genomes of the 74 had 0 to
    3. So the 8 "reference with one or two changes written in" are not flagged, and a sound
    H2a2a1 genome with no private coding change is: the text says it may be one.
  - **No control-region variant is needed beside it.** A plain copy of the rCRS warns too
    (J01415.2 does), and so does a fragment that runs at least 40 bases past each end of
    the coding region; one of exactly 577-16023 does not, since a fragment's ends are not
    read.
  - **A control-region-only record does not warn:** it shows no coding position. A record
    with an unread coding base does not either; what was not read is not known to be the
    reference's. A record written with gaps does not: its insertion columns may be gone.
  - **The same on every tree.** A record is aligned to the rCRS on every tree, `rsrs`
    too, and the rule reads the record, not the call. A copy of the RSRS is not looked for.
  - **FASTA only.** An HSD line or a variant-only VCF with no coding variant lists what
    differs; it does not show that each coding base was read. Not given for them.
  - **The text** says what was seen and what it more often is, changes nothing, and tells
    the user to check how the sequence was made (`docs/outputs.md`, the skill's table,
    `docs/thresholds.md`).
  **Proof, base `3545be0` against head, every field but provenance, on the laptop.**
  Rows that differ do so in `warnings` alone, by gaining the code:

  | Set | Rows | Differ, `rcrs` | Differ, `rsrs` |
  |---|---|---|---|
  | 1000 Genomes phase 3 FASTA, `kg2534.fasta` (sha256 `6df01302...`) | 2,534 | 0 | 0 |
  | The same as HSD, `kg2534.hsd` (`e2122cd4...`) | 2,534 | 0 | 0 |
  | Golden set, FASTA | 129 | 0 | 0 |
  | 3,000 GenBank records of `validation/results/a35/sample.tsv` | 3,000 | 16 | 16 |
  | GenBank records that hold the rCRS coding region verbatim | 449 | 449 | 449 |

  No 1000 Genomes sample warns. The 16 of the 3,000: JX153746.1, KF162270.1, KU686490.1,
  KU686495.1, KU686514.1, KU686549.1, KU686618.1, KU686676.1, MZ846423.1, ON983172.1,
  ON983184.1, ON983223.1, ON983228.1, ON983252.1, ON983275.1, ON983281.1, the same on both
  trees; on `rcrs` 12 are called H2a2a, 1 H2a2a1 (JX153746.1, the only `high`: a copy of
  the reference but for two bases put in before 577), 2 R and 1 H, those three backed
  off. The 449 were found by an independent test, not by eveHap: of the
  64,581 public GenBank mitochondrial records in the local cache
  (`mitoleaf-enrichment/data/genbank_cache`), those whose text holds rCRS 577-3106 and
  3108-16023 verbatim, joined by the N or by nothing. Every one of the 449 warns and the 16
  are exactly the 449's members among the 3,000, so the rule and the string test agree on
  3,433 records. Two submissions hold 391 of the 449 (ON983..., 200; KU686..., 191). By
  hand, by string comparison with the rCRS: KU686490.1 differs outside the coding region
  at 16224C and 16311C, ON983184.1 at 16223T, MZ846423.1 at 16176T, and J01415.2 is the
  rCRS itself. On `rcrs` the 449 are called H2a2a 361, H2a2a1 32, and 34 of them `high`:
  the quality does not show the problem, as the task says. The 3,000 were put together
  again from the cache in the order of `sample.tsv`: 49,742,903 bytes as A35's file, but
  not its sha256, so the order differs. HQ610936.1 is not flagged: it is the rCRS with
  8276.1C, a coding insertion.
  Same bytes on `--workers` 1 and 4, on both scorers (`EVEHAP_SCORER`) and on both FASTA
  readers (`EVEHAP_FASTA`), for each set on each tree.
  Tests: `tests/test_adapters/test_fasta_coding_region_reference.py`, 27 cases on each
  FASTA reader, expected values from records made by hand from the rCRS; 13 failed before
  the code for want of the warning, and each "does not warn" case was seen to fail with its
  part of the rule taken out (the ends 577 and 16023 and their neighbours 576 and 16024,
  insertions, the placeholder, unread bases, gapped records).
  `test_rcrs_itself_is_an_ordinary_h2a2a1` changed: the rCRS as a FASTA record now carries
  the warning, which is the point of the task.
  Cost: the positions are read in order and nearly every genome differs at 750, so the
  answer comes within 200 lookups; not timed.
  Not done: the fast tier and the whole suite (for the VM); the ten records re-run for
  the task were not looked for by accession.
  _Tests made quicker (a41-gzip-vcf, 2027-01-02):_ the file classified each record in a
  run of its own, 54 runs and about 50 s of the fast tier. Its records now go in one FASTA,
  classified once by each reader on `rcrs` and once on `rsrs`, and each test reads its own
  record's row: 51 tests, one expectation each, 14 s on the laptop. One test still
  classifies a record alone, since the others no longer show that. Seen to fail as before
  with insertions not looked at and with the region started at 578.
  _After the review and its challenge (a41-gzip-vcf, 2027-01-02; `/tmp/a41-review/report.md`,
  `/tmp/a41-challenge/report.md`):_ the rule is as built; the text is changed.
  - **The text no longer vouches for the call.** It said the call "is right for the
    sequence as written". Of the 449 records, 45 are called off the reference's lineage
    on `rcrs`, and of the 404 on it, 250 are called outside H, HV, R0 and R from their
    control region alone (the challenge's counts): the call can be wrong either way. It
    does not say the call rests on the control region alone either, which is false: the
    coding region is scored and pulls these calls to H2a2a. It names every haplogroup of
    the rCRS tree with no coding difference from the reference (H2a2a, H2a2a1 and its
    branches d, f, g, h), drops "more often" (that rested on two submissions, 391 of the
    449), and says what to do: classify the record again with every base that was not
    sequenced written as N. The challenge tried that on ten of the records: each gave its
    control region's call, `low` with `LOW_COVERAGE`, and no warning.
  - **Quality.** Of the 449 on `rcrs`, 350 are `low`, 65 `medium` and 34 `high` (the
    challenge's counts); `CHANGELOG.md` said "often with high quality" and now gives them.
  - **A fragment of exactly 577-16023 does not warn** (see above); a test now holds it.
  - **Owner decision (R-337, 2027-01-02):** "Go with your recommendations." The rule is
    confirmed as built: exact, FASTA only, and a record with a few coding bases written N
    and every other one the reference's does not warn. Such records are 8 of 64,581
    public ones, none from the two filled-in submissions, and an N is a sign that what
    was not read was marked.
  No call, score, quality or warning code moves: only the warning's words.

- [x] **A42** On complete input a branch is supported when more sites are for it than against, and the contradicted-ancestor rule is not applied _(owner, 2026-12-30; measured)_  
  The owner's goal for 2.0, 2026-12-30: "The end goal for 2.0 should be that we meet or
  exceed what is set by haplogrep 3: at least as deep, perhaps deeper, unless the deeper
  call is very obviously wrong and a bug in haplogrep3."
  _Decision (owner, 2026-12-30):_ asked "Which do you want built: rule E alone (more sites
  for than against, on complete input), E plus dropping the contradicted-ancestor rule on
  complete input, or the full 'no back-off on complete input'?", she answered "e plus
  dropping".
  **Evidence.**
  - 1000 Genomes phase 3, 2,534 complete sequences, against Haplogrep 3.3.2 on the same
    tree (`validation/results/1kg-phase3`, at `20131fb`): on `rcrs` eveHap is less specific
    in 173 rows. All 173 are the back-off stepping up from Haplogrep 3's node, which is
    eveHap's best-scoring node too: 91 have one site against the node's branch and fewer
    than 3 for (29 with one for, 62 with two), 56 two or more against (48 of them with more
    for than against), and 26 are refused by A30 with their own branch supported. In none
    does the sample lack all of the deeper node's defining variants (148 show some, 25 all).
  - Truth simulation, 80,000 samples (seed 20261206), every candidate recorded beside
    eveHap's own call, on popmix-fast at `0081f54`, 2026-12-30 (1,540 s on 40 workers;
    `validation/results/a42/simulation_candidates.txt`): on the 12,926 complete samples
    rule E moved 25 (23 from an ancestor to the exact node, 1 to a nearer ancestor, 1 from
    no call to exact) and made none worse; rule H (A30 not applied, the branch test as it
    was) moved 0. Control: 80,000 samples, 0 differ from eveHap's own call.
  - The two values E replaces, one site against tolerated beside three for
    (`TOLERATED_CONFLICTS`, `MIN_SUPPORT_WITH_CONFLICT`), were chosen on simulated sets, not
    real data: A1's _Progress (review fixes, a-backoff)_, "+15-19 exact on perturbed full
    VCF/BAM, none becomes wrong on 25 input sets x 2 trees" (2b8b4ac), and the constant's
    own comment in `evehap/core/branch_evidence.py`.
  Complete input, as measured: at least 0.99 of the 16,569 positions shown (the profile's
  coverage as scored) and, for BAM or CRAM, a mean read depth of at least 15.
  _Done in part (depth-rule, 2026-12-30, `1bb03c2`):_ **rule E is built; A30 is still applied.** On
  complete input (`evehap/core/complete_input.py`, the two floors named there) the back-off
  takes a branch as supported when more strong sites are for it than against
  (`BranchEvidence.is_supported_when_complete`); every other input, and the test of the
  reference's own haplogroup (A36), keep the rule of A1. No option and no output column
  changed.
  Not built then, and why: with A30 not applied, complete input a few variants from the
  reference is called a deep unrelated node. The rCRS with 5459T is D4a1g (0.518 `rcrs`,
  0.521 `rsrs`, FASTA and 30x reads; L3 now), the rCRS with 2759C is L0a1a1 (0.508; H2a2a1
  by A36 now), with 10420G beside it too, and the rCRS with 5563A and 14106C is L0a1b2
  (0.514; H2a2a1 now): three of the four GenBank records A36 was written for. The
  reference's haplogroup expects nothing and
  scores at most 0.5 (A40), so nothing but A30 stops the walk from the one node that
  carries the variant. `tests/test_core/test_backoff_contradicted_ancestor.py` and
  `tests/test_core/test_backoff_reference.py` pin those calls and were left as they are
  (`validation/results/a42/pinned_cases.tsv`). The simulation did not show it: rule H
  moved 0 of its 12,926 complete samples.
  **For the owner (answered below):** the narrowest guard found keeps A30 only for a
  sample whose row at the reference's own haplogroup would list at most 3 private variants
  (`REFERENCE_FALLBACK_MAX_PRIVATE`, the limit A36 already uses). Measured in the harness
  as candidate `EHN`, beside `EH` (E with A30 not applied), not built: it leaves every
  pinned case as it is now, and on the 2,534 sequences gives the same call as `EH` in every
  row on both trees. One pinned test would still change under either: H3b's sequence with
  6776 put back to rCRS's T is H now (A30) and would be H3b; Haplogrep 3 has not been run
  on it.
  Moved by what is built, base `d38594e` against this change, every call listed in
  `validation/results/a42/moved_calls.tsv`: the 2,534 phase 3 sequences, 118 calls on
  `rcrs` and 81 on `rsrs`, each to a descendant of the old call, no other row differing in
  any column. Against Haplogrep 3: 109 and 77 now equal its call, 3 and 3 are nearer it, 5
  and 1 are deeper than it (each eveHap's best-scoring node with two of its branch's three
  sites shown), and HG00543 stays on another lineage (B5a to B5a2; Haplogrep 3 has R30, and
  the `rcrs` tree file names HG00543 as B5a2's own sequence).
  Less specific than Haplogrep 3: 173 to 64 and 159 to 82. With A30 not applied (`EH`) it
  would be 37 and 58: 27 and 24 more rows, listed in `a30_rows.tsv`; the analysis before
  the decision counted 136 and 100 rows recovered by `EH`, and the harness run here gives
  the same. Golden set, 387 calls: 24 moved (10, 6, 8 on `rcrs`, `rsrs`, `rcrs17`);
  `tests/fixtures/golden/explained.tsv` loses 16 rows that now agree and has 8 with the
  new call, and the floors of agreement are 115, 78 and 119 (were 108, 74, 114).
  Other tests whose input or stored row changed, each by the tree: the invariance suite's
  back-off sample is B2e without 6119T (one of two sites; J1c without 185A, one of three,
  is J1c now); the perturbed VCFs of `tests/test_truth/test_back_off.py` revert three of
  B5b3's six sites to stay back-offs, and the two as they were are the nodes themselves;
  `tests/fixtures/scoring_golden.json` was recorded again for HG00543 on `rcrs` and
  `rcrs17` (8 of its 10 rows unchanged).
  eveHap's call at this change against harness candidate E recorded at `c4d999e`, where
  eveHap's rule was still the old one: 2,534 rows on each tree and 129 on each of three, 0
  differ. From the CLI on real data: `evehap classify` on the ungapped phase 3 FASTA
  (sha256 `6df01302aaa70a594c3c8e544529f3b5bd200839f82f32691815d833c1db07e4`), NA20858 on
  `rcrs` is `W4 0.942 high` where it was `W+194 0.899 medium`.
  Not done: the 80,000-sample simulation and the validation sets at this change (to be run
  on the VM; `tests/truth/simulation/results/` and `validation/results/*` but `a42` are of
  eveHap before it); real BAM or CRAM input; the mitoLeaf tree (A37's MZ387642.1, two
  sites for K1a36 and one against, should now be K1a36: not run). Three calls on each tree
  moved a step deeper and went from `medium` to `low`, because a backed-off call's score is
  the share of its own branch's sites that are for it (HG03238, NA18881, NA19383).
  _Decision (owner, 2026-12-30, coord ruling R-143; her first choice above is R-131):_ asked
  "Do you want me to build the guard on local branch depth-rule, with no push? (Guard: on
  complete input keep the contradicted-ancestor rule only when the sample's row at the
  reference's haplogroup would list at most 3 private variants; drop it elsewhere.)", she
  answered "yes, build the guard".
  _Built (depth-rule, 2026-12-30, `331e8ff`):_ **the whole of "e plus dropping" is built,
  with the guard as a comparison, not the count R-143 approved; she accepted the comparison
  afterwards (R-148, below).** R-143 approves "the
  guard" as a count: at most 3 private variants at the reference's haplogroup. That was
  built first and failed a pinned A36 test:
  `tests/test_core/test_backoff_reference_cap.py::test_two_of_the_tree_and_two_unknown_are_no_call`,
  the rCRS with 5563A, 14106C and two variants no node has (four private variants), which
  must be no call, was L0a1b2 0.514 `low`; so were the rCRS with 5459T and three more
  (D4a1g) and with 2759C and three more (L0a1a1). The count was replaced, by the lead's
  engineering decision and not an owner ruling, with a comparison that has no number: on
  complete input A30 is applied to a sample that is no nearer the node the walk starts
  from than the reference, that is, one with no more variants than it has differences
  from that node's expected states (`evehap.core.backoff.nearer_reference`, `walk_rules`;
  both counts are `differences_from`, the reference's being of the states that expect
  nothing). A tie keeps A30. The owner was asked about the comparison afterwards and
  accepted it (R-148, below). Input
  that is not complete, and the test of the reference's own haplogroup (A36), are
  unchanged. No option and no output column changed. `evehap/core/backoff.py` was over
  800 lines with it: the tree's ancestry (`phylogenetic_parents`, `common_ancestor`,
  `rsrs_nodes` and their helpers) moved to `evehap/core/ancestry.py`, re-exported, with
  no change of behaviour. The harness's control follows the rule (`current` equals the new
  candidate `EHC` wherever a candidate is applied; `EHN` is kept as the count form,
  beside `before`, `E` and `EH`).
  Why the comparison separates the two kinds: the 27 `rcrs` and 24 `rsrs` real rows A30
  held back have 11 to 78 variants and differ from their start node at 1 to 13 sites
  (smallest margin 9); the rCRS with one to four private variants has 1 to 4 and differs
  from the node that carries one of them at 34 to 86. A sample passes the guard only if
  it carries more than half of what the node expects.
  Edges examined. (1) Ties keep A30, as before A42: on `rsrs` the rCRS with R0b's 13
  branch variants differs from R0b at 13 sites and stays R0 (dropping on a tie would make
  it R0b). (2) The reference's own lineage: the rCRS is H2a2a1, with 263G H2a2a, with
  8182T H2a2a1e (also with five private variants beside it), with 6632C and 16051G
  H2a2a1c, on both trees; nothing there is below a contradicted ancestor. (3) `rsrs`: the
  reference's haplogroup expects nothing on either tree, and the guard counts the sample's
  variants against the reference sequence, so it does not depend on where H2a2a1 sits, nor
  on the tree holding it. (4) Reference-like samples with 4 to 7 private variants, both
  trees: with 5459T on the reference's lineage, with 2759C or 5563A and 14106C no call, as
  before A42. (5) A scan of 300 nodes a tree (seed 20261230), each as three whole
  sequences: the rCRS with the node's own branch variants (count form: 64 `rcrs` and 52
  `rsrs` calls differ from the rule before; comparison: 2 and 1), the rCRS with its and
  its parent's (count 145 and 117; comparison 1 and 3), and the node's sequence with its
  parent's branch put back (comparison equals A30 dropped in all 300 and 300). The 7
  that the comparison lets move are long branches near R of which the sample carries
  more than half (R1a 15 variants and 14 differences, R30b1 21 and 13, P8 17 and 13,
  R1a1 17 and 13, U2b2 17 and 15): each is called the node, as with A30 dropped. That is
  what the rule is meant to do, and the owner should see it: the rCRS with all 21 of
  R30b1's own variants is R30b1, not R.
  Pinned cases, 24 (12 on each of `rcrs` and `rsrs`;
  `validation/results/a42/pinned_cases.tsv`): 22 as before A42. The other two are one
  sequence on the two trees: H3b's with 6776 at rCRS's T was H (A30) and is H3b, 0.945
  and 0.930 `high`. `test_a_node_below_a_contradicted_ancestor_backs_off_above_it` now
  gives that sequence without 200 positions (not complete input) and still expects H;
  `test_h3b_without_h3s_site_is_h3b_on_complete_input` pins H3b on the whole sequence.
  Haplogrep 3.3.2 (popmix-fast, 2026-12-30, rank 1, the bundled trees) calls it H3b on
  both trees (0.9447, 0.9676), and the two new hand-worked cases as the tests expect:
  A5a1b with 14944C is A5a1b (0.9683, 0.9626), B4i1 with 6302A is B4i1 (0.9759, 0.9667).
  Moved by this second half, `1bb03c2` against this change, every column but provenance,
  each call listed in `validation/results/a42/a30_rows.tsv`: the 2,534 phase 3 sequences,
  27 calls on `rcrs` and 24 on `rsrs`, each to a descendant of the old call and to the
  sample's best-scoring node, no other row differing in any column. Against Haplogrep 3:
  all 27 `rcrs` calls and 23 of the 24 `rsrs` ones now equal its call; HG01205 on `rsrs`
  is `L3b1a+16124T!` where Haplogrep 3 has L3b1a (16124T shown; on `rcrs` both tools call
  the same node, `L3b1a+@16124`); none is on another lineage. Quality: 23 and 19 from
  `medium` to `high`, 2 and 2 from `low` to `high` (HG03238, NA18881), 1 and 1 from `low`
  to `medium` (NA19383), none down; those three are the calls the first half had left at
  `low`. Golden set: 4, 3 and 3 more calls (`rcrs`, `rsrs`, `rcrs17`), all now equal to
  Haplogrep 3's; `tests/fixtures/golden/explained.tsv` loses those 10 rows and the floors
  of agreement are 119, 81 and 122.
  The count form and the comparison form, each run on all of it: 2,534 rows on each of two
  trees and 129 on each of three, 0 differ in any column.
  A42 as a whole, `d38594e` against this change
  (`validation/results/a42/moved_calls.tsv`): 142 calls on `rcrs` and 102 on `rsrs` (3 on
  each moved by both halves), 12, 7 and 9 of the golden set's 387. Less specific than
  Haplogrep 3: 173 to 37 and 159 to 58.
  eveHap's call at this change against harness candidates `EHN` and `EH` recorded at
  `1bb03c2`, and against `EHC` at this change: 2,534 rows on each tree and 129 on each of
  three, 0 differ; on these sequences neither guard holds anything back.
  Also for the owner: 13 of the 27 `rcrs` rows and 12 of the 24 `rsrs` rows end below a
  branch that is one insertion or deletion alone (15944d, 2232.1A, 15944.1T, 60.1T),
  which the sample as read from the gapless FASTA does not carry: the call names a
  haplogroup that expects it, the row counts one conflicting site on the path and 12 and
  11 of them are `high`. Haplogrep 3 makes the same call from the same input. Reported,
  not changed.
  From the CLI on real data: `evehap classify` on the ungapped phase 3 FASTA (sha256
  `6df01302aaa70a594c3c8e544529f3b5bd200839f82f32691815d833c1db07e4`), NA18881 on `rcrs`
  is `L3f1b1a 0.966 high` where it was `L3 0.667 low` at `1bb03c2` and `L3'4 0.899
  medium` at `d38594e`.
  Not done then: the owner's confirmation of the comparison; the 80,000-sample simulation
  at this change (a run at `1bb03c2` with `EHN` recorded moved 0 samples against the rule
  built there; `EHC` had not been run on it) and the validation sets; real BAM or CRAM
  input; the mitoLeaf tree. The decisions and the proof follow.
  _Decision (owner, 2026-12-30, coord ruling R-148):_ asked "Do you accept the comparison
  form of the guard? (On complete input the contradicted-ancestor rule is kept when the
  sample differs from the reference sequence by no more than it differs from the node the
  walk starts from; this replaces the 'at most 3 private variants' form approved in
  R-143.)", she answered "yes".
  _Decision (owner, 2026-12-30, coord ruling R-145):_ on the quality labels of the calls
  this moves, she ruled "as built": no cap and no new warning.
  _Done (depth-rule, 2026-12-30):_ proved on popmix-fast at `331e8ff` against base
  `d38594e`, rows compared on every column but provenance
  (`validation/results/a42/README.md`, its last section; every moved call in
  `validation/results/a42/moved_calls_vm.tsv`). Real data: 1000 Genomes phase 3, 2,534
  people, FASTA and VCF on `rcrs`, `rsrs` and `rcrs17` (142, 102, 103 and 147, 107, 108
  calls moved); every HGDP high-coverage chrM BAM, 828, and 500 NYGC 30x chrM BAMs, on
  `rcrs` and `rsrs` (29 and 24; 28 and 23); AADR v66.p1, 100 ancient BAMs, on `rcrs` (0).
  17,960 calls, 813 differ, each a moved call: every one on complete input (the reads at
  0.99934 to 0.99994 of the genome and a mean depth of 6,777 to 21,225), every one to a
  descendant of the old call (600 one step, 213 two to eight), none shallower, none to
  another lineage, no new no-call, no quality label down (579 `medium` to `high`, 234
  unchanged), and 0 rows with a changed `minor_haplogroup` or `minor_verdict`. Of AADR's
  100 rows 90 show less than 99% of the genome; none differs, nor do the 9 complete ones.
  Truth simulation at `331e8ff` (1,661 s on 40 workers): 80,000 calls, 25 differ from the
  stored ones, exactly the rows of `simulation_moved_expected.tsv`; exact 54,965 to
  54,989. Depth harness (1,402 s on 40 workers): control 0 of 80,000; `EHC`, `EHN`, `EH`
  and `E` each differ from `current` in 0 samples and from `before` in 25, none on input
  that is not complete. The stored results were made again at `331e8ff`
  (`validation/results/rerun.sh`; `tests/truth/simulation/results/`): against Haplogrep
  3.3.2 on `rcrs`, phase 3 FASTA 2,318 to 2,451 exact of 2,534 and less specific 173 to
  37, VCF 2,311 to 2,449, HGDP reads 761 to 789 of 828, NYGC reads 452 to 477 of 500;
  AADR unchanged in all six files. For the owner to see: two HGDP calls from reads on
  `rsrs` that equalled Haplogrep 3's are now below it, HGDP01102 `D4b2b2b` (Haplogrep 3
  `D4b2b2`; on `rcrs` both tools call `D4b2b2b`) and HGDP01386 `H3am` (Haplogrep 3 `H`;
  0.841 `medium` before and after), the node DEVIATIONS.md D5 names. From the CLI on real
  data: `evehap classify` on the HGDP chrM BAM of HGDP00191, `rcrs`, is `W4 0.949 high`
  where it was `W+194 0.899 medium`. Not done: CRAM input; the mitoLeaf tree.
  _Decision (owner, 2026-12-31, coord ruling R-247):_ shown four candidates for HGDP01386
  (H3am from reads on `rsrs` since this task; Haplogrep 3 calls it H), she chose "fourth
  candidate": `EHCAW` of the depth harness. On complete input, for a sample that is not
  nearer the reference, a node the contradicted-ancestor rule would refuse is refused
  where both hold: no strong site for it below the contradicted ancestor is at a state
  the tree changes to on fewer than 10 branches (`STABLE_CONFLICT_BRANCHES`, the number
  A30 uses for the site against), and over the branches below the node at which the walk
  would stop with A30 applied the strong sites for are no more than the sites against.
  Before choosing she ruled "measure the no-constant form fully, then decide" (R-227) on
  `EHCAR`, which compares the branch counts of the site for and the site against in place
  of the 10.
  _Done (depth-cumulative, 2026-12-31; review to follow):_ **`EHCAW` is built, and the
  pass of every set through the CLI at this change has run** (the last item below).
  Measured before the choice, against `331e8ff` on
  popmix-fast (`validation/results/a42/cumulative/README.md`, every moved call in
  `moved_calls.tsv` there):
  - `EHCAW`: 18,347 real calls (phase 3 FASTA and VCF on three trees, golden on three,
    828 HGDP and 500 NYGC BAMs on two, AADR 100), 3 differ; 80,000 simulated, 0 differ.
    The 3: HGDP01386 on `rsrs` (`H3am` to `H`, 0.841 medium both) and HG04182 on `rsrs`
    from the FASTA and the VCF (`D4j+16311T!` to `D4`, 0.899 medium both; Haplogrep 3
    calls the deeper node from the FASTA on `rsrs`, and D4 on `rcrs` from the FASTA and
    from the VCF, as eveHap does there). Of A42's 813 moved calls 810 stay; none of the
    600 one-step moves is taken back. No quality label changes, no new no-call, none on
    input that is not complete. The 18,347 are the harness's rows of the rule, recorded
    beside the CLI's; through the CLI with the rule built (`92f4130`, `11c6a18`): phase 3
    FASTA and VCF and golden on three trees and 12 BAMs on two, 15,615 calls, those 3
    differ, and the simulation, 80,000 calls, 0 differ.
  - Not taken, a sum by count alone: `EHCA` (below where A30 would have stopped) moved 22
    calls and `EHCS` (below the last supported ancestor) 181, 139 of them calls A42 had
    not moved; both make A5a1b off A5a1 and H3b off H3 the ancestor again, which
    Haplogrep 3 calls A5a1b and H3b.
  - Not taken, `EHCAR`, built at `3023d5a` and run on everything through the CLI: the
    same 3 of 18,347 calls and 0 of 80,000; beside `EHCAW` 0 calls differ on either. It
    refuses every node `EHCAW` refuses and also one whose site for is on fewer than 10
    branches but more than the site against. On made sequences, every node with its
    parent's branch put back (5,635 on `rcrs`, 4,809 on `rsrs`), `EHCAW` backs off where
    `331e8ff` does not at 1 and 25, `EHCAR` at 89 and 125. At the 188 where only `EHCAR`
    backs off Haplogrep 3 calls the deeper node at 164, the shallower at 17 and another
    at 7; 132 of them turn on a difference of one branch between the two counts, and 193
    more one-site cases are kept only by an exact tie, H3b on `rcrs` (3 against 3) among
    them. At the 26 where `EHCAW` backs off Haplogrep 3 calls the deeper node at 12, the
    shallower at 13 and another at 1.
  - Known edge of `EHCAW`: 182T is on exactly 10 branches of the `rsrs` and `rcrs17`
    trees (15 of `rcrs`); on 9 it would count as stable and HGDP01386 would be H3am.
  - Tests: `tests/test_core/test_backoff_complete_input.py` pins, as made sequences, H
    with 182T and without 6776C (H on both trees), `D4j+16311T!` without 11696A (D4 on
    `rsrs`), A5a1b and H3b off their parents (kept), L1b1a4a off L1b1a1'4 (kept) and H1c2
    without 477C (H1c2, where `EHCAR` gave H1).
  - The full pass through the CLI, `evehap classify` at `5d9c27c` against `331e8ff` on
    popmix-fast, run by the lead on 2026-12-31 (simulation 19:05:23Z to 19:35:29Z, real
    sets 19:35:29Z to 20:48:16Z; 327 commands, 0 failed). The counts are as the lead read
    them from the job's log and its comparison; the result files are on the VM in
    `~/evehap/a42-cumulative-5d9c27c/` and were not copied off it. Real sets, every
    column but provenance: 18,347 calls, 3 differ, each a moved call: HGDP reads on
    `rsrs` 1 of 828 (HGDP01386, `H3am` 0.841 medium to `H` 0.841 medium), phase 3 FASTA
    on `rsrs` 1 of 2,534, phase 3 VCF on `rsrs` 1 of 2,534. 0 differ in each of: FASTA
    and VCF on `rcrs` and `rcrs17` (2,534 each), golden on the three trees (129 each),
    HGDP reads on `rcrs` (828), NYGC reads on `rcrs` and `rsrs` (500 each), AADR on `rcrs`
    (100). Control: the harness's walk of eveHap's rule differs from the CLI's call in 0.
    Simulation (1,772 s on 40 workers): 80,000 calls, 0 differ from `331e8ff`; control 0.
    Identity with what was measured before the choice: the CLI's call at `5d9c27c`
    against the harness's `EHCAW` row recorded at `3023d5a`, 18,347 calls, 0 differ; the
    CLI's row at `5d9c27c` against the CLI's row at `11c6a18`, every column but
    provenance, 15,591 rows (phase 3 FASTA and VCF and golden on three trees), 0 differ.
    So the moved calls are those already listed in
    `validation/results/a42/cumulative/moved_calls.tsv` under `EHCAW`, the two on phase 3
    being HG04182's.
  - Not done: the stored results under `validation/results/` (`rerun.sh`) are still
    those of `331e8ff`, and three of their rows are stale until they are made again
    (HGDP01386 in `hgdp`, `rsrs`; HG04182 in `1kg-phase3`, FASTA and VCF on `rsrs`). Not
    measured: CRAM input; the mitoLeaf tree.
  _Review (2026-12-31, of `3c92250..5d9c27c`, then challenged; the challenge stands):_
  tally 1 holds, 2 corrected, 0 wrong, 2 not required, 1 added. The code does what the
  ruling says.
  - Holds, fixed: `docs/thresholds.md` and `DEVIATIONS.md` D4 still stated the rule
    without the exception; both now have it, and D4 says 23 of the 24 `rsrs` rows have
    the call of their best-scoring node, HG04182 being D4 again.
  - Corrected, fixed: the sum of stable sites over the branches between the node and the
    contradicted ancestor (`evehap/core/contradicted.py`) had no test; with the line
    removed every tier passed, and 47 made sequences on `rcrs` and 64 on `rsrs` moved.
    `test_a_stable_site_on_a_branch_between_keeps_the_node` pins it: H4a1a with H4a's
    4024G and 14582G put back is H4a1a on `rcrs` (8269A on 10 branches, H4a1's 14365T on
    1; two for, two against), and H4a1 with the line removed, which is how the test was
    seen to fail.
  - Corrected, its own task: on `rsrs` the weights give common back-mutated states a rare
    change's weight, which is why both people reach this rule (A44). eveHap does not
    misread the file. It does not block this task.
  - Added, for the merge: `depth-cumulative` into `evehapUpdate` conflicts in this file
    alone; keep both sides and run the fast tier on the result. `331e8ff` is not in
    `evehapUpdate`, so the merge brings in all of A42.
  - Cut as not required: that HG04182's entry lacked Haplogrep 3's `rcrs` call (the
    disagreement was already disclosed; the sentence is added all the same), and that the
    comment on `STABLE_CONFLICT_BRANCHES` does not name its second job (the docstring of
    `stable_support` names the constant and this task, and a threshold of 11 fails three
    tests).
  - The review also found: input that is not complete untouched (2,399 made sequences on
    `rsrs`, `rcrs17` and mitoLeaf, 0 differ with the rule on or off); on a local copy of
    the mitoLeaf tree, not the pinned version, 3,999 complete made sequences, 0 differ
    from an independent version of the rule.
  _Rebased (depth-cumulative, 2027-01-01):_ `depth-rule` and `depth-cumulative` were
  rebased from `d38594e` onto the speed stack, `workers-start` at `29719c7` (R12 to R29:
  the scorer in Rust, the fast FASTA and VCF readers, R20, `--workers` for FASTA and HSD).
  The same 7 and 18 commits, none squashed. The commits this task's notes and
  `validation/results/a42/` name are now, old to new (the old ones stay on
  `backup/depth-rule-3c92250` and `backup/depth-cumulative-c1d83ec`): `c4d999e` `5f97d24`,
  `1bb03c2` `3d0d946`, `331e8ff` `f32d027`, `3c92250` `9180358`, `44df1b6` `6cb16b8`,
  `2bc740a` `cb4439a`, `92f4130` `170852f`, `11c6a18` `b6a3edf`, `19d0f49` `2d11365`,
  `3023d5a` `5db5ff4`, `f9fb903` `2ecb618`, `5d9c27c` `e589ac5`, `c1d83ec` `c5479b7`. The
  stored results and the VM's runs are of the old ones.
  Changed in the rebase, two things. `profile_is_complete`
  (`evehap/core/complete_input.py`, in `3d0d946`) takes the depth from the profile's facts
  (R15) and asks it only of reads: as written it read all 16,569 observations of every
  FASTA and HSD sample for a depth nothing uses. Six tests in
  `tests/test_core/test_complete_input.py`, seen to fail first. No output changes, so
  `CHANGELOG.md` has no entry for it. And the harness's patch of `Classifier._place`
  (`tests/truth/simulation/depth_candidate.py`, in `ceae429`) takes and hands on the
  facts, as `_place` now does. The rule itself is in the back-off, which reads the Rust
  scorer's ranking as it reads the Python scorer's list: nothing was needed of the crate,
  and no sample is sent to the Python scorer.
  Proved on a Mac, the stack without the rule (`e381520`) against the rebased head
  (`f2ed69c`, which `c5479b7` differs from by the help text and documents of `29719c7`
  alone), every column but `input` and `evehap_version`: the golden set (129) and the
  2,534 phase 3 sequences as FASTA and as HSD, each on `rcrs`, `rsrs` and `rcrs17`, and
  the HSD fixture (4): 15,603 calls, 720 moved (golden 12, 7, 9; FASTA 142, 101, 103; HSD
  the same; fixture 0), every one listed in `validation/results/a42/rebase/`. Against this
  task's record: 0 recorded and not moved, 0 moved and not recorded, 0 moved to another
  call, score or label; HG04182 on `rsrs` is `D4 0.899 medium` on both. With
  `EVEHAP_SCORER=python` (FASTA and HSD) and `EVEHAP_FASTA=reference` (FASTA), 2,534 on
  `rcrs` and `rsrs`: the same bytes as the default. `--workers` 1 against 4, FASTA and HSD
  on `rcrs` and `rsrs`: the same bytes. The 18 FASTA rows of `pinned_cases.tsv` through
  the CLI under each engine: as recorded. Fast tier at `f2ed69c`, 9,269 passed, with the
  default engines and again with the Python scorer and the reference FASTA and VCF
  readers. Time, 2,534 on `rcrs`, one process, on a busy laptop: FASTA about 25 s and HSD
  about 9.7 s with and without the rule; the rule's own work is about 0.1 s.
  Stale stored results. By content, three files made at `331e8ff`, before `EHCAW`:
  `validation/results/1kg-phase3/fasta.rsrs.json` and `vcf.rsrs.json` (HG04182,
  `D4j+16311T!`, now `D4`) and `validation/results/hgdp/bam.rsrs.vs-haplogrep3-fasta.json`
  (HGDP01386, `H3am`, now `H`). By provenance only (they name `331e8ff`): every other
  file of `validation/results/` but `a42`, and `tests/truth/simulation/results/`.
  Left for the end verification, on the VM: the 80,000-sample simulation and the depth
  harness on it; every validation set (the phase 3 VCF, the HGDP, NYGC and AADR reads),
  and with them the stored results made again; `scripts/compare_scorer_engines.py`;
  Linux; the slow tier. Not run, as before: CRAM input, the mitoLeaf tree.

- [ ] **A45** A sequence a few variants from the rCRS backs off to R, N or L3, and three `rsrs` calls lose depth to a correctly spelled tract _(challenge of A39's design, 2027-01-02; not worked)_  
  Found when A39 read the 303-315 tract as published
  (`validation/results/a39/moved_calls.tsv` and its README).
  **The near-reference back-off.** Of the 73,165 public complete sequences, 27 on `rcrs`,
  41 on `rsrs` (33 judged by distance and 8 under names mitoLeaf's tree lacks), 26 on
  `rcrs17` and 27 on mitoLeaf went from H2a2a1 or H2a2a to R, N, L3, H24 and the like at
  scores of 0.5 to 0.65, against mitoLeaf's H2a2a1 or H2a2a; on `rsrs` four more go from
  H to H1+16311T!. The spelling is not the cause: the misread `310C` was a private
  variant that held the call. Setting 302-318 to the reference gave the same call before
  A39 for 26 of the 27 on `rcrs`, 40 of 41 on `rsrs` and 25 of 26 on `rcrs17` (the
  challenge's measurement, with its prototype). Of the 2,182 sequences mitoLeaf calls
  H2a2a1, 634 already got another call on `rcrs` before. The cause is A40's (the
  reference's own haplogroup expects nothing, so one known variant outranks it) met by
  the back-off, and many of these records are the filled genomes of A41. Branch
  `a40-reference-rank` (A40, option B) touches the same ground: measure these rows on it.
  **Named cases on `rsrs`, "the published spelling exposes a scorer tie or back-off".**
  At `eeda120` an HSD line of the same sequence in the published spelling already got
  these calls, and Haplogrep 3.3.2 (`phylotree-rsrs@17.0`) and mitoLeaf have the old ones:
  OL505327.1, F2 0.676 to F 0.687, a depth loss (`247d 249G` read `247A 248G 249d`; it has
  4 of F2's mutations and lacks 3, and F's `249d` is now matched);
  PX366965.1, B4'5 0.834 to R 0.815, a depth loss (`308T 310d` read `308d 309d 315.1C`,
  Bandelt 2008's; it has the 9-bp deletion and lacks `16189C`, and `309d` weighs 8.8
  among the private variants);
  MT554219.1, T 0.731 to T2d1b 0.743, deeper than the sequence supports (11 of the
  path's mutations lacking).
  On `rcrs` the three keep their call (F2 0.739, B4'5 0.839, T 0.773). The fourth record
  of the group, JX128061.1 (H5a 0.920 to H5a1a 0.953 on every tree), is a tie that
  Haplogrep 3 calls as eveHap now does.
  **A long insertion cut into pieces, and the score halved** (review of A39's build,
  2027-01-02). MZ459839.1 and MZ460087.1 are the rCRS's sequence with six C inserted
  after 16195 (`16195.1CCCCCC`), which A39 lists `16191.1CCA 16192T 16193.1CCC 16194C
  16195C`; they go from 1.000 high to 0.500 low on all four trees, H2a2a1 before and
  after, which is mitoLeaf's. Two records with the same six C, MZ459569.1 and MZ460460.1,
  were 0.500 low before A39 already: next to the rCRS one weighted variant halves the
  score, which is this task's fault. The spelling's part: an insertion of four or more
  bases that no source publishes can come out in more pieces than it went in (50 of the
  73,165, no call moved); only more than 18 bases inserted are left whole. The review's
  rule (keep an insertion of four or more bases whole unless the new spelling has at
  least two more tokens) restores the two records and moves no call on any tree, and so
  does any number from 3 to 6 (the challenge's table); it was left out of 2.0.0 as a
  constant tuned to two records whose call is right. `tests/test_length_variant_readings.py`
  holds the case as a strict expected failure.
  Not fixed in A39. A fix changes the ranking and moves calls: bring the owner the rule
  first, with A40 and A44.

- [ ] **A46** The truth simulation's FASTA cell has no length variants _(lead, 2027-01-02; not worked)_  
  Small. The 80,000-sample simulation moved 0 calls at `7620cdf` (A38, A39): its FASTA
  cell is 400 rows a tree, all exact on both sides, and none has an insertion or a
  deletion in a length-variant region, so the simulation does not exercise
  `evehap/core/length_variants.py`. Add a cell that does: haplotypes whose motif has a
  length variant in one of the eleven regions (M30a's `513A 523d 524d`, U4a2's `315d`,
  J2a1a1a's `311T 315.1C`, a `309.1C 315.1C` tract), written as FASTA.

- [x] **A44** On `rsrs`, common back-mutated states carry a rare change's weight _(review of A42, 2026-12-31; measured and ruled 2027-01-01)_  
  `evehap/data/phylotree/weights-rsrs.txt` gives 16311C a weight of 8.8 and 182T 10.0,
  though the `rsrs` tree gains those states on 138 and 10 branches: a state the tree
  returns to has the weight of the rare change, not of the recurrent one. eveHap reads the
  file as Haplogrep 3's source does (a site is looked up by its own text, and the `!` is
  dropped when a back mutation removes a site), so Haplogrep 3 gives the same two weights;
  its source was read, not run. The mismatch comes from the file, which
  `docs/design/mitoleaf-weights.md` already says looks renamed from the rCRS tree's (the
  tree writes `16311T!` 142 times and never `16311C!`), and from deviation D6: eveHap
  scores differences from rCRS, so 16311C counts as a site, where Haplogrep 3 scores
  differences from the RSRS, which has C there. One difference from Haplogrep 3 is
  deliberate and tested (A17): a site with no line of its own gets the `!` line's weight
  in eveHap and 0 in Haplogrep 3.
  **Measured by the review (its scratch, not in the repository).** With weights that
  follow the tree's branch counts, the exception of A42 (`EHCAW`) acts on 3 of 5,432 made
  sequences in place of 32. On 1000 Genomes phase 3, FASTA on `rsrs`, such weights move
  21 of 2,534 calls; exact agreement with Haplogrep 3 goes from 2,391 to 2,380 on its
  `rsrs` calls and from 2,061 to 2,073 on its `rcrs` calls. Not measured: the VCF, reads,
  the simulation.
  **For the owner.** Should the `rsrs` weights follow the tree's branch counts? It is a
  results change, and it trades agreement with Haplogrep 3 on `rsrs` for agreement on
  `rcrs`. It does not block A42. If the weights change, the exception of A42 may become
  nearly idle: both people it moves (HGDP01386, HG04182) reach it through such a state.
  **Measured (2027-01-01, `validation/results/a44/README.md`).** Three candidate files,
  each scoring every input. The narrow one (8 lines of Haplogrep's file replaced: a state
  with a plain line of its own that the tree reaches on more branches than it writes the
  poly) moved 20 of 2,534 phase 3 calls from VCF, FASTA and HSD alike, 2 of 828 HGDP, 3
  of 500 NYGC and 1 of 100 AADR read sets, and 29 of the 40,000 simulated `rsrs` samples:
  12 VCF calls to exact (10 of them from wrong) and 17 read calls, all at a nominal 0.1x
  to 2x, where wrong calls went from 73 to 75. The two wider candidates moved one more
  real call and raised nearly every score.
  **Decision (owner, 2027-01-01, R-312): "In, complete input only".** The narrow weights
  go into 2.0.0 for VCF, FASTA, HSD and full-depth reads on `rsrs`; low-coverage reads
  keep today's weights, as ruled for the mitoLeaf weights (A35, R-39: "ship weights only
  for complete, high-coverage input and keep unweighted scoring for low-coverage reads").
  _Done (rsrs-weights, 2027-01-01):_ `evehap/data/phylotree/weights-rsrs-branch-counts.txt`
  (sha256 `4bfe3fc7...`, the measured narrow candidate) is the `rsrs` tree's weights file;
  `scripts/make_rsrs_weights.py` makes it from `tree-rsrs.xml` and Haplogrep's
  `weights-rsrs.txt`, which stays byte-identical to upstream, and a test makes it again.
  The rule of A35 chooses, with its own floor (`WEIGHTS_MIN_READ_DEPTH`, mean read depth
  5): BAM or CRAM reads below it are scored with `weights-rsrs.txt` by a second scorer of
  the same tree, and their row carries `LOW_DEPTH_WEIGHTS` and that file's
  `weights_sha256`; everything else, a VCF of any DP included, is scored with the new
  file (`KulczynskiScorer.low_depth`, `evehap.resources.LOW_DEPTH_WEIGHTS`;
  `docs/design/rsrs-weights.md`). The depth rule's "complete input" (A42: 99% of
  positions, reads at 15x) is not used: the ruling names the mitoLeaf rule. A weights file
  given in Python is used at any depth, `weights-rsrs.txt` included.
  Proved on a Mac, base `3545be0` against the change, every column but the provenance:
  the 2,534 phase 3 sequences as FASTA and as HSD, the golden set (129), the HSD fixture
  (4) and the fixture reads (5), each on `rsrs`, `rcrs` and `rcrs17`: 15,618 rows, 43
  calls moved, all on `rsrs` (FASTA 20, HSD the same 20, golden 2, HSD fixture 1, fixture
  reads 0), every one in `validation/results/a44/moved.tsv`; the lists equal the
  measurement's row for row. 10,412 rows on `rcrs` and `rcrs17`: 0 differ. The 5 fixture
  read rows (1x to 2x) differ from the base in the new warning alone. With
  `EVEHAP_SCORER=python`, and with `--workers 4`: the same bytes. The truth simulation's `rsrs`
  slice (every 20th node of all 100 cells, 2,000 samples), call, label and outcome: 2 VCF
  calls moved, wrong to exact, the 2 of the measurement; 3 more VCF rows medium to high;
  0 of 1,680 read rows differ. Fast tier on the Mac, 9,375 passed, with the default
  engines and again with the Python scorer and the reference FASTA and VCF readers; ruff
  and black clean; mypy reports the 4 errors it reports at `3545be0` (`no-any-return`,
  in three test files), none in a file of the package.
  Tests that changed, each because the `rsrs` tree type now names another file: the
  Haplogrep-file tests of `tests/test_core/test_derived_weights.py` and the candidate
  rules' H3am case of `tests/test_truth/test_depth_rules.py` read `weights-rsrs.txt` by
  name (with the new weights H with 182T is H under every candidate: 182T weighs 6.1 and
  H scores best); the golden set's `rsrs` floor is 82 (HG03640 now agrees with Haplogrep
  3; HG02419, HG01515 and HG00844 are rows of the new deviation D17).
  _After the review (rsrs-weights, 2027-01-02):_ no scoring code changed. The proof above
  ran the fast tier only; CI's whole-suite job also runs the tests marked slow, and 8 of
  them failed at `7188550` on stale expectations. Fixed: `tests/test_tree_type_rcrs17.py`,
  `tests/test_provenance.py` and `tests/test_equivalence_api.py` name the `rsrs` tree's
  own weights file by its literal name; `tests/fixtures/scoring_golden.json` was recorded
  again from a clean copy of `7188550` (2 of 10 rows differ: HG00543's `rsrs` score 0.869
  to 0.870 with its alternatives' scores, and ERR1341839's `rsrs` row gains
  `LOW_DEPTH_WEIGHTS`; `tests/fixtures/README.md` has the new size and sha256).
  The exception of A42 had lost its tests: with the new weights the patterns of HGDP01386
  and HG04182 make H and D4 score best, so they passed with `_outnumbered_below` returning
  False. Now `tests/test_core/test_backoff_complete_input.py` runs both patterns with
  `weights-rsrs.txt` given as well, and pins the exception on the shipped weights with
  H2a5b1 without H2a5b's 8843C (H2a5, as Haplogrep 3 calls it); the control test of
  `tests/test_truth/test_depth_rules.py` uses Haplogrep's file on both sides. With the
  exception switched off, 8 of these fail (6 and 2); seen, and restored.
  `tests/truth/simulation/tally.py` `data_checksums` now records both `rsrs` weights
  files in a result's header (`tests/test_truth/test_simulation_checksums.py`); it named
  `weights-rsrs.txt` alone. Text: `DEVIATIONS.md` D1 (2 golden `rsrs` rows), D4 (the
  exception's two people are moved by the weights now) and D17 (three rows), and HG00844
  in `explained.tsv`. The sparse-VCF numbers of the review's challenger are in
  `docs/design/rsrs-weights.md` as a known limit.
  **Decision (owner, 2027-01-02, R-315): "Leave as built".** Every VCF on `rsrs` is
  scored with the new weights whatever depth it states; there is no gate for VCFs. The
  challenger's 3,600 made sparse VCFs (base calls of 0.5x to 2x reads): with a callable
  BED 7 calls moved and wrong calls went from 50 to 54; without one 70 moved, 597 to 607.
  It is recorded as a known limit in the design, `docs/method.md` and
  `docs/thresholds.md`. The whole suite was not run on the laptop: only
  the files touched and their neighbours, slow tests included (668 passed).
  In the measurement, with the new weights the exception of A42 (`EHCAW`) acted on 8 of
  5,432 made sequences in place of 32 and on none of the 2,534 real calls (HG04182 is D4
  outright); it is nearly idle on complete input and was left as it is.
  _On the VM, with the floor (rsrs-weights, 2027-01-02):_ base `3545be0` against
  `940b52f`, two builds, `rsrs`, 48 minutes on 44 cores
  (`validation/results/a44/README.md`, lists in `validation/results/a44/vm/`). Moved: 20
  of 2,534 from the phase 3 VCF and the same 20 from FASTA, 2 of 828 HGDP (HGDP00601,
  HGDP00688), 3 of 500 NYGC (HG02031, HG02419, NA07051), 0 of 100 AADR with or without
  the damage filter, and 12 of the 40,000 simulated samples, all VCF and all to the exact
  node (exact 27,243 to 27,255, ancestor 11,295 to 11,293, NA 1,378, wrong 84 to 74,
  wrong and high 7). Rows gaining `LOW_DEPTH_WEIGHTS`: AADR 27 of 100, 28 of 74 and 1 of
  26; each is below 5x and differs from the base in the warning alone. All as predicted
  but two. I1723 (AADR) was predicted to move and does not: the prediction took AADR's
  listed 21x, and the BAM read has a mean depth of 2.74, so the floor holds it; the
  prediction was wrong, not the code. And one simulated read row differs in its label
  alone (`d_e2_5x_50`, X2d2, depth 5.08, scored with the new file: 0.901 to 0.892, high
  to medium, the same exact call). Concordance with Haplogrep 3's stored calls: VCF 1,430
  to 1,434 on `rsrs`; FASTA 2,394 to 2,383; HGDP 761 to 761; NYGC 467 to 465; AADR
  unchanged. Not done: the stored `rsrs` results of `validation/results/` and
  `tests/truth/simulation/results/` made again; Haplogrep 3 itself with the new file;
  CRAM input beyond the fixture.
  _Rebased onto `empop-notation` (rsrs-weights, 2027-01-02):_ onto `eeda120` (B21, B23),
  no conflict. `load_run` had grown past 50 lines with both branches' lines, so the tuple
  of recorded options moved to `_recorded_options`; the rows are the same bytes. Proved on
  a Mac, base `eeda120` against the rebased head, every column but the provenance, the
  2,534 phase 3 sequences as FASTA and as HSD: on `rsrs` the same 20 calls move from each,
  with the calls, scores and labels of `validation/results/a44/moved.tsv`, and 1,402 rows
  differ (1,396 in score, 51 in label, 21 in `warnings` and `call_status`, where
  `BACKED_OFF` goes from 42 rows to 31), as before the rebase; on `rcrs` and `rcrs17`, 0
  of 10,136 rows differ. The HSD file again with `--notation empop` and with `--notation
  phylotree` on `rsrs`: the same 20 move under each; on `rcrs`, 0 rows differ. The HSD
  warnings are the same on both sides in every run (`HSD_UNALIGNED_INDEL` 1 row;
  `AMBIGUOUS_BASE` 512 rows under `empop`), and so is what is printed to stderr. A made
  HSD file of 600 of those lines, each with one token rewritten (a lower-case base, a
  second base at the position, `D`, `d`): `HSD_LOWER_CASE`, `HSD_TWO_BASES` and
  `HSD_CAPITAL_D` on 150 rows each on both sides, under the default and both notations;
  2 calls move on `rsrs`, 0 rows differ on `rcrs`. `tests/test_planted_faults.py` and the
  test files either branch touched, slow tests included: 3,768 passed, 1 skipped, 108
  expected failures (B23's). The fast tier and the whole suite were not run on the Mac.

- [x] **A43** An ambiguous symbol in a mitoLeaf motif is read as "nothing here", not "either state" _(owner, 2026-12-30, R-162; found reading the papers against the loader; lead's helper reproduced on `depth-rule` 331e8ff)_  
  **Owner's ruling (2027-01-02, R-318): "Dür 2022's rule (Recommended)".** The state a
  symbol contains that is not the reference's supports the node; a sample showing the
  reference base the symbol also contains is no answer; a state outside the symbol does
  not count for the node; the derived weights table is unchanged. Considered and not
  chosen: counting a symbol with its firm state in the derived weights (`16093Y` as one
  more branch of `16093C`). Known limits that stand, left unscored: the 9 lower-case
  insertions of the pinned tree, the 15 IUPAC polys of the bundled `rcrs` XML tree
  (`rsrs` and `rcrs17` have none), and `N` (none in the pinned tree).
  As raised: for 2.0.0 final; design first, and the owner's rule before building, since it
  moves calls and changes the derived mitoLeaf weights (A35). In EMPOP's notation, which
  mitoLEAF uses, an ambiguous motif symbol (`16093Y`, `16114R`, `16182M`, lower-case
  `315.1c`) replaces the motif's state at that position, and a sample with any state the
  symbol contains costs nothing there (Dür et al. 2021 section 3.2; Dür et al. 2022
  sections 2.1 and 3.2: the cost is the minimum over the symbols it contains; Huber et al.
  2025 p. 4). eveHap leaves the earlier state in force and credits neither state
  (`core/expected.py`, "unscored notations change nothing"). The tree has 457 upper-case
  IUPAC polys and 12 lower-case ones. Reproduced with `--tree-type mitoleaf`:
  - Nine haplogroups whose branch is one such symbol can never be called: `H10+(16093)`,
    `A2+(64)` (34 children), `H2a2+(16235)`, `H8+(114)`, `K1b1+(16093)`, `D4j+(16286)`,
    `E1a2+(16261)`, `M7b1a1+(16192)`, `U6a+16189+(103)`. H10 with 16093C is `H10 0.98
    high`, extra `16093C`; the `rcrs` tree, where Haplogrep's file writes `16093C`, gives
    `H10+(16093)`. The call is the parent, not another lineage.
  - 35 symbols follow a definite non-reference state on the path. Of 67 samples built from
    the motif with the other allowed state, 52 report a path conflict and a lower score,
    and one call moves: L1b1a4 with 16114G is `L1b1a 0.994 high` (branch `8790A 16114R`).
  - Dür 2021's two control-region examples (section 2.4.1; motifs cut to 16024-576, not
    the GenBank records) are called `P+16176` and `F1a`, both `low`, where the paper has
    each tied with another branch and so their common ancestor.
  - `16181C` is listed as private though 6,396 of 6,409 motifs carry `16181M`.
  **Oracle:** replaying the tree's branch tokens with "a symbol replaces the state"
  reproduces `mitoleaf_motifs.json` for 6,409 of 6,409 nodes. Dür 2022's Table S2 (6,380
  revised motifs; `~/projects/haplotyping-papers/`, not for a repository) is a second,
  independent statement of the motifs for the 5,431 names it shares with mitoLeaf.
  **To settle:** whether a sample's non-reference state at an ambiguous position counts as
  explained (not private); what a one-symbol branch needs to be called; the same reading
  for the 15 IUPAC polys of the bundled `rcrs` XML (DEVIATIONS D7), where Haplogrep's file
  has already turned most of the paper's symbols into firm states; the derived weights;
  and the loader refusing a lower-case IUPAC letter beyond `acgt` (`123d` reads as a
  deletion today; none is in the pinned tree). List every call that moves on the mitoLeaf
  truth sequences (A9), the golden set and the 3,000 GenBank records.
  _Done (a43-motif-ambiguity, 2027-01-02):_ built to R-318, with the design written first
  (`docs/design/motif-ambiguity.md`). The rule: a symbol replaces the state at its position, and the
  node scores as the best of the readings with each state the symbol contains (Dür 2022's
  minimal LLR). A state of the symbol that is not the rCRS's is carried, found, and not
  private; the rCRS's base (or a state outside a symbol that contains it) is no answer, so
  a one-symbol node ties its parent to the bit and the parent is called; where the symbol
  does not contain the rCRS's base (3 polys) any other state is against it. 460 of the 469
  polys are read so; the 9 lower-case insertions stay unscored. The compiled scorer is not
  changed: an either state is one more informative state and only the sample's answer
  differs. The derived weights table is not changed (same sha256).
  Settled as built: a non-reference state at an ambiguous position is explained, not
  private; a one-symbol branch needs the added state observed; an either state recurs as
  often as its symbol and the state it adds are written together, so the hotspot cap
  applies to a one-symbol twig. Not chosen (R-318): counting a symbol with its firm state
  in the derived weights (A35). **Left open:** the lower-case insertions; the 15 IUPAC polys
  of the bundled XML trees (D7; 0 rows move there); refusing a lower-case letter beyond
  `acgt`; `N` (unscored). H2a2a1 keeps the top node's four symbols and is still scored as
  the node that expects nothing.
  Oracle test: every node's either states are its motif's ambiguous symbols in mitoLEAF's
  own table, 6,409 of 6,409; each of the nine one-symbol nodes is called from its parent's
  motif plus the added state, and the parent without it.
  Moved, base `3545be0`, on a laptop (`validation/results/a43/`): phase 3, 2,534 complete
  sequences, FASTA and HSD alike: 27 calls, all judged better from the tree (24 to a
  one-symbol child, 2 to `L1b1a4`, 1 to `HV13a`), 25 of them the `rcrs` tree's call
  already; 21 go `high` to `medium` under the hotspot cap, as on `rcrs`. Golden set: 1.
  `rcrs`, `rsrs`, `rcrs17`: 0 rows, same bytes. Both scorers the same bytes; workers 1 and
  4 the same bytes. About 0.45 s more CPU for 2,534 samples (4% of the HSD run, under 2%
  of the FASTA run). **Not yet run:** the truth simulation, the 3,000 GenBank records,
  VCF and read input, the fast tier and the whole suite (the VM).
  _After the review (a43-motif-ambiguity, 2027-01-02):_ the build's review and its
  challenge ("change first"; 2 findings held, 3 corrected, 1 added) asked for six changes,
  all made, each change of behaviour with a test seen to fail first. (1) A state that fits both a node and its
  parent is no answer on the branch between them, whichever writes the symbol: D4h1's
  motif with 11092G and without 13708A was `D4h1b` 0.993 high and is `D4h1` 0.899 medium
  again; likewise F1f to F1f1, where the parent has the symbol. (2) A state outside a
  symbol that contains the rCRS's base is a difference from the node: the root with 33
  transitions and 16181G is `ROOT_TOO_DISTANT` again. (3) A change between a symbol and a
  state it contains confirms no root: the bundled RSRS is `mt-MRCA` 1.000 high again (the
  build gave 0.899 medium, `ROOT_PARTLY_SHOWN`). (4) The guard against one damaged read
  calling a one-symbol node has a test. (5) `core/scorer.py` and `core/backoff.py` are
  under 800 lines and `state_table` under 50, by a refactor commit of its own, 0 rows
  differ. (6) The 17 GenBank moves are listed, all better, KU686495.1 explained. An added
  state written beside another in an HSD line (B23's `other_states`) is carried.
  Rebased onto `0ca4c01`. On a Linux machine, base `0ca4c01` against `f2e2cdc`: phase 3
  HSD on `rcrs`, `rsrs`, `rcrs17`, each scorer, 0 rows differ, the same bytes; on
  `mitoleaf` the same 27 calls, FASTA and HSD, each scorer the same bytes; GenBank 17 of
  3,000; golden set 1 of 129. The three rules move no call, score or quality in those
  sets (45 and 41 rows differ, in the observed and supporting counts only).
  Rebased again onto `5118a81` (tests, documents and CI only below it; the package's
  diff is the same bytes, `f2e2cdc` is now `6b80f9b`), the comparisons not repeated.
  **Not yet run:** the truth simulation, VCF and read input, the fast tier, the whole
  suite, the Mac fast tier, and the time on a quiet machine.
  _After the review of the fixes (a43-motif-ambiguity, 2027-01-02):_ one line. On a branch
  the rCRS's base is not a state that decides between a node and its parent: an HSD line
  with `13485A 13485G` on L1c2a3's motif and half of L1c2a3a's branch was `L1c2a3a` 0.990
  high, and is `L1c2a3` 0.899 medium as with 13485G alone (B23's R-286: the rCRS's base
  beside another token counts for nothing). Tests seen failing first: the made tree, that
  sample, the two branches where a right call was lifted to high, and all 30 such branches
  with none, half and all of the branch shown; and one for a deletion written beside the
  rCRS's base outside a symbol, which fails on the old line of `differences_from`.
  `c7e03d8` against the line on a Linux machine, each scorer: phase 3 HSD, FASTA and the
  golden set on four trees, GenBank on `rcrs` and `mitoleaf`, a VCF of 300 phase 3 rows
  and three fixture read files with and without `--damage-filter`: 56 pairs, 0 rows
  differ, the same bytes. Recorded as known limits: the rCRS's base alone at those 30
  branches errs towards the parent; the rCRS with 16181C is `H2a2a1` 0.833 medium on
  mitoLeaf, where it was 1.000 high. Time, from the review: about 3% on mitoLeaf HSD, none
  separable from noise on `rcrs`. **Not yet run:** the truth simulation, real VCFs and
  read sets, the fast tier, the whole suite and the Mac fast tier.

## B. Crashes, silent failures and input handling

- [x] **B1** The installed package loses its reference and gives different, wrong BAM calls _(all five; reviewer-verified; lead reproduced)_  
  `bam.py:21-39, 427-451`, also `reference.py:19-24`, `classifier.py:44-51`: the fallback reads repo-root
  `data/`, absent from the wheel and the bioconda package, then silently uses an empty reference. Same
  files: wheel `J1c2 -> L3 0.9403 high`, checkout `J1c2`; 84 of 300 calls differ, all "high" (PD). Any
  package that drops a top-level `data/` into site-packages changes the reference. **This is the released
  0.1.1.** Fix: `importlib.resources` only; match the reference by length, not name; raise when there is no
  reference; CI installs the wheel and runs a truth test (K3).
  _Progress (ticks15, 2026-12-07):_ the reference is read from inside the package and a missing one raises, and the rCRS index ships (forward-ported from hotfix-0.1.2: e04d8a5, 3d6a515);
  `release.yml` classifies a FASTA and a BAM from the built wheel with its data read-only. Left: the CI truth
  test on the installed wheel (K3); `weights.py` still falls back to a repo-root `data/` and returns `{}` for
  a missing file (A17).
  _Progress (errs19, 2026-12-07):_ rechecked: no reader but `weights.py` looks outside the package (`inputs`,
  `cli`, `bam`, `roots`, `notice` read `evehap/data/` beside their module); the BAM contig is matched by
  length and M5, not name (B16, and B9 for a contig of another name). Left: K3 (1.x) and the `weights.py`
  fallback, removed on wrong18.
  _Progress (a-wrong18, 2026-12-07):_ the `weights.py` fallback is gone and a missing weights file raises (A17).
  Left: K3.
  _Progress (b-tests, 2026-12-09):_ done with K3 (7182e5f): CI's `installed` job and release.yml test the installed,
  read-only wheel from outside the checkout, a BAM and a FASTA called J1c2 on the installed reference's sha256.
- [x] **B2** A read-only install cannot run _(SR, PD; reviewer-verified)_  
  `pyproject.toml:61-66`: `rCRS.fasta.fai` is not packaged; pysam writes it into site-packages on first
  use, and fails with "Permission denied" in a container or shared environment. Fix: read the 16.5 kb
  reference in plain Python, or ship the index.
  _Progress (a-py310):_ forward-ported from hotfix-0.1.2 (2058376): `data/reference/*.fai` is package
  data, with a test that every file under `evehap/data` matches a pattern. A wheel built from this branch
  classifies a FASTA and a BAM with its data directory read-only, from outside the source tree.
- [x] **B3** Multi-sample VCF, HSD and FASTA: only the first sample is classified _(SR, PD, PG, AI; reviewer-verified; lead reproduced)_  
  `vcf.py:115-116`, `hsd.py:144-180`, `fasta.py:411-417`: one row, exit 0, no warning. `--sample-id` is
  ignored for HSD and FASTA; an unknown id on HSD returns the first sample. Duplicate ids overwrite.
  Fix: classify every sample by default; `--sample-id` filters in all three; error on unknown or duplicate.
  _Progress (b-inputs, 2026-12-03):_ every sample of a VCF, HSD or FASTA is its own row, in file order,
  with its own id, in every output format (`InputAdapter.extract_profiles`, `adapters/samples.py`).
  `--sample-id` picks one sample in all three; an id the file lacks fails the file, naming the file and
  the id. A sample whose line cannot be read, or whose id is repeated in the file (HSD, FASTA; htslib
  refuses a VCF with repeated ids), is not classified: stderr names the file, the sample and why, and the
  other samples are classified. HSD and FASTA are read one sample at a time; a VCF is read
  `SAMPLES_PER_PASS` (64) samples per pass over its records. A failed sample has a row since B6.
  _Note 2026-12-04 (b-inputs-fix, review-n):_ a sample raising anything but ValueError ended its file
  (later samples lost); every sample is now read and classified in its own catch (80b8b0f), and a
  non-ValueError is reported as "unexpected error <Type>" (a bug, exit 1). `--sample-id` with a
  BAM/CRAM or microarray input is a usage error (d9f7841). HSD `#` lines are comments (2701ceb).
  _Note 2026-12-04 (b-inputs-fix, item 7):_ every row names its input file as given on the command
  line: TSV's first column `input`, JSON `input`, text `Input:`. A file that cannot be read has an
  empty `sample_id` (JSON null), not its path. Pinned: a repeated id fails every row with it.
  _Progress (ticks15, 2026-12-07):_ done. Every sample of a multi-sample VCF, HSD or FASTA is classified (c5494c4); one failing sample
  does not stop the rest (d58ad17); `--sample-id` filters all three and an unknown id fails the file; a repeated
  id fails its rows; `--sample-id` with BAM, CRAM or array input is a usage error (32c0da8); every row names
  its input file (5955125).
- [x] **B4** FASTA: fragments, rotated and reverse-complemented sequences _(PD, PG, AI; reviewer-verified; lead reproduced)_  
  `fasta.py:119-201, 246-248`: global alignment records gaps as covered deletions, so a first-8,000-bp
  fragment prints coverage 0.9999 and a specific call; a 12-bp sequence and a protein get `H27e`; a rotated
  genome gets `H2a2a1g`; a reverse complement fails with a Biopython internal error. IUPAC `R` is read as
  `A`. Fix: semi-global alignment, unaligned ends uncovered, try reverse complement and rotation, treat
  ambiguity codes as missing.
  _Note 2026-12-04 (b-inputs-fix, 46c5b74):_ a record more than 50 bp shorter than rCRS is aligned
  semi-globally and only the positions it aligns to are observed (LOW_COVERAGE etc. then apply); a
  reverse complement is read turned (REVERSE_COMPLEMENTED) and a record running past 16569 is read
  around the origin (ROTATED), placed by 20-mer anchors; the aligner overflow is gone; a file of
  records all under half the genome gets one stderr warning that they look like fragments. Remains:
  the 12-bp sequence and a protein are still classified (fewer than 10 anchors: read as given);
  IUPAC codes still split; a heavily masked reverse complement is not turned.
  _Progress (ticks15, 2026-12-07):_ done. The four items that remained are done: a 12-bp sequence and a protein give `NA` with `NO_DATA`
  (0f00b19, 98d6a00); an IUPAC code is unobserved, not one base (0147097, and AMBIGUOUS_BASE since 5641095); a
  70%-masked reverse complement is turned (`REVERSE_COMPLEMENTED`, checked on the rCRS) and called H2a2a at
  0.30 coverage; a record too long to judge is refused whatever its Ns (cac9d82, 64fa01b, c184a00). Fragments,
  rotation and reverse complement came with f29493e and 66c8d09.
- [x] **B5** An unrelated or oversized FASTA uses gigabytes _(SR; reviewer-verified)_  
  `fasta.py:119-201`: 200 kb of random sequence reached 7.15 GB before being killed. Fix: reject lengths
  outside a plausible window before aligning; cap the alignment.
  _Progress (ticks15, 2026-12-07):_ an unrelated or oversized record is refused before any alignment (98d6a00, c184a00, cac9d82): 200 kb of
  random sequence is refused in 0.3 s. Left: the alignment itself is uncapped. A 3-genome record (about 50 kb)
  of rCRS with a base changed every 50 positions took 5 s and 1.7 GB; this is F1.
  _Progress (errs19, 2026-12-07):_ (bba925c) a record is read with at most `MAX_RECORD_BASES` (10,000,000) bases
  kept (`fasta.py`); past it its bases are dropped as they are read and the record fails with "more than
  10,000,000 bases; an mtDNA genome has 16,569 ... not read", the other records read
  (`test_fasta_record_size.py`). A nuclear chromosome or genome FASTA no longer fills memory before it is
  refused. Left: the alignment itself is uncapped (F1, 1.x).
  _Progress (b-fasta, 2026-12-09):_ the alignment is capped: `fasta_alignment.MAX_ALIGNED_CELLS` (300,000,000, about
  850 MB) for any one piece (F1 cuts it in pieces between anchors), checked before any piece is aligned. A record over
  it fails with the piece's size and the cap; the half-masked genome with 10 kb of N on each side (605 million cells,
  2 GB) is refused in under a second with parasail. The longest record that cannot be cut, a genome masked base by base,
  needs at most 276 million. The 3-genome record of the note above is cut and takes 0.14 s and 72 MB.
  _Review fix (b-fasta):_ the cap refused a record 1.1-work read: a genome masked base by base with 1 kb of N at each
  end (18,569 bp, 307,669,761 cells). `_profile` now strips the end Ns of any record whose whole alignment would be over
  the cap (it did past `MAX_UNANCHORED_LENGTH` only), so padded masked genomes are read; a masked genome given twice
  (549 million cells) is refused. The message says whether the record had no cut or which piece was too large.
  _Review fixes (errs19, 2026-12-07):_ (3423940) a FASTA is read in pieces of at most 64 KiB (`READ_CHUNK`),
  so a record on one unwrapped line is never held whole: a single 20 Mb line peaks under 16 MB (it took 40 MB)
  and is refused; a header longer than a piece is one header.
- [x] **B6** Exit codes do not separate success from failure _(SR, PD, AI; reviewer-verified)_  
  `cli.py:355-357, 376-383, 460-461`: partial failure exits 0 with no row for the failed input; `info` on
  an unreadable file exits 0; a garbage HSD and an empty tree give `unknown`, exit 0; per-file reasons
  vanish under `-q`. Fix: documented codes (0, 1 any input failed, 2 usage, 3 reference data, 130), a row
  with `status` for every input, typed exceptions caught only in the CLI.
  _Progress:_ an HSD range that cannot be read is a per-file error naming the range (7ac5794); a run in
  which another file succeeds still exits 0, which is this task's.
  _Progress (b-inputs, 2026-12-03):_ `classify` exits 0 when every input and sample is classified (`NA`
  included), 1 when any is not, 2 on usage errors (click), 3 when the tree or reference is missing,
  unreadable or (a tree) has no haplogroups, 130 on Ctrl-C (`evehap/exit_codes.py`; listed in `classify
  --help`). Every input and sample has a row: new last fields `status` (`ok`/`error`) and `error` (why,
  naming the file) in TSV and JSON; a failed row has no other field filled (JSON null); text prints
  `Status: error` and `Error:`. A file that cannot be read at all gets one row whose sample id is its path.
  Rows are written before exit 1. `info` on an unreadable file exits 1. An HSD line with no tab (garbage)
  is a failed row, not a sample named after the line. Reasons stay on stderr under `-q`. Remains: typed
  exceptions caught only in the CLI (the broad `except` in `classify_file` and `info` stays; B10).
  _Note 2026-12-04 (b-inputs-fix):_ Ctrl-C writes the rows finished (stdout or `-o`, valid in
  every format), says how many inputs were not finished, exits 130 (630fe0a); failed JSON rows have
  `warnings: []`, every TSV field is one line (2701ceb). Remains: Ctrl-C while the tree loads is
  click's "Aborted!", exit 1.
  _Note 2026-12-04 (b-inputs-fix, item 7):_ the whole-file failure row moved its path from
  `sample_id` to the new `input` column; a tree that loads with only the "root cannot be verified"
  warning exits 0 when its inputs are classified (pinned by a test).
  _Progress (errs19, 2026-12-07):_ done. Ctrl-C while the tree loads already wrote no rows, said
  "Interrupted while reading the tree" and exited 130 (`test_interrupt.py`); the CHANGELOG line saying it
  exits 1 is corrected. Typed exceptions: the CLI's tree and `info` catches take only the errors a bad file
  raises (4616ef9, B10); an exception no command handles is one line and exit 1 (`evehap --debug` for
  the traceback, B12). The per-file and per-sample boundaries stay (B3).
  _Review fixes (errs19, 2026-12-07):_ (8b65f13) Ctrl-C in `info` and `damage` says "Interrupted" and exits
  130, as `classify` and `download` do (it was click's "Aborted!", exit 1).
- [x] **B7** Output-path errors give a traceback after the work is done _(SR, PD; reviewer-verified)_  
  `cli.py:387-389`: a missing directory or a directory as `-o` raises after classification; existing files
  are replaced without notice; the write is not atomic and has no trailing newline. Fix: validate first,
  write to a temp file and `os.replace`.
  _Note 2026-12-03 (a-fix-km):_ B18 duplicates this task (missing directory, `-o` a directory); both are
  kept. A directory that is not writable, or an existing file that is not, is now refused when `-o` is
  parsed too (exit 2, review-m). Still open here: replacing a file without notice, atomic write, newline.
  _Progress (errs19, 2026-12-07):_ done (4c87118; the newline came with B18). `-o` is written to a
  temporary file beside the target and moved over it (`os.replace`): a failed write or Ctrl-C leaves the
  old file whole and no temporary. A replaced file keeps its permissions and a symlink stays; a path that is
  not a regular file (`/dev/null`) is written in place. Replacing a file prints "Replaced the existing file
  <path>" (not under `-q`). The directory must be writable for any regular file now (a writable file in a
  read-only directory is a usage error before any work).
  _Review fixes (errs19, 2026-12-07):_ (9f303a5) the temporary file is flushed and `fsync`ed before
  `os.replace`.
- [x] **B8** Format detection is by extension only _(PD, AI; reviewer-verified)_  
  `cli.py:128-151`: `.bcf`, `.fas`, `.fasta.gz`, `.vcf.bgz`, `.sam` are unknown; every `.txt`/`.csv` is a
  microarray; `--format bogus` is accepted. Fix: sniff content; `click.Choice`.
  _Progress (errs19, 2026-12-07):_ done (8f4093a). `evehap/formats.py`: a specific extension is taken
  at its word (`.fas`, `.fsa` added; `.bcf`, `.vcf.bgz`, `.fasta.gz` came earlier); `.txt`, `.csv` and any
  other name are read: VCF header, `>`, SAM header, a consumer array, an HSD line (id, tab, range), a BAM,
  CRAM or BCF by its magic, a gzipped VCF or FASTA. Anything else is `unknown` (a `.txt` that is not an
  array is no longer read as one). A SAM file is refused with how to make an indexed BAM. `--format` is a
  `click.Choice` (`test_format_detection.py`).
  _Review fixes (errs19, 2026-12-07):_ (29d3386) an array export whose column header (`rsid chromosome
  position genotype`) is not a comment was read as HSD, each SNP row a sample. The array check skips one
  `rsid` header line, and HSD needs more than half its sample lines (a header aside) to have a range and
  polymorphisms of which more than half parse.
  _Final review fixes (errs19, 2026-12-07):_ (97d0907) the HSD check reads a range with `parse_range`
  (segments split on `;`, `,` or spaces, as the reader does) and splits a polymorphism column on spaces
  (`73G 263G 315.1C`).
- [x] **B9** Contig naming differs between adapters _(PG; reviewer-verified)_  
  `vcf.py:19`, `bam.py:18`, `damage.py:272`: three lists; `damage` rejects `NC_012920.1`. Fix: one resolver
  (names plus "the only contig of length 16,569") that raises when nothing matches.
  _Progress (errs19, 2026-12-07):_ done (d636467). `adapters/contigs.py` holds the one list (`chrM`, `MT`,
  `chrMT`, `M`, `NC_012920.1`, `NC_012920`, `rCRS`) and `mtdna_candidates`: a known name, or else the only
  contig of 16,569 bp whatever its name (two of that length cannot be told apart). BAM, CRAM, `damage` (through
  `alignments.find_*_contig`) and the VCF header use it. No match refuses the file, naming it ("no mtDNA
  contig"); a VCF whose header declares no mtDNA contig still has its records matched by name first. The
  test VCF writer gives a contig that is not mtDNA a nuclear length (`test_contig_names.py`).
  _Review fixes (errs19, 2026-12-07):_ (4386bad) the length fallback let a contig named RSRS (same length,
  other bases at about 52 positions) be read as rCRS: `RSRS 3594 T>C` gave H2a2a1. A contig named RSRS (any
  case) is refused when no rCRS contig is there (`refuse_rsrs`); the length fallback is for BAM/CRAM only
  (checked by M5 when present), a VCF contig needs a known name; a VCF record whose REF differs from rCRS
  (A/C/G/T only; N and codes not compared) refuses the file (`test_rsrs_contig.py`).
  _Final review fixes (errs19, 2026-12-07):_ (0a80106) a contig name is matched in any case (`chrm`, `mt`)
  and a name holding NC_012920 (`gi|251831106|ref|NC_012920.1|`) is the mtDNA, in a header and on undeclared
  VCF records; RSRS refusal unchanged. (96c891d) the REF refusal names the first mismatching record, counts
  them, and suggests lifting hg19/Yoruba chrM calls over to rCRS; one mismatch still refuses.
- [x] **B10** Errors are swallowed at every layer _(AI, PD, SR; reviewer-verified by reading)_  
  Broad `except` at `cli.py:316, 328, 376, 460, 504, 712`, `bam.py:178, 447`, `vcf.py:235`,
  `microarray.py:103`, `damage.py:294, 341`, `phylotree.py:292, 396`, `hsd.py:262`. A2, A8, A14 and B1 are
  instances. Fix: a small exception hierarchy; count and report anything skipped on purpose.
  _Progress (errs19, 2026-12-07):_ (4616ef9) `evehap/errors.py`: `EveHapError` and `InputError` (a ValueError, so the
  per-file and per-sample catches still read it as a bad input); the contig refusal and the SAM refusal raise
  it. `classify`'s tree load catches `TREE_INFO_ERRORS` and `info` catches `FILE_ERRORS`, not `Exception`: a
  bug there is an unexpected error (exit 1, `--debug` for the traceback), not "a bad tree" (exit 3) or "a bad
  file". The broad catches left are the per-file and per-sample boundaries of B3, which report anything but a
  bad input as "unexpected error <Type>". Array rows on the mtDNA chromosome with a position that is not a
  number or outside 1-16569 were dropped silently: now counted, `ARRAY_SKIPPED_ROWS` and a stderr note with
  the count (`test_error_types.py`, `test_microarray_skipped_rows.py`). The other narrow catches were read:
  each records what it skipped (HSD_SKIPPED_POLYS, VCF filtered and out-of-range counts) or falls back to
  data it then reads anyway (BAM coverage estimate, `--reference` already checked by the CLI).
  _Progress (errs19, 2026-12-07, follow-up):_ (e57647a) every refusal in `evehap/adapters` (46: alignments, bam,
  fasta, fasta_placement, hsd, microarray, samples, vcf) and `inputs.py`/`cli.py info` raises `InputError`;
  `INPUT_ERRORS` is `(InputError, UnicodeDecodeError)` and `FILE_ERRORS` `(OSError, InputError)`, and the
  HSD poly and contig-refusal catches take `InputError`. A plain ValueError from inside reading or
  classifying is now "unexpected error ValueError" (exit 1), an `InputError` a bad input
  (`test_error_types.py`; `test_sample_failures.py` now breaks a reader with `InputError`). Kept as
  ValueError on purpose: argument checks (`BAMAdapter` `min_depth`/`min_major_fraction`, `check_method`,
  `library`), broken invariants (`AlleleObservation`, insertions, `region_alleles` columns, "Failed to align",
  "Reference path not set", `reported`), and catches of pysam's own ValueError (`PYSAM_READ_ERRORS`,
  `REFERENCE_ERRORS`, the VCF record catches). Left, in files skipped because another branch edits them:
  `core/damage.py` refusals ("No mtDNA contig in ...") and so `FIT_ERRORS` and `evehap damage`'s catch
  still take ValueError; the tree loaders (`core/mitoleaf_json.py`, and `core/phylotree.py`,
  `core/expected.py`, `core/hotspots.py`, `core/names.py`, `core/roots.py` that it reaches) raise
  ValueError, so `TREE_INFO_ERRORS` still takes ValueError. B10 is done apart from those.
  _Progress (trees23, 2026-12-07):_ (7dbb470) `TreeError` (an `InputError`): the tree loaders (`phylotree`, `mitoleaf_json`,
  `names`, `roots`, `expected`, `polys`) and `core/damage.py` (via `no_mtdna_contig`, and `require_measured`) raise it
  or `InputError` for a bad file. `TREE_INFO_ERRORS`, `FIT_ERRORS` and `evehap damage`'s catch take those, not
  ValueError: a ValueError is now an unexpected error (exit 1). Kept ValueError: `make_polarity` lengths, hotspot
  polys, `check_library`, the bundled FASTA. Done.
- [x] **B11** BAM sample id comes from the file name _(PD, AI; reviewer-verified)_  
  `bam.py:116-121`: `@RG SM` is ignored. Fix: use `SM`, fall back to the stem.
  _Progress (errs19, 2026-12-07):_ done (460a909). A BAM or CRAM whose read groups name one sample
  (`SM`, on one or several groups) is that sample; with no `SM`, or several samples pooled in one file,
  the file name without its suffix is used, as before (`test_bam_sample_id.py`).
  _Review fixes (errs19, 2026-12-07):_ (b3d46d0) a placeholder SM (`PLACEHOLDER_SAMPLE_NAMES`: empty,
  `sample`, `SM`, `unknown`, `NA`, any case) is not a name, so such BAMs are named after the file; read groups
  naming several samples keep the file name and add `POOLED_SAMPLES`.
- [x] **B12** Raw library errors and no debug switch _(SR; reviewer-verified)_  
  htslib messages reach stderr under `-q`; a list-valued JSON tree gives `'list' object has no attribute
  'get'`; a deep JSON hits the recursion limit; `--top-n -5` is accepted. Fix: validate, translate, add
  `--debug`.
  _Progress (errs19, 2026-12-07):_ done (34d9e71). Rechecked: htslib is silenced while files are read
  (`htslib_quiet.py`), a list-valued JSON tree and a deeply nested one are one-line errors (exit 3), and
  `--top-n` is `IntRange(min=1)`; these came earlier. New: `evehap --debug` (`evehap/debug.py`) prints the
  traceback of every caught error (`describe_error`, the file, tree, reference, `info` and `damage`
  catches) and lets an unexpected error through; without it an exception no command handled is one line,
  "unexpected error <Type>: ... (a bug in eveHap; please report it with what evehap --debug prints)",
  exit 1 (documented under exit code 1) (`test_debug_switch.py`).
  _Review fixes (errs19, 2026-12-07):_ (d111444) output piped into a reader that stops (`| head`) raised
  BrokenPipeError, reported as a bug: it now ends quietly with exit 141 (128 + SIGPIPE, `EXIT_BROKEN_PIPE`,
  listed in `classify --help`), stdout pointed at the null device so the exit flush does not raise again.
  _Final review fixes (errs19, 2026-12-07):_ (6c362e4) a closed pipe while `info` prints is no longer caught
  as a file error ("Error reading file: Broken pipe", exit 1): it reaches the quiet exit 141.
- [x] **B13** An HSD insertion anchor out of range drops the sample _(lead; reproduced)_  
  `s 1-16569 ? 73G 16600.1A` prints `Error: Insertion anchor 16600 out of range` and `No samples
  successfully classified`, exit 1. Fix: skip and report the poly, as out-of-range deletions are.
  _Progress:_ fixed with A6 (f1a60e1): skipped with `HSD_SKIPPED_POLYS`; the sample is classified.
  _Progress (b-inputs, 2026-12-03):_ rechecked at 95dc881: the line above gives `H3+73`, HSD_SKIPPED_POLYS,
  exit 0 (`0.1A` too); pinned by `test_hsd_range.py` (16600.1A). No change needed.
- [x] **B14** `damage.filter_profile` and `core/reference.py` copy profiles without the new fields _(lead; by reading)_  
  `damage.py:164`, `reference.py:151` build a fresh `AlleleProfile` with id, format and metadata only:
  `insertions`, `observes_insertions`, `unobserved_positions`, `assumes_full_coverage`,
  `coverage_is_measured` and `input_warnings` are lost, so a copied profile scores insertions and no-calls
  differently from the original. Fix: one copy function on the profile, used by both.
  _Progress:_ done (08570fd): `AlleleProfile.copy_with(**changes)` copies every attribute (containers
  copied; unknown names refused), tested over `vars(profile)`. `core/reference.py` was dead (I2) and is
  deleted. `filter_profile` went with A15; `copy_with` is used by the hotspot exclusion (A20).
- [x] **B15** `evehap damage` cannot read CRAM _(lead; by reading, found in A14 work)_  
  `estimate_damage` opens the file without a reference, so a CRAM needs htslib to find the reference
  itself, and the command has no `--reference`. Fix: pass the reference as `classify` does.
  _Progress (a-damage2):_ done (23b8606): a CRAM whose mtDNA contig passes the rCRS check is decoded
  with the bundled rCRS written under the file's contig name in a temporary directory, with REF_PATH
  and REF_CACHE pointed at it (no download, no write to the user's cache); explicit `--reference` still
  wins on `classify`, and one without the contig is refused with a message saying so. `damage` reads
  CRAM the same way (no `--reference` option added). NA12878 chrM slice, original reference moved away,
  no `--reference`: H13a1a1a on both trees (0.9829 / 0.9950 high, coverage 0.9998), 13 s each.
  _Progress (a-adapter):_ the REF_PATH/REF_CACHE override is counted under a lock (5cae6b0): the first CRAM
  opened sets it, the last closed restores it, in any order and on any thread (closing first-opened
  first used to leave a deleted directory in REF_PATH). A test fails if the override is removed. No case
  found without network access where removing it changes a decoded result: htslib reads the FASTA passed
  in before any M5 lookup (rCRS CRAMs, NA12878, a multi-reference slice, a trap file in REF_PATH), so it
  guards the download and cache write only. A CRAM decoded with a reference that does not match
  (explicit `--reference` with another chrM, or a header without M5) gave "truncated file"; now the
  header M5 is checked against the decoding FASTA and a decoding error names the file and says the
  reference does not match (3390d03).
  _Progress (a-root):_ (1017514) only an OSError raised inside pysam (innermost traceback frame in a
  `pysam/` module), directly or as a ValueError's cause, is translated; the caller's own errors in the
  `with` block pass through (was relabelled "the reference does not match"). With the header M5 equal
  to the FASTA's, a decoding failure says the file is damaged or truncated. An `embed_ref` CRAM with
  a `--reference` other than its header's stays refused (the header names the alignment reference);
  documented and pinned. Tests kill the three surviving mutations (override dir not removed, M5
  precheck off, FASTA M5 without upper-casing). Risk: a pysam built without Cython frame filenames
  would leave decoding errors untranslated ("truncated file" again), not mislabel them.
  _Progress (a-lows, 2026-12-03):_ review-j F3: pysam opening another file in the block (a missing
  FastaFile, AlignmentFile or TabixFile) was relabelled "damaged or truncated". Now only an OSError
  whose innermost frame is a pysam iterator's `__next__` (record decoding) is translated. An iterator
  consumed after the block still gets htslib's raw OSError: documented that iteration must finish in
  the block; both callers (bam.py, damage.py `count_reads`) already do.
  _Progress (a-lows, 2026-12-03):_ review-j F4: the `embed_ref` refusal above holds only when the
  header has an M5; a reheadered `embed_ref` CRAM without one decodes with any `--reference`
  (checked: 663 reads with a changed chrM). `open_alignments`'s docstring now says so; behaviour
  unchanged.
- [x] **B16** A header with both a 16,571-bp `chrM` and an rCRS `chrMT` is refused _(a-damage2; reproduced)_  
  `find_mtdna_contig` takes the first known name (`chrM`), and `check_rcrs_contig` then refuses the
  file ("16571 bp, not 16569"), although `chrMT` is rCRS and holds the reads (synthetic BAM, one read on
  `chrMT`). Fix: among the known names, prefer one that passes the rCRS check.
  _Progress (b-inputs, 2026-12-03):_ `find_rcrs_contig` (alignments.py) takes the first known name (the
  preferred one first) that passes the check; if none does, the first one's refusal is raised, as before.
  Used by the BAM adapter, `evehap damage` (with the bundled rCRS) and the CRAM probe; with an explicit
  `--reference` the probe falls back to the first known name, as before (the adapter refuses it after).
  Classify, damage and a CRAM decoded without `--reference` now read the rCRS `chrMT`. When two known
  contigs are both rCRS, the first still wins even if the reads are on the other (not changed).
  _Note 2026-12-04 (b-inputs-fix, fef2ef6):_ a contig failing the rCRS check is passed over only if
  no read is aligned to it; reads on it refuse the file with its refusal (BAM, CRAM, classify,
  damage), also when the rCRS contig has reads too. A file without an index counts as having reads.
- [x] **B17** The rCRS contig refusal does not name the file _(a-adapter; by reading)_  
  `check_rcrs_contig` says "The BAM's mtDNA contig 'chrM' has M5 ..." without the path, so with several
  inputs the user cannot tell which one was refused (seen on a CRAM written against another sequence).
  _Progress (b-inputs, 2026-12-03):_ both refusals (length, M5) begin with the file's path, for BAM and
  CRAM, from the adapter, `classify` and `evehap damage`; "The BAM's" became "the" (it is also said of a
  CRAM). Since B6 `classify` named the file in its row anyway; the adapter and `damage` did not.
- [x] **B18** `classify -o` into a missing directory ends in a traceback _(lead; reproduced)_  
  The results were written with a bare `open` after every sample was classified: an uncaught
  FileNotFoundError, after all the work. `classify -o` is the only output-file option (`damage` writes
  to stdout; `download --outdir` is a directory it creates on purpose).
  _Progress (a-lows, 2026-12-03):_ the path is checked when `-o` is parsed (`output/output_path.py`):
  a directory that does not exist, or `-o` naming a directory, is a click usage error (exit 2) naming
  the path, before the classifier loads; nothing is created. A write that fails later is a
  `click.FileError` naming the path (exit 1).
  _Note 2026-12-03 (a-fix-km, review-m):_ duplicates B7 (both kept). `-o` into a directory that is not
  writable, or onto a file that is not, is now a usage error before any work (`os.access`; the test is
  skipped as root). A write that still fails says "Could not write <path>: <reason>" (exit 1), not
  click's "Could not open file".

- [x] **B19** A malformed tree loads with a raw Python warning, and some exit 0 _(errs19; reproduced)_  
  `phylotree.py:224` (`Phylotree.load`): an XML tree without `H2a2a1` prints Python's warning format on
  stderr, with the source path and line, under `-q` too:
  `.../evehap/core/phylotree.py:224: UserWarning: tree has no H2a2a1; its root sequence cannot be verified`
  then `  return cls.load_xml(tree_path, weights_path, root_sequence)`. Trees that are not usable load and
  classify with exit 0 (the sample gets `NA`, `NO_MATCH`, status ok) instead of exit 3:
  `<phylotree><haplogroup name="A"><poly>99999Q</poly></haplogroup></phylotree>` (a poly that cannot be
  read, at a position past the genome), `<phylotree><haplogroup/></phylotree>`, `<phylotree><haplogroup
  name="A"><poly/></haplogroup></phylotree>`; and JSON `{"name":"L","mutations":5}`,
  `{"name":"L","mutations":[5]}`, `{"name":"L","children":[{"name":"M","mutations":["73Q"]}]}`,
  `{"name":"L","children":[{"name":"M","mutations":[null]}]}`. Run as `evehap classify
  evehap/data/reference/rCRS.fasta -q --tree t.xml` (or `t.json`). Fix: say the warning as one plain stderr
  line (or a row warning); refuse a poly or mutation that cannot be read, or a tree with no readable poly,
  with exit 3, naming the file and the node. In the tree loaders (`core/phylotree.py`,
  `core/mitoleaf_json.py`), which another branch is editing.
  _Progress (trees23, 2026-12-07):_ (cdd183b) all seven reproductions exit 3 (`Phylotree.require_polys`: no node defines a
  mutation; an XML haplogroup without a name), `test_tree_refusals.py`. `classify` and `info` say a tree's warnings as one
  `Warning: <file>: <text>` stderr line each (`_tree_warnings`; `info` still drops `UnweightedTreeWarning`, which
  `Phylotree.load` still issues as before). Done.
- [x] **B20** A small gzipped FASTA can expand to millions of tiny records _(review of H8; measured)_  
  The B5 bound limits the bases of one record, not the number of records. A 76 KB `.fa.gz` of 10.5 million
  one-base records ran for minutes (the file is read three times: the fragment note, the ids, the records),
  in bounded memory. A plain FASTA of that many records costs the same, but a gzipped one is far smaller.
  Follow-up: a per-file record cap, refused with a message that names the file and the cap.
  _Progress (b-fasta, 2026-12-09):_ `fasta_reading.MAX_FILE_RECORDS` (1,000,000, ten times GenBank's complete human
  genomes): `_records` raises at the record past it, "<file>: more than 1,000,000 records; eveHap reads at most
  1,000,000 from one FASTA file. Split it into files of fewer records", one failed row. The 10.5-million-record
  .fa.gz (73 KB) fails in 1.7 s on the Mac (`test_fasta_record_count.py`).

- [x] **B21** HSD input reads a lower-case mixture as a firm variant and drops the `-` deletion _(owner, 2026-12-30: "yes, add the HSD notation task for 2.0.0", R-153; lead reproduced on 2.0.0rc2)_  
  Not worked. For 2.0.0 final. The ISFG guidelines for mtDNA typing (Parson et al. 2014,
  Forensic Sci Int Genet 13:134-142, doi:10.1016/j.fsigen.2014.07.010, recommendation 8 and
  section 3.2) write a sample's mixture of a base and a gap in lower case (`152c`: 152C and a
  deletion; `315.1c`: with and without the insertion; `c299` in its Fig. 1), a point mixture
  as a capital IUPAC code, and a deletion as `DEL`, `del` or `-`. On the CLI, a made-up H
  sample on the default tree (`adapters/hsd.py`, the patterns are `re.IGNORECASE` and the
  bases are upper-cased):
  - `152c` is read as a firm 152C: the call moves from `H 0.957 high` to `H+152 0.899
    medium`, with no warning. `315.1c` is read as a firm insertion.
  - `249-` and `c299` are skipped with the "cannot be read" warning; `-315.1C` too.
  - `249DEL`, `249del`, `249d`, `16093Y` and `T152Y` are read as the guidelines mean.
  The tree side needs nothing: the mitoLeaf tree's 12 lower-case polys are unscored in
  either state (`core/mitoleaf_polys.py`, A9).
  PhyloTree writes a transversion in lower case, so a file of PhyloTree-style tokens means a
  firm base by `16318t`. _Decided (owner, 2027-01-01, R-284, recorded under B23):_ the split
  rule. A lower-case base is unclear (not scored, as an IUPAC code is, with a warning) when it
  is the rCRS base, a transition from it or an insertion; a lower-case transversion is firm,
  with a warning naming both readings; never silent. `249-` is a deletion; a letter-first
  lower-case token (`c299`) is unclear. `--notation phylotree|empop` (R-292, B23 step 10)
  applies one convention throughout. Say in `docs/` which
  notation HSD input follows. Check what the FASTA, VCF and microarray readers do with a
  lower-case base (not looked at). Expected values from the guidelines' own examples and
  the tree; list every call that moves on the HSD fixtures and the golden set.
  _Widened (owner, 2026-12-30, R-162; from the review of the papers):_ two more spellings
  the guidelines define are skipped today: the letter-first reference form (`T152`: the
  rCRS base, written as a prefix, section 3.2) and the per-position deletion (`8281-` to
  `8289-`, the spelling EMPOP and the mitoLeaf motifs use: a 9-bp deletion written that
  way is dropped whole). Cite Parson et al. 2014 where the HSD notation is documented.
  _See B23 (2027-01-01):_ its audit adds `A249-`, `249delA`, `A249del`, `315+C`, `309+CC`
  and `249a` to the forms above, with a strict `xfail` for each in
  `tests/test_empop_notation.py` (gaps 1 to 4). Its recommendation that every lower-case base
  be unclear was not taken: the owner chose the split rule (R-284).
  _Done (empop-notation, 2027-01-01):_ built with B23's HSD reader, in the order of
  `docs/design/hsd-notation.md`. Lower case follows the split rule, with `HSD_LOWER_CASE`
  and a sentence on stderr (B23's commit for R-284); `c299` is unclear. The other spellings
  are read by the one parser (`adapters/hsd.py`, `_other_spelling`): `249-`, `A249-`,
  `249delA`, `A249del` as a deletion, `-315.1C`, `315+C`, `309+CC`, `490insT` as an
  insertion, `T152` as the rCRS base (no difference, the position observed); a base
  written with one of them that is not the rCRS's (`C249-`, `C152`) is refused aloud, as
  `A3010G` is. 22 strict xfails of `tests/test_empop_notation.py` (gaps 1, 2 and 4) pass,
  and `tests/test_adapters/test_hsd_other_spellings.py` holds the rest. `docs/inputs.md`
  and `docs/notation.md` say which notation HSD input follows and cite Parson et al. 2014.
  The other readers, looked at on the CLI with 73G and 152C written in upper and in lower
  case: a FASTA record, a VCF's REF and ALT and a 23andMe export each give the same
  profile and row in either case, which is what those formats mean by lower case
  (soft-masking; VCF's REF and ALT are case-insensitive); nothing was changed there.
  Calls: the 2,534 1000 Genomes rows as HSD (with and without 3107), the 4 fixture rows
  and Haplogrep 3's 120 example rows, 0 differ against 21e6e63; no row of these or of the
  130-row local set writes one of the spellings or a lower-case base.

- [x] **B22** FASTA: a letter whose upper case is longer than the letter put every later cut a base off _(lead, 2026-12-31; found by R18's proof)_  
  `str.upper` makes 102 characters longer: the sharp s (U+00DF) becomes `SS`, U+0149 an
  apostrophe and `N`, U+01F0, the ligatures U+FB00 to U+FB06 (`FF` to `ST`). The FASTA
  reader upper-cased a record whole and used positions of that longer text in the record
  itself: the anchors of its placement, the cuts of its alignment
  (`evehap/adapters/fasta_alignment.py`), the blocks the aligner gives back, and the
  columns paired afterwards (`zip(..., strict=True)`). So a record with a sharp s stopped
  with `unexpected error ValueError: zip() argument 2 is longer than argument 1 (a bug in
  eveHap ...)`, or, where the pieces' lengths happened to pair off, was read with a false
  insertion at each cut after the letter and the letter as the code `S` twice (a mixed
  site). Which of the two fell to where the cuts lay: of 84 generated records with a sharp
  s, 27 read otherwise at `SPLIT_SPACING` 1,000 than aligned whole, and 23 read otherwise
  at 500 than at 1,000, which is how R18's proof found it. R13 had seen it and left it
  ("Seen on the way and left as it is", under R13).  
  **Decided (lead, 2026-12-31; the owner may reverse it):** no new rule. Such a letter is
  treated as the reader already treats a letter outside ASCII whose upper case is one
  letter (`é`): one character that is no base and no code.
  - _Done (`fasta-upper`, 2026-12-31):_ `evehap/core/letter_case.py`, `upper_case`: each
    character's upper case where that is one character, else the character itself, so the
    text keeps its length. The FASTA path uses it wherever a record (not the reference) was
    upper-cased: `fasta_alignment.py`, `fasta_placement.py`, `fasta_columns.py`,
    `fasta_junction.py`, `fasta_profile.py`, `fasta.py`. The strict pairing of columns
    stays. One more place had the same cause and is fixed with it:
    `AlleleProfile.add_unknown_insertion` upper-cased the inserted bases, so an inserted
    U+FB05 was two unknown bases (`ST`) and could be stored at one anchor fewer than an
    inserted `é`.
  - **Tests first** (`tests/test_adapters/test_fasta_case.py`): 39 failed before the
    change, for the reasons above. The yardstick is the record with `é` in the letter's
    place, aligned whole. The sharp s, U+0149 and U+FB05 in the 84 generated records of the
    seven kinds (`tests/fasta_records.py`), read with cuts 1,000, 500 and 250 bases apart
    and with none: 1,008 readings, each equal to its yardstick in every attribute (42 of
    them in the fast tier). Both readers alike. From the command line no record gives "a
    bug in eveHap", and the table is the same at 1,000 and 250. Two tests in
    `tests/test_fasta_engines.py` said the old behaviour and were changed: a record with a
    sharp s added was expected to stop with the `zip()` error, and two generated records
    were expected to be refused where one now is.
  - **Quick proof (R-262), laptop.** Base `cc865ed` against this branch, TSV by `cmp` and
    JSON on 42 fields but provenance: the 2,534 sequences on rcrs and the golden FASTA on
    rcrs, rsrs and rcrs17, 2,921 calls, 0 differ. Outside the tests, six letters (U+00DF,
    U+0149, U+01F0, U+0390, U+FB01, U+FB05) in the 84 records at the four spacings: 0
    differ by spacing, 0 from the `é` record, 0 internal errors. The fast tier once, 2
    workers: 6,975 passed, 16 skipped; the two FASTA test files with
    `EVEHAP_FASTA=reference`: 199 passed.
  - **The same hazard elsewhere, looked for and not found to change a length:** the HSD
    reader upper-cases only what its patterns matched, one letter at a time; the microarray
    reader skips a genotype that is not bases either way (`ß` became `S`, `S`, not a base);
    the VCF and BAM readers take their text from htslib. Seen and left: the HSD patterns
    are case-insensitive over Unicode, so U+017F (long s) is read as the code `S` and
    U+212A (Kelvin sign) as `K`, as the FASTA reader reads U+017F as `S`; that is the
    existing rule for a letter whose upper case is one letter, and is not changed here.
  - **Left for the R16 end verification:** the generated records with every one of the
    102 characters (six were run); the simulation; the three trees on the 2,534.

- [ ] **B23** EMPOP notation: a reference in the skill, and full support in every case _(owner, 2027-01-01: "the eveHap skill needs a separate file with a reference that shows EMPOP notation, and we need to ensure that eveHap has full and proper support in every case")_  
  _Stage 1 done (empop-notation, 2027-01-01): the research, the reference, the audit and the
  plan. No package code under `evehap/adapters/` or `evehap/core/` was changed, so no call
  moved._
  _Required (owner, 2027-01-01):_ "The EMPOP work needs to come with a comprehensive set of tests
  that test the actual thing, broken first to verify (and make sure they break for the right
  reason). I can already see this coming apart because we build a test for, say, D vs d, but the
  fixture tree isn't constructed to test the distinctions correctly."
  _Stage 1c done (empop-notation, 2027-01-01):_ tests only, then widened the same day to the
  owner's decisions below and to the review's findings; no package code changed, so no call
  moved. The 189 tests of stage 1b are replaced. They put each form on the rCRS, on H or on a
  node picked by name, and some could not tell two readings apart (of the 144 that passed, 21
  failed under none of the faults below): `2156.1A` was tested on H3at,
  whose branch is `15224T`, so H3at was called with or without the insertion; a form added to
  H's motif was `H` under every reading; the FASTA xfails compared the call with eveHap's own
  reading of an HSD line. Now every form is written into the motif of a node of the bundled
  rCRS tree (PhyloTree 17 Forensic Update, `--tree-type rcrs`, the default) chosen so that the
  competing readings give different output through `evehap classify`, and every passing test
  was seen to fail under a planted fault.
  _Decided (owner, 2027-01-01, R-284; question 1, lower case in HSD input):_ she chose "Split rule
  (Recommended)", put to her by the lead as: a lower-case letter that is the reference base, a
  transition from the rCRS, or an insertion can only be the EMPOP/ISFG meaning, so it is unclear,
  not scored, with a warning; a lower-case transversion is firm, with a warning naming both
  readings (PhyloTree: firm transversion; EMPOP: mixture with a deletion); never silent. (682 of
  the bundled rcrs tree's 15,444 substitution markers, 4.4%, are transversions, and the tree
  itself writes them in upper case.) This is not what stage 1 recommended (all unclear).
  _Decided (owner, 2027-01-01, R-285; question 2, `d` and `D`):_ "I think deletion, warn on D is
  okay, but what should really happen is this should be a case where eveHap should helpfully
  provide guidance to the researcher on the implications in its output. A brief, concise,
  helpful, verified, empirically-grounded description in the output would be a nice feature to
  add. "Hey this differs because you're using Phylotree, here are the ways in which it is true,
  for more info click on this link to the latest version of eveHap's github repo with a file
  describing all of this". and the skill should also point people in this direction." So: both
  letters are a deletion; a capital `D` carries a warning; `d` stays quiet; and the guidance is
  step 11 of the plan.
  _Decided (owner, 2027-01-01, R-286; question 3, two bases at one position):_ she chose "Keep
  both, as Haplogrep 3", put to her as: score the variant token and ignore the contradiction,
  with a warning; matches Haplogrep 3's call. (The lead had recommended unclear.) Measured
  below; the result must not depend on the order of the tokens.
  _Decided (owner, 2027-01-01, R-287; question 4, output):_ she chose "Keep; export after the fix
  (Recommended)": output stays in Haplogrep's spelling; the docs, the skill and the guidance say
  plainly that it is not an EMPOP profile and how to get one; an EMPOP export is its own task,
  B24.
  _Decided (owner, 2027-01-01, R-293; a base and a deletion at one position, `152C 152d`):_
  "yes, keep both, unclear under --notation empop". By default and under `--notation
  phylotree` both are kept, as Haplogrep 3 does (`H+152` in either order, `152d` private),
  with the warning of two bases; under `--notation empop` the pair is the mixture it spells,
  unclear and not scored, as `152c` is.
  _Decided (owner, 2027-01-01, R-298):_ to the lead's question "Do all three [EMPOP export
  B24, the in-output guidance text, the Intel Mac wheel] move to a point release?" she chose
  "Export and wheel move; guidance stays". So the guidance in the output (R-285, plan step
  11) stays in 2.0.0, and B24, the EMPOP export, moves to a point release.
  _Decided (owner, 2027-01-01, R-299):_ to the lead's question "Is EMPOP compliance a
  requirement for 2.0.0 ... Scope: the notation tests, the HSD reader fixes (lower case, d
  and D, two tokens at one position, malformed tokens, insertion beside a substitution), the
  --notation option, the length-variant alignment fix for FASTA, the notation page, and the
  in-output guidance text; the EMPOP export is excluded" she chose "Yes, that whole scope
  (Recommended)".
  _Decided (owner, 2027-01-01, R-292):_ "yes to --notation and HSD row batches": B23 gains
  `--notation phylotree|empop` for HSD input, in 2.0.0 (step 10 of the plan).
  _Decided (owner, 2027-01-01, R-306):_ "Warn only in 2.0.0", to the lead's question on gap
  7, whose option she chose was: no re-alignment, but eveHap warns when an HSD line has a
  deletion or insertion in a repeat region that the tree writes elsewhere; re-alignment
  itself goes to a point release. So step 7 of the plan is B25, and 2.0.0 gets the warning
  `HSD_UNALIGNED_INDEL`.
  _Progress (hsd-unaligned-warning, 2027-01-01):_ the warning is built
  (`evehap/core/unaligned.py`, `evehap/adapters/hsd_unaligned.py`; the rule and what it
  leaves in silence are in `docs/design/hsd-notation.md`, "An indel the tree writes
  another way"). From the CLI on the 1000 Genomes HSD file (2,534 rows), base 2937688
  against the branch on `rcrs`, `rsrs`, `rcrs17` and mitoLeaf: 1 row gains the code on
  each tree (HG01842, `513d 514d` for `513A 523d 524d`; the file has no insertions) and
  no other field of any row differs; one worker and four give the same bytes; `EVEHAP_SCORER=python` the same rows.
  Four of the five gap 7 rows warn; H5'36 with `456.1T` does not, since the tree writes
  `456T 456.1T` itself and both spellings give the same row.
  - **Reference:** `evehap/skill/empop-notation.md`, linked from `SKILL.md`: every rule with
    an example and its source, then what eveHap reads and writes and what Haplogrep 3 reads.
    Sources read: Parson et al. 2014 (ISFG, doi:10.1016/j.fsigen.2014.07.010, section 3.2,
    recommendations 7 to 11); EMPOP's manual (empop-use.readthedocs.io, "Using EMPOP" and
    "EMPOP Tools", v4/R15) and its example `.emp` file and format sheet (empop.online/downloads);
    the SWGDAM interpretation guidelines of 2024-09-09 (section 4) and the 36 numbered
    nomenclature examples of their Supplemental Information; Röck et al. 2011 (SAM,
    doi:10.1016/j.fsigen.2010.10.006, through PubMed Central); Dür 2021, Dür 2022, Huber 2025;
    and, once the owner had put them in the papers folder, Bandelt and Parson 2008
    (doi:10.1007/s00414-006-0151-5: the three alignment guidelines, p. 18), Huber et al. 2018
    (SAM 2, doi:10.1016/j.fsigen.2018.09.001, accepted manuscript: the notation in its 2.1,
    the conventions for the unstable regions in its 3.1) and Parson and Dür 2007
    (doi:10.1016/j.fsigen.2007.01.018: no notation rule). No rule in the reference rests on
    a secondary account. The skill's files may hold no number of the shape
    `1.2.3` but eveHap's version (`tests/test_skill.py`), so the reference cites sections by
    name and three of the papers without their DOI; the DOIs are here.
  - **Audit**, each form on an HSD line through `evehap classify` (2.0.0rc2, `c219d0d`, default
    tree), added to the motif of a haplogroup of the tree; and 11 sequences with a published
    alignment as FASTA. Haplogrep 3.3.2 (sha256 `957165143ddd...`, tree
    `phylotree-fu-rcrs@1.3`) was run on each line for the reference's table. **127 forms: 79
    right; 16 valid forms refused aloud; 8 misread without a warning; 7 HSD spellings and 17
    FASTA sequences not written as the published alignment. None dropped silently:** every
    skipped token carries `HSD_SKIPPED_POLYS` and a note naming it, and its position is
    unobserved, so the variant is not counted (`290- 291-` on C1 is `C1 0.899 medium`, not
    `1.0 high`).

    The 68 HSD forms read right: `3010A`, `G3010A`, `3010G`; `249d`, `249DEL`, `249del`,
    `249Del`, `152d`; `523d 524d`, `523DEL 524DEL`, `290d 291d`, `290DEL 291DEL`, the nine
    tokens `8281d` to `8289d` and `8281DEL` to `8289DEL`, `8281-8289d`, `8281-8289del`; moved
    3' as the rules ask: `248d`, `289d 290d`, `515d 516d`, `8272-8280d`, `302.1C`, `310.1C`,
    `567.1C`, `2150.1A`, `42.1C`; `247d` read as `247A 249d` (and `247A 249d`, `513A 523d
    524d`); `315.1C`, `309.1C`, `309.1C 309.2C`, `309.1CC`, `309.1C 315.1C`, `2156.1A`,
    `573.1C`, `573.1C 573.2C 573.3C`, `573.1CCC`, `524.1A 524.2C`, `524.1AC`, `44.1C`, `16183C
    16189C`, `490.1T`, `16183C 16189C 16193d`, `311T 315.1C 315.2C`, `57A 60.1T`, `960.1C
    961C` and `961C 965.1C` read as it (Huber 2018); `152Y`, `T152Y`, `152y`, `3010R` (mixed sites, unscored); `152N`, `249N`,
    `16519N`, `2156.1N`; `3107N`, `3107d`, `3107C` (nothing counted, as SWGDAM asks);
    `3010A/G` and `573.XC` (refused aloud, and rightly); the ranges `16024-576`,
    `16024-16569;1-576`, `16024-16569 1-576`, `16024-16365 73-340`, `16024-16365;73-340`, no
    range (`HSD_NO_RANGE`), and an en dash or `CR` (an error row saying how to write it).

    | Form (on the motif of) | eveHap 2.0.0rc2 | Verdict | Gap |
    |---|---|---|---|
    | `249-`, `A249-`, `249delA`, `A249del` on F | skipped, `HSD_SKIPPED_POLYS`; 249 unobserved; `F 1.0 high` on the other markers | refused | 1 |
    | `523- 524-` on H; `290- 291-` on C1; `8281-` to `8289-` on B4 | skipped; C1 is `0.899 medium` where `290DEL 291DEL` is `1.0 high` | refused | 1 |
    | `-315.1C`, `315+C`, `309+CC`, `490+T`, `490insT` on H; `-2156.1A` on H3at | skipped, `HSD_SKIPPED_POLYS` | refused | 2 |
    | `152c` on H | a firm `152C`: `H 1.0 high` becomes `H+152 0.899 medium`, no warning | misread | 3 |
    | `3010a` on H | a firm `3010A`: `H` becomes `H1`, no warning | misread | 3 |
    | `2156.1a` on H3at (and `315.1c`) | a firm insertion, no warning | misread | 3 |
    | `249a` on F | the rCRS base: `F 1.0 high` becomes `R9 0.899 medium` `BACKED_OFF`, no warning (`249N` gives `F`) | misread | 3 |
    | `a249` on F, `t152` on H | skipped, `HSD_SKIPPED_POLYS` | refused | 3 |
    | `G3010` on H (ISFG's `T152`) | skipped, `HSD_SKIPPED_POLYS`; the position is unobserved, not the rCRS base | refused | 4 |
    | `A3010G` on H | read as `3010G`: the rCRS base is listed in `extra_mutations`, no warning | misread | 5 |
    | `2156.2A` on H3at, without `2156.1A` | read as `2156.1A`, no warning | misread | 5 |
    | `152C 152T` on H | the last token wins: no variant (`152T 152C` gives `H+152`), no warning | misread | 5 |
    | `152D` on H | the deletion `152d`, as Haplogrep reads it; ISFG and EMPOP mean A, G or T | misread | question 2 |
    | FASTA: 8 C, T, 6 C at 303-315 | `309.1CT 310C`; published `309.1C 315.1C` | not the published alignment | 6 |
    | FASTA: 11 C at 16184-16193 | `16188.1C 16189C`; published `16189C 16193.1C` | not the published alignment | 6 |
    | FASTA: SWGDAM example 9 | `16187.1T 16189C`; published `16183C 16188T 16189C 16193.1C` | not the published alignment | 6 |
    | FASTA: SWGDAM example 14 | `16188.1C` and no `16189C` (`H2a2a1`, where the alignment as HSD is `H2a2a1g`); published `16189C 16190T 16193.1C` | not the published alignment | 6 |
    | FASTA: SWGDAM examples 27, 32, 35 | `310d`; `310.1TC`; `574d`; published `310C 315DEL`; `311T 315.1C 315.2C`; `573DEL 574C` | not the published alignment | 6 |
    | `309.1CT 310C` on H | kept: both in `extra_mutations`, `0.949`; `309.1C 315.1C` is `1.0` | not re-aligned | 7 |
    | `513d 514d` on H | kept in `extra_mutations`; published `513A 523DEL 524DEL` | not re-aligned | 7 |
    | `16183d 16189C 16193.1C` on H | `16183d` in `extra_mutations`; published `16183C 16189C` | not re-aligned | 7 |
    | `16183d 16189C` on H | kept; Huber 2018: `16183C 16189C 16193del` | not re-aligned | 7 |
    | `310.1T 315.1C` on H | `310.1T` kept, `315.1C` left out as a hotspot; Huber 2018 and SWGDAM example 32: `311T 315.1C 315.2C` | not re-aligned | 7 |
    | `56.1A` on H | kept; Huber 2018: `57A 60.1T` | not re-aligned | 7 |
    | `455.1T 456T` on H | written `456T 456.1T` (as `456T 456.1T` itself is), so the tree's `455.1T`, on 7 branches, is not matched; Huber 2018: between the junctions | not re-aligned | 7 |

    Bandelt and Parson 2008's Tables 1 and 3 (17 length variants, each alone on the rCRS as
    a FASTA record; the motif only, since the tables' rows are samples): 7 are written as
    the phylogenetic alignment, 10 as the "fewest differences" alignment the paper argues
    against or as neither (gap 6; the 17 rows are in the reference). All 10 are in the C
    tracts at 16184-16193 and 303-315 and the AC repeat. _Corrected (review and its challenge,
    2027-01-01):_ for four of the ten the call differs between the FASTA record and the
    published alignment as an HSD line (`513A 523d 524d`, `308d 309d 315.1C`, `310C 314d 315d`,
    `310C 312d 313d 314d 315d`), and for five more the score falls. Neither the published spelling
    nor the HSD reader is at fault for the low scores of those lines: the bare rCRS has no
    marker, so any one variant the tree weighs halves the score (`310C` alone is `R 0.515`;
    `200G` alone `H 0.527`; Haplogrep 3 scores SWGDAM example 27 the same, 0.5154). The FASTA
    reader's `310d` has no weight, so today's `1.0 high` is false confidence. Measured by the
    challenge on 74 other haplogroups: 4 of 2,194 pairs change call and scores fall by up to
    0.28; all 6,380 tree motifs get the same call as FASTA and as HSD. **So the fix of gap 6
    lowers some scores, and moves calls on samples near the rCRS.** A test checks that the two
    columns copied from the paper spell one sequence. The paper's Table 1 row `310C 315d 316d
    317d` against `310d 311d 312d` does not (12 and 10 Cs); Table 3's `310d 316d 317d` is used.
    `308T 310d` is from Table 1 alone.

    Other FASTA sequences written as published: SWGDAM examples 11 (`16189C 16193DEL`), 25 (`247A
    249DEL`), 34 (`573.1C 574C`) and 36 (`8270T` with `8281DEL` to `8289DEL`). The same
    variants from a VCF of indel records agreed with the HSD line in all 26 cases tried,
    `309.1C 315.1C` and `16189C 16193.1C` included. Output spelling is Haplogrep's, whatever
    the input: `249d`, and an insertion's bases on one token (`573.1CCC`), where ISFG and
    EMPOP write `249DEL` and `573.1C 573.2C 573.3C`.
  - **Tests:** 840 in three files, 607 pass and 233 are strict `xfail` named by the gap or step
    below that turns them green (stage 1b had 189). What a decision asks and eveHap does today
    is a plain passing test (`249D` is `H2a5b1`, `4763a` is `H1am`, `152T 152C` is `H+152`);
    only what fails today is an xfail. `tests/test_empop_notation.py` (406; tables
    in `tests/empop_notation_forms.py`): each form on its node, with the rules the owner
    decided. `tests/test_empop_notation_examples.py` (358; table in
    `tests/empop_notation_examples.py`): SWGDAM's 36 examples as sequences and as lines, on
    the bare rCRS, on H and on U. `tests/test_empop_notation_option.py` (76): `--notation`.
    Not looked at: lower case in a VCF or an array file (B21 asks); EMPOP's own reading of each
    form (no sample was typed into EMPOP). A lower-case letter in a FASTA is read as the base
    (`152c` in the sequence gives `H+152`), the soft-masking convention.
  - **How a node is chosen.** The motif is taken from the tree by the tests' replay
    (`tests.truth`: `all_haplotypes("rcrs")[node]`, written with `hsd_tokens`). A node is used
    for a form when its own branch (its motif less its parent's) is the variant the form
    stands for and nothing else, so a reader that loses the variant is left with the parent's
    motif exactly: `test_a_node_without_its_variant_is_its_parent` proves that for each of
    the 9 such nodes, through the CLI. On such a row, and on a row whose call is wrong today,
    the **call** is asserted. Where the
    variant is one of several on the branch, or inherited, losing it does not move the call
    (the other markers hold the node), so the call is not asserted and the row asserts
    `missing_mutations`. Where no node carries the variant, it is added to H's motif and the
    row asserts `extra_mutations` and `warnings`. No row asserts `score` or `quality`: no
    independent source gives them (`H1`'s exact motif is `0.899 medium`).
  - **Discrimination table**, 28 distinctions. "Fault" names the planted change of the next
    table that stands for the competing reading.

    | # | Distinction | Input: tree node, and why it separates | What each reading gives | Faults |
    |---|---|---|---|---|
    | 1 | a deletion written `d`, `DEL`, `del`, `Del` | `249d` and each spelling in H2a5b's motif. H2a5b1 is H2a5b with `249d` and nothing else; no child or sibling of H2a5b has another variant at 247-249 | deletion: `H2a5b1`. Not a deletion (rCRS base): `H2a5b`, no warning. Refused: `H2a5b`, `HSD_SKIPPED_POLYS` | H1, H2, H2b, H3 |
    | 2 | `d` and `D`: a deletion, `D` with a warning (R-285) | `249d` and `249D` in H2a5b's motif, as 1 | decided: both `H2a5b1`; `249D` carries `HSD_CAPITAL_D`, `249d` nothing. IUPAC A/G/T: `H2a5b`. The rCRS base: `H2a5b`, no warning. Today both are `H2a5b1` with no warning: the warning is a strict xfail (step 9) | H5, H3 |
    | 3 | a deletion written `249-`, `A249-`, `249delA`, `A249del` (gap 1) | as 1 | deletion: `H2a5b1`, no warning. Refused (today): `H2a5b`, `HSD_SKIPPED_POLYS`; strict xfail | X1 (the fix) |
    | 4 | a substitution: `3010A`, `G3010A`; the rCRS base `3010G`, `G3010` (gap 4) | H1 is H with `3010A` and nothing else | read: `H1`. Lost: `H`. `3010G` on H: `H`, no warning, nothing left over. Read alt-first: `G3010A` is `H` | H10, H11, H12, H33, H35 |
    | 5 | the base before the position right or wrong: `G3010A`, `A3010A`, `A3010G` (gap 5) | H, and H1 as its child | refused (EMPOP): `H`, `HSD_SKIPPED_POLYS`, 3010 not covered (16567 of 16569). Today `A3010G` lists the rCRS base `3010G` in `extra_mutations` and `A3010A` is the rCRS base, both without a warning; strict xfail | H36 (`A3010A` as `3010A`: `H1`) |
    | 6 | lower case, the split rule (R-284): the rCRS base `249a`, a transition `3010a`, `152c`, a transversion `4763a` | `249a` on H2a5b (H2a5b1, with `249d`, is what a deletion would make); `3010a` and `152c` on H (H1 is H with `3010A`, H+152 is H with `152C`); `4763a` on H1 (H1am is H1 with `4763A`, C to A, and nothing else) | decided: `249a`, `3010a`, `152c` unclear: the node, the position not covered, `HSD_LOWER_CASE`. `4763a` firm: `H1am`, with `HSD_LOWER_CASE`. Mixture reading of the transversion: `H1`. Today all are firm and silent: `H1`, `H+152`, `H1am`, `249a` the rCRS base; strict xfails but the transversion's call, which passes | H26 (lower case refused: `4763a` is `H1`) |
    | 7 | an IUPAC code or its firm bases: `3010R`, `G3010R` | H; the firm base of R makes H1 | mixed: `H`, `AMBIGUOUS_BASE`, mixed site 3010 A and G, 16567 of 16569 covered. First base firm: `H1`. rCRS base: `H`, 16568 covered, no warning. One base reported: mixed site 3010 A | H6, H7, H8 |
    | 8 | `N`, a position left out of the range, and the rCRS base | `3010N` on H; the range `1-3009;3011-16569` | no call: `H`, 16567 covered, no mixed site, no warning. rCRS base: 16568 covered. Mixed: a mixed site. Refused: `HSD_SKIPPED_POLYS`. `N` and the position left out of the range give the same output, as they should: they cannot be told apart and are not | H7, H9, H20, H28, H31 |
    | 9 | an insertion `.1`, `.2` alone, `.X`, `-315.1C`, `315+C`, `490insT` (gaps 2, 5) | H40a is H40 with `5752.1A` and nothing else | read: `H40a`. Lost or refused: `H40`. `5752.XA` is refused aloud: `H40`. `5752.2A` alone is read as `5752.1A` today (`H40a`, no warning; EMPOP refuses it); the three EMPOP spellings are refused aloud today; strict xfails | H13, H18, H19, H32, H34; X2 (the fix for `-`) |
    | 10 | a lower-case inserted base: `5752.1a` (R-284) | H40, H40a its child | decided: the insertion is unknown: `H40`, `5752.1A` not scored, `HSD_LOWER_CASE`; the anchor 5752 stays observed (coverage 0.99994, as `5752.1N` today). Firm (today): `H40a`, no warning; strict xfail | H27 (refused aloud: the call turns green, the coverage test fails); W3 |
    | 11 | an insertion of several bases: one token or numbered tokens, and their order | `292.1A 292.2T`, `292.2T 292.1A`, `292.1AT` on N22a; `8289.1CCCCCTCTA` on M38e. Both branches hold other variants too, so the call cannot tell: `missing_mutations` is asserted | read: nothing missing. First base only, or in the order written: `292.1AT` missing | H13, H14, H15, H17, H32, F6 |
    | 12 | a deletion of one base, of a run as tokens, of a run as a range | `290d 291d`, `290-291d`, `290DEL 291DEL` on C1; the nine tokens, `8281-8289d`, `8281-8289del` on B4. Both deletions are inherited (B4's branch is `16217C`), so `missing_mutations` is asserted | read: nothing missing. First position only, or no range: the other positions missing | H2c, H3b, H1, H2, H3 |
    | 13 | a deletion in a run written 5' or 3' | on a node: `248d` H2a5b1, `66d` D4h3a3, `15940d` U3b2, `456d` H1f1a (call). On H, which has none: `248d`, `66d`, `15940d`, `456d`, `289d 290d` (`extra_mutations`) | moved 3' (ISFG rule 3): the node; on H `249d`, `71d`, `15944d`, `459d`, `290d 291d` left over. Left where written: on H the 5' token is left over. On the node the call is the same either way: the tree match forgives the placement | H4, F1, F2 |
    | 14 | an insertion in a run written 5' or 3' | `5746.1A` on H40a, `451.1T` on M7c1c3i (call); on H `5746.1A`, `451.1T`, `42.1C`, `302.1C`, `310.1C` | moved 3': the node; on H `5752.1A`, `455.1T`, `44.1C` left over, and `309.1C`, `315.1C` as hotspots. Left: the 5' token left over | H16, F3 |
    | 15 | the length variants PhyloTree leaves out: `309.1C(C)`, `315.1C`, `523d 524d`, `524.1AC`, `16193.1C` | H, and H1+16189 for `16193.1C`. **No node of the bundled trees separates these by haplogroup:** the tree has none of them on a branch | left out: nothing in `extra_mutations`, `HOTSPOT_VARIANT`. Like any variant: listed, no warning | H29, H30 |
    | 16 | the AC repeat: `513A 523d 524d` or `513d 514d` (gaps 6, 7) | M30a is M30 with `513A` and nothing else | phylogenetic: `M30a`, `HOTSPOT_VARIANT`. Fewest differences (today, HSD and FASTA): `M30`; strict xfail | none turns it green |
    | 17 | the C tract at 303-315: `310C 315d` or `310d`; `311T 315.1C` or `310.1T`; `309.1C 315.1C` or `309.1C 309.2T 310C`; `308d 309d 315.1C` | U4a2 is U4a with `310C`; J2a1a1a is J2a1a1 with `311T` and `1850C`; H for the two with no node | phylogenetic: `U4a2`, `315d` left over; `J2a1a1a`. Fewest differences (today's FASTA): `U4a`, `310d` left over; `J2a1a1`; strict xfails | none: every row is a strict xfail or a table check |
    | 18 | the C tract at 16184-16193: `16189C 16193d` or `16189d`; `16189C 16193.1C` or `16188.1C`; `16188T`, `16190T`, `16191.1C 16192T` beside it | H1+16189 is H1 with `16189C`; T1a (T1 has `16189C`); X2b+226+16192 is X2b+226 with `16192T` | phylogenetic: the node, `16193d` left over, `16193.1C` a hotspot. Today's FASTA: `16189C 16193d` right; `16193.1C` listed as `16188.1C`; `X2b+226` for the third; strict xfails | F5, F7, F8 |
    | 19 | `247A 249d` or `247d`; `151T 152C` or `151d 152.1C`; `960.1C 961C` or `961C 965.1C`; `455.1T 456T` or `456T 456.1T`; `8276.1C 8277C` or `8278.1C` | C1f is C1 with `247A`; M37+152+151 is M37+152 with `151T`; U4a1a1 is U4a1a with `960.1C`; H5'36 is H with `456T`; HV1a has `8277C` | phylogenetic: the node. `247d` and `961C 965.1C` are read as it (HSD and FASTA). `151d 152.1C` is `M37` and `456T 456.1T` leaves `456.1T` over where the tree writes `455.1T`; strict xfails | H1, H3, H13, H32, F6, F7, F8 |
    | 20 | 3107 | `3107N` on H | nothing: `H`, no warning, 16568 of 16569 covered as without it | H9, H31 |
    | 21 | a position inside the range and not listed, or outside it | H1's motif with seven ranges | `16024-576` and its spellings: 1122 of 16569; `16024-16365 73-340`: 610; `1-16569`: 16568 | H20, H21, H22, H28 |
    | 22 | two tokens at one position: the tree's variant `152C` beside the rCRS base `152T`, another base `152A`, or a deletion `152d`, each in both orders (R-286, R-293) | H; H+152 is H with `152C` and nothing else | decided, as Haplogrep 3.3.2 calls all six: `H+152`, `HSD_TWO_BASES`. Today the last base wins (`152C 152T` and `152C 152A` are `H`) and a deletion wins over a base (`H` in both orders), in silence. The call is asserted itself, so refusing both or making a mixed site (`H`, `H`) fails | H37, W5, W6, W7, G1, G3, G4, G5, G6 |
    | 23 | the separator: spaces in one column, a token a column, two spaces, no haplogroup column | H1's motif in each layout | read: `H1`. Not split, or a column lost: not `H1` | H23, H24, H25 |
    | 24 | a token that cannot be read: `3010A/G`, `5752.XA` | H, H40 | refused aloud: the node, `HSD_SKIPPED_POLYS`, the position not covered. In silence: no warning. As the rCRS base: the position covered. As its first part: the child | H18, H19, H34 |
    | 25 | `--notation`: none, `phylotree`, `empop` (R-292) | the tokens of rows 2, 6 and 10 on their nodes, run three times | `4763a` on H1: none `H1am` with `HSD_LOWER_CASE`; `phylotree` `H1am`, no warning; `empop` `H1`, 4763 not covered. `249D` on H2a5b: none `H2a5b1` with `HSD_CAPITAL_D`; `phylotree` `H2a5b1`, no warning; `empop` `H2a5b`, 249 a mixed site A, G, T. `249d`: `H2a5b1` but under `empop`, `H2a5b`. `152C 152d` on H, either order (R-293): none and `phylotree` `H+152` with `HSD_TWO_BASES`; `empop` `H`, 152 not covered. `5752.1a` on H40: `empop` and none `H40`, 5752 covered; `phylotree` `H40a`. `3010a` on H: none and `empop` `H`, not covered; `phylotree` `H1`. `249a` on H2a5b: none and `empop` not covered; `phylotree` covered. `phylotree` calls are Haplogrep 3.3.2's. `options` carries `notation=`; an input that is not HSD is refused by name | none: the option does not exist, so every test fails on "No such option"; 13 controls with no option pass and break under H11, H23, H33 |
    | 26 | a sequence read as the published alignment, on a real background and on the bare rCRS (gap 6) | SWGDAM's 36 examples, each built into the rCRS, H's motif and U's motif (U has `73G`, H has not; neither has a variant inside an example's range) | as published: the row lists the background's and the example's variants, less Haplogrep's hotspots, and the sequence and the HSD line get one call. Today 23 of 36 list other variants on the rCRS and on H, 22 on U (17 only with `73G`; 18 and 23 only without); the call differs for 11 on the bare rCRS and for none on H or U: the bare rCRS exaggerates | F5, F6, F7, F8; T9 against the sample the supplement prints |
    | 27 | an HSD line as published, kept as written | the same 36 lines | kept: the row lists the published variants. Moved along the rCRS: `16191.1C 16192T` becomes `16192T 16193.1C` (examples 1, 2, 13, today; strict xfail, step 7) | H1, H3, H13, H16, H32 |
    | 28 | an insertion written 5' of a substitution the line lists (gap 10) | H40 with `5748.1A 5750G` (H40a is H40 with `5752.1A`); X2b+226+16192 with `16191.1C` | kept where written, as Haplogrep 3.3.2 does: `H40`; `16191.1C` listed. Moved 3' along the rCRS past the substitution (today), another sequence: `H40a`; nothing listed, `HOTSPOT_VARIANT`. Strict xfails; a table check holds that the two spellings are different bases | none in the reader yet: the fix is the plant |

  - **Planted faults.** The checkout was copied to `/tmp/empop-notation/mut/`, each change made
    there alone, and the whole file run (`PYTHONPATH` on the copy). H is the HSD reader, F the
    FASTA reader or the rule both share, T this file's own tables and hand-built sequence, D the
    two documents, X a planted fix. "Green" counts strict xfails that pass under the change, which
    pytest reports as failures.

    | Id | Planted change (file) | Passing tests that fail | Green | One of them, and its message |
    |---|---|---|---|---|
    | H1 | a token ending in d is not a deletion (only DEL is) (`hsd.py`) | 92 | 2 | `a_form_of_a_node_is_called_that_node[H2a5b1:249d]`: `assert 'H2a5b' == 'H2a5b1'` |
    | H2 | del and DEL are not read (only d is) (`hsd.py`) | 10 | 0 | `a_form_of_a_node_is_called_that_node[H2a5b1:249DEL]`: `assert 'H2a5b' == 'H2a5b1'` |
    | H2b | del is read in upper case only (`hsd.py`) | 5 | 0 | `a_form_of_a_node_is_called_that_node[H2a5b1:249del]`: `assert 'H2a5b' == 'H2a5b1'` |
    | H2c | a deletion range is not read (one position only) (`hsd.py`) | 5 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[B4:8272-8280d]`: `assert ['8281d', '82... '8286d', ...] == []` |
    | H3 | a deletion is read as the reference base, in silence (`hsd.py`) | 84 | 2 | `a_form_of_a_node_is_called_that_node[H2a5b1:249d]`: `assert 'H2a5b' == 'H2a5b1'` |
    | H3b | only the first base of a deleted run is deleted (`hsd.py`) | 4 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[C1:290-291d]`: `assert ['290d'] == []` |
    | H4 | a deletion is not moved to its 3' placement (`hsd.py`) | 3 | 0 | `a_form_of_a_node_leaves_over_what_the_source_says[H:515d 516d]`: `assert ['515d', '516d'] == []` |
    | H5 | d and D are the IUPAC code for A, G or T (EMPOP's reading) (`hsd.py`) | 89 | 0 | `a_form_of_a_node_is_called_that_node[H2a5b1:249d]`: `assert 'H2a5b' == 'H2a5b1'` |
    | H6 | an IUPAC code is read as its first base, a firm variant (`hsd.py`) | 13 | 0 | `an_unclear_base_leaves_the_sample_its_node[H:3010R]`: `assert 'H1' == 'H'` |
    | H7 | an IUPAC code or N is read as the reference base, in silence (`hsd.py`) | 7 | 0 | `an_unclear_base_reports_the_bases_of_its_code[H:3010R]`: `assert [] == [(3010, 'AG')]` |
    | H8 | a mixed site reports the first base of its code only (`hsd.py`) | 2 | 0 | `an_unclear_base_reports_the_bases_of_its_code[H:3010R]`: `assert [(3010, 'A')] == [(3010, 'AG')]` |
    | H9 | N is not read (refused aloud) (`hsd.py`) | 2 | 0 | `a_form_of_a_node_warns_as_the_source_says[H:3107N]`: `assert ['HSD_SKIPPED_POLYS'] == []` |
    | H10 | a token with the rCRS base written first is not read (`hsd.py`) | 2 | 5 | `a_form_of_a_node_is_called_that_node[H1:G3010A]`: `assert 'H' == 'H1'` |
    | H11 | a substitution is read as the reference base, in silence (`hsd.py`) | 301 | 7 | `a_form_of_a_node_is_called_that_node[H1:3010A]`: `assert 'H2a2a1' == 'H1'` |
    | H12 | the rCRS base as a suffix is refused as no difference (`hsd.py`) | 1 | 3 | `a_form_of_a_node_warns_as_the_source_says[H:3010G]`: `assert ['HSD_SKIPPED_POLYS'] == []` |
    | H13 | an insertion is read as no insertion, in silence (`hsd.py`) | 60 | 5 | `a_form_of_a_node_is_called_that_node[H40a:5752.1A]`: `assert 'H40' == 'H40a'` |
    | H14 | only the first base of a multi-base insertion token is kept (`hsd.py`) | 4 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[N22a:292.1AT]`: `assert ['292.1AT'] == []` |
    | H15 | inserted bases are joined in the order written, not by index (`hsd.py`) | 1 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[N22a:292.2T 292.1A]`: `assert ['292.1AT'] == []` |
    | H16 | an insertion is not moved to its 3' placement (`hsd.py`) | 11 | 11 | `a_form_of_a_node_leaves_over_what_the_source_says[H:310.1C]`: `assert ['310.1C'] == []` |
    | H17 | the index of an insertion is ignored (.2 is .1) (`hsd.py`) | 19 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[N22a:292.1A 292.2T]`: `assert ['292.1AT'] == []` |
    | H18 | a token that cannot be read is skipped in silence (`hsd.py`) | 2 | 11 | `an_unreadable_form_is_refused_aloud[H:3010A/G]`: `assert [] == ['HSD_SKIPPED_POLYS']` |
    | H19 | the position of a skipped token is read as the reference base (`hsd.py`) | 4 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[B4:8281- 8282- 8283- 8284- 8285- 8286- 8287- 8288- 8289-]`: `assert ['8281d', '82... '8286d', ...] == []` |
    | H20 | the range is not used: every position is covered (`hsd.py`) | 6 | 0 | `a_range_covers_its_positions[16024-576]`: `assert 0.99994 == 0.06772` |
    | H21 | a range that wraps through 16569 loses its first part (`hsd.py`) | 1 | 0 | `a_range_covers_its_positions[16024-576]`: `assert 0.03476 == 0.06772` |
    | H22 | range segments are separated by ; only (`hsd.py`) | 2 | 0 | `a_range_covers_its_positions[16024-16569 1-576]`: `assert None == 0.06772` |
    | H23 | tokens in one column are not split at spaces (`hsd.py`) | 137 | 10 | `a_form_of_a_node_is_called_that_node[H1:3010A]`: `assert 'H2a2a' == 'H1'` |
    | H24 | only the first polymorphism column is read (`hsd.py`) | 186 | 2 | `the_line_lists_the_published_variants[rCRS:3]`: `assert [] == ['16188T', '16189C']` |
    | H25 | the third column is always a haplogroup (`hsd.py`) | 1 | 0 | `a_layout_of_the_line_is_read[no haplogroup column]`: `assert 'H2a2a1' == 'H1'` |
    | H26 | lower case is not read at all (refused aloud) (`hsd.py`) | 1 | 7 | `a_lower_case_transversion_is_firm`: `assert 'H1' == 'H1am'` |
    | H27 | a lower-case inserted base is not read (refused aloud) (`hsd.py`) | 1 | 2 | `an_unclear_base_is_not_a_covered_position[H40:5752.1a]`: `assert 0.99988 == 0.99994` |
    | F1 | FASTA: a deletion is left where the aligner put it (`fasta_profile.py`) | 5 | 1 | `a_sequence_of_a_node_leaves_over_what_the_source_says[H+71d]`: `assert ['66d'] == ['71d']` |
    | F2 | FASTA and HSD: no deletion is moved 3' (the shared rule is off) (`indels.py`) | 8 | 1 | `a_form_of_a_node_leaves_over_what_the_source_says[H:515d 516d]`: `assert ['515d', '516d'] == []` |
    | F3 | FASTA and HSD: no insertion is moved 3' (the shared rule is off) (`indels.py`) | 11 | 11 | `a_form_of_a_node_leaves_over_what_the_source_says[H:310.1C]`: `assert ['310.1C'] == []` |
    | F5 | FASTA: a gap costs next to nothing (`region_alleles.py`) | 4 | 3 | `a_sequence_of_a_node_is_called_that_node[H1+16189+16190T 16193.1C 16193.2C]`: `assert 'H1' == 'H1+16189'` |
    | F6 | FASTA: inserted bases are dropped (`fasta_columns.py`) | 23 | 2 | `a_sequence_of_a_node_is_called_that_node[H40a]`: `assert 'H40' == 'H40a'` |
    | F7 | FASTA: a deleted base is no call (unobserved) (`fasta_columns.py`) | 39 | 1 | `a_sequence_of_a_node_is_called_that_node[H2a5b1]`: `assert 'H2a5b' == 'H2a5b1'` |
    | X1 | fix, gap 1: '-' and a base beside del are read as a deletion (`hsd.py`) | 0 | 11 | `a_form_of_a_node_is_called_that_node[H2a5b1:249-]`: passes (strict xfail) |
    | X2 | fix, gap 2: a '-' before an insertion is read (`hsd.py`) | 0 | 3 | `a_form_of_a_node_is_called_that_node[H40a:-5752.1A]`: passes (strict xfail) |
    | F8 | FASTA: a deleted base is read as the reference base (`fasta_profile.py`) | 40 | 1 | `a_sequence_of_a_node_is_called_that_node[H2a5b1]`: `assert 'H2a5b' == 'H2a5b1'` |
    | T1 | a form is mistyped (66d as 65d) (`empop_notation_forms.py`) | 2 | 0 | `a_form_of_a_node_is_called_that_node[D4h3a3:65d]`: `assert 'D4h3a' == 'D4h3a3'` |
    | T2 | a competing alignment is mistyped (247d as 248d) (`empop_notation_forms.py`) | 1 | 0 | `the_competing_alignment_spells_the_same_sequence[C1f]`: the two sequences differ |
    | T3 | the hand-built sequence leaves insertions out (`empop_notation_forms.py`) | 65 | 39 | `a_form_spells_the_sequence_of_its_node[M37+152+151:151d 152.1C]`: the two sequences differ |
    | D1 | the reference no longer names `3010a` (`empop-notation.md`) | 1 | 0 | `the_reference_names_each_form_of_the_audit[3010a]`: `assert '3010a' in (the document)` |
    | D2 | SKILL.md no longer links the reference (`SKILL.md`) | 1 | 0 | `the_skill_links_the_notation_reference`: `assert '(empop-notation.md)' in (the document)` |
    | T4 | the hand-built sequence leaves deletions out (`empop_notation_forms.py`) | 69 | 9 | `a_form_spells_the_sequence_of_its_node[C1f:247d]`: the two sequences differ |
    | T5 | the hand-built sequence leaves substitutions out (`empop_notation_forms.py`) | 230 | 8 | `a_form_spells_the_sequence_of_its_node[C1f:247d]`: the two sequences differ |
    | H28 | the last position of a range is not covered (`hsd.py`) | 12 | 6 | `an_unclear_base_is_not_a_covered_position[H:3010R]`: `assert 0.99982 == 0.99988` |
    | H29 | an insertion at a hotspot is treated like any insertion (`hotspots.py`) | 41 | 0 | `a_form_of_a_node_leaves_over_what_the_source_says[H:315.1C]`: `assert ['315.1C'] == []` |
    | H30 | a base or deletion at a hotspot is treated like any other (`hotspots.py`) | 30 | 0 | `a_form_of_a_node_leaves_over_what_the_source_says[H:523d 524d]`: `assert ['523d', '524d'] == []` |
    | D3 | the reference marks no form as code (`empop-notation.md`) | 61 | 0 | `the_reference_names_each_form_of_the_audit[G3010A]`: `assert 'G3010A' in (the document)` |
    | T6 | the hand-built sequence puts an insertion or a deletion one base 5' (`empop_notation_forms.py`) | 38 | 0 | `a_form_spells_the_sequence_of_its_node[H2a5b1:248d]`: the two sequences differ |
    | T7 | the hand-built sequence puts a deletion one base 3' (`empop_notation_forms.py`) | 86 | 1 | `a_form_spells_the_sequence_of_its_node[H2a5b1:248d]`: the two sequences differ |
    | H31 | N is a mixed site of A, C, G and T (`hsd.py`) | 3 | 0 | `a_form_of_a_node_warns_as_the_source_says[H:3107N]`: `assert ['AMBIGUOUS_BASE'] == []` |
    | H32 | only a '-' before the position makes an insertion: 315.1C is refused aloud (`hsd.py`) | 70 | 10 | `a_form_of_a_node_is_called_that_node[H40a:5752.1A]`: `assert 'H40' == 'H40a'` |
    | H33 | a substitution needs the rCRS base first: 3010A is refused aloud (`hsd.py`) | 275 | 11 | `a_form_of_a_node_is_called_that_node[H1:3010A]`: `assert 'H' == 'H1'` |
    | H34 | '.X' is read as '.1' and 'A/G' as its first base (`hsd.py`) | 6 | 0 | `an_unreadable_form_is_refused_aloud[H:3010A/G]`: `assert [] == ['HSD_SKIPPED_POLYS']` |
    | H35 | a base written before the position is the sample's base (alt first) (`hsd.py`) | 1 | 1 | `a_form_of_a_node_is_called_that_node[H1:G3010A]`: `assert 'H' == 'H1'` |
    | T8 | the parent's line keeps the variant of the branch (`empop_notation_forms.py`) | 21 | 8 | `a_form_of_a_node_is_called_that_node[C1f:247d]`: `assert 'C1' == 'C1f'` |
    | H36 | the base written before the position is ignored (A3010A is 3010A) (`hsd.py`) | 1 | 1 | `an_unreadable_form_leaves_the_sample_its_node[H:A3010A]`: `assert 'H1' == 'H'` |
    | H37 | of two tokens at one position the first wins (`hsd.py`) | 3 | 3 | `two_bases_at_one_position_keep_the_variant[152T 152C]`: `assert 'H' == 'H+152'` |
    | T9 | an example's alignment is mistyped (60.1T as 61.1T) (`empop_notation_examples.py`) | 1 | 4 | `the_alignment_spells_the_sample_the_supplement_prints[16]`: `assert 'CACTTTCTGTCTGGG' == 'CACTTTTCGTCTGGG'` |
    | W1 | challenger: 249D is IUPAC A/G/T (`hsd.py`) | 1 | 0 | `a_capital_d_is_a_deletion`: `assert 'H2a5b' == 'H2a5b1'` |
    | W3 | challenger: every lower-case base unclear, the transversion too (`hsd.py`) | 1 | 10 | `a_lower_case_transversion_is_firm`: `assert 'H1' == 'H1am'` |
    | W4 | challenger: lower case firm, one generic warning (`hsd.py`) | 0 | 0 | none fails and none turns green: the xfails of gap 3 stay red |
    | W5 | challenger: two bases, the last wins, with the warning (`hsd.py`) | 0 | 4 | `two_bases_at_one_position_carry_a_warning[152C 152T]`: passes (strict xfail) |
    | W6 | challenger: two bases, both refused (`hsd.py`) | 3 | 4 | `two_bases_at_one_position_keep_the_variant[152T 152C]`: `assert 'H' == 'H+152'` |
    | W7 | challenger: two bases, one order only made a mixed site (`hsd.py`) | 1 | 0 | `two_bases_at_one_position_keep_the_variant[152A 152C]`: `assert 'H' == 'H+152'` |
    | G1 | challenger: lower case and D as decided, two bases a mixed site (`hsd.py`) | 3 | 12 | `two_bases_at_one_position_keep_the_variant[152T 152C]`: `assert 'H' == 'H+152'` |
    | G2 | candidate: the decisions as ruled (lower case split, D warns, two tokens keep the variant) (`hsd.py`) | 3 | 22 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | G3 | candidate G2, but a deletion wins over a base (`hsd.py`) | 1 | 20 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | G4 | candidate G2, but the rCRS base wins over a variant (`hsd.py`) | 4 | 21 | `two_bases_at_one_position_keep_the_variant[152T 152C]`: `assert 'H' == 'H+152'` |
    | G5 | candidate G2, but a transversion wins over a transition (`hsd.py`) | 3 | 22 | `two_bases_at_one_position_keep_the_variant[152A 152C]`: `assert 'H' == 'H+152'` |
    | G6 | candidate G2, without the two-bases warning (`hsd.py`) | 3 | 16 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | CP1 | challenger: d silently IUPAC (EMPOP d) (`hsd.py`) | 89 | 0 | `a_form_of_a_node_is_called_that_node[H2a5b1:249d]`: `assert 'H2a5b' == 'H2a5b1'` |
    | CP2 | challenger: deletion range loses its last position (`hsd.py`) | 4 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[C1:290-291d]`: `assert ['290d'] == []` |
    | CP3 | challenger: multi-base insertion reversed (`hsd.py`) | 4 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[N22a:292.1AT]`: `assert ['292.1AT'] == []` |
    | CP5 | challenger: N is a deletion (`hsd.py`) | 1 | 0 | `an_unclear_base_is_not_a_covered_position[H:3010N]`: `assert 0.99994 == 0.99988` |
    | CP6 | challenger: second and later copies of a run dropped (309.2C, 524.2C ignored) (`hsd.py`) | 19 | 1 | `a_form_of_a_node_leaves_none_of_its_motif_missing[N22a:292.1A 292.2T]`: `assert ['292.1AT'] == []` |
    | CP7 | challenger: only first base of 309.1CC (`hsd.py`) | 4 | 0 | `a_form_of_a_node_leaves_none_of_its_motif_missing[N22a:292.1AT]`: `assert ['292.1AT'] == []` |
    | CP8 | challenger: an insertion anchor one base 3' (`hsd.py`) | 84 | 8 | `a_form_of_a_node_is_called_that_node[H40a:5752.1A]`: `assert 'H40' == 'H40a'` |
    | D4 | the reference no longer says the output is not an EMPOP profile (`empop-notation.md`) | 1 | 0 | `the_reference_says_the_output_is_not_an_empop_profile`: `assert "eveHap's output is not an EMPOP profile" in (the document)` |
    | T10 | the insertion beside a substitution is mistyped (5748.1A as 5751.1A, the stored sequence) (`test_empop_notation.py`) | 1 | 0 | `an_insertion_moved_past_a_substitution_is_another_sequence[H40]`: the two sequences differ |
    | N1 | candidate: --notation as ruled, on the decisions of G2 (`cli.py`) | 3 | 81 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N2 | candidate N1, the two modes swapped in the reader (`cli.py`) | 3 | 31 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N3 | candidate N1, but empop keeps a lower-case transversion firm (`cli.py`) | 3 | 78 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N4 | candidate N1, but empop reads D as a deletion (`cli.py`) | 3 | 77 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N5 | candidate N1, but empop reads d as a deletion (`cli.py`) | 3 | 78 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N6 | candidate N1, but phylotree leaves a lower-case transition unclear (the default's rule) (`cli.py`) | 3 | 73 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N7 | candidate N1, but phylotree warns as the default does (`cli.py`) | 3 | 80 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N8 | candidate N1, but the options column does not carry the notation (`cli.py`) | 3 | 79 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N9 | candidate N1, but the option is accepted for any input (`cli.py`) | 3 | 79 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N10 | candidate N1, but empop keeps a base beside a deletion (`cli.py`) | 3 | 75 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N11 | candidate N1, but the default's warning does not name the option (`cli.py`) | 3 | 80 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N12 | candidate N1, but phylotree leaves a lower-case insertion unknown (`cli.py`) | 3 | 80 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N13 | candidate N1, but empop reports D as a deletion-or-base mixture, not A, G, T (`cli.py`) | 3 | 80 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |
    | N14 | candidate N1, but phylotree does not warn of two tokens at one position (`cli.py`) | 3 | 79 | `two_tokens_at_one_position_list_the_other[152C 152A]`: `assert '152A' in []` |

    **Tally:** 96 planted changes: 40 in the HSD reader or the hotspot rule, 7 in the FASTA
    reader or the placement rule both readers share, 10 in the tests' own tables, 4 in the
    documents, 2 fixes (X), 19 from the review of stage 1c, the challenger's own plants (W
    and CP; its P4 edits a text that is not in the file and was not run) and candidate
    readings of the decisions (G), and 14 stand-ins for `--notation` (N). Each of the 607
    passing tests fails under at least one.
    H11, H23 and H33 lose every substitution or every token of a line and break 90 tests or
    more each; without them 25 tests are left unbroken, all of them tests of a substitution,
    of the separator or controls on a motif of substitutions, whose own fault these are. The
    189 tests of stage 1b, run under the same faults: of the 144 that passed, 21 failed under
    none and 11 more only under those three.

    **The wrong readings of the decisions**, each planted (the review's challenge found that
    f55e6fb let five of them through with every test satisfied):

    | Wrong reading | Plant | Result |
    |---|---|---|
    | `249D` is A, G or T | W1 | `a_capital_d_is_a_deletion` fails: `'H2a5b' == 'H2a5b1'` |
    | every lower-case base unclear, the transversion too | W3 | `a_lower_case_transversion_is_firm` fails: `'H1' == 'H1am'` |
    | lower case firm, with one generic warning | W4 | no test fails; the 16 xfails of gap 3 stay red |
    | two bases: the last wins, with the warning | W5 | no test fails; the call xfails of `152C 152T` and `152C 152A` stay red |
    | two bases: both refused | W6 | `keep_the_variant[152T 152C]` and `[152A 152C]` fail: `'H' == 'H+152'` |
    | two bases: a mixed site in one order only | W7 | `keep_the_variant[152A 152C]` fails |
    | two bases: a mixed site (lower case and `D` right) | G1 | `keep_the_variant[152T 152C]` and `[152A 152C]` fail |
    | a deletion wins over a base (R-293) | G3 | no test fails; the call xfails of `152C 152d` and `152d 152C` stay red |
    | the rCRS base wins over a variant | G4 | `keep_the_variant[152T 152C]` fails |
    | a transversion wins over a transition | G5 | `keep_the_variant[152A 152C]` fails |
    | no warning for two bases | G6 | no test fails; the 6 warning xfails stay red |

    G2, the decisions as ruled, turns the 22 xfails of those decisions green. It is a
    stand-in, not the fix: it takes "the base the tree knows" to be the transition; it
    drops the other token, so the three passing `list_the_other` tests fail under it and the
    fourth stays red; and it writes no text, so the two xfails on the text of a lower-case
    transversion stay red.
  - **The strict xfails, conversely.** 233: 86 in the forms, 88 in the examples, 59 for
    `--notation`. Each fails today on the value in its row, not on a bare "not equal"
    (`--runxfail`). The forms: `'H2a5b' == 'H2a5b1'` for the four spellings of gap 1, `'H40' ==
    'H40a'` for the three of gap 2, `'M37' == 'M37+152+151'`, `'M30' == 'M30a'`, `'J2a1a1' ==
    'J2a1a1a'`, `'H' == 'H+152'` (`152C 152T`, `152C 152A`, `152C 152d`, `152d 152C`), `'H40a' == 'H40'` and
    `'16191.1C' in []` (gap 10), `'4763A' in` and `'EMPOP' in` what the CLI says; `['HSD_SKIPPED_POLYS'] == []` 11 times and `==
    ['HOTSPOT_VARIANT']` 4 times; lower case `'H1' == 'H'`, `'H+152' == 'H'`, `'H40a' == 'H40'`,
    `0.99994 == 0.99988`, `[] == ['HSD_LOWER_CASE']`; `[] == ['HSD_CAPITAL_D']`; `[] ==
    ['HSD_TWO_BASES']`; `[] == ['HSD_SKIPPED_POLYS']` for the base written first and
    `5752.2A`, `['3010G'] == []`; the FASTA records `'U4a' == 'U4a2'`, `['310d'] == ['315d']`,
    `['16188.1C'] == []` and the like. The examples: the two lists, as `['16189C', '16192.1T']
    == ['16189C', '16191.1C', '16192T']`, and the two calls, as `'H2a2a1' == 'R'`. The option:
    all 59 on the option's absence (click's "No such option '--notation'", or a text that
    does not name it). Under the
    planted changes, 95 pass under a fix or stand-in (X1 11, X2 3, H26 7, H27 2, G2 22, N1
    those 22 and the option's 59) and 81 only under some fault, with passing tests failing
    beside them; 57 under none: 44 of the examples' lists, which need the alignment code, and
    13 on a warning, a call or a text that no plant writes. An xfail asserts one field, so a
    fault can turn one green for the wrong reason (H28, which drops the last position of a
    range, makes the "not a covered position" xfails pass; a mistyped example made four pass
    until the table was checked against the sample the supplement prints). That is why each
    gap row carries several expectations. The three open questions of the first pass are
    decided, and their tests now assert the decision, each a call from the tree and Haplogrep
    3's run and a warning code of its own. The FASTA rows do not compare with eveHap's reading
    of an HSD line alone: the variants listed are compared with the published alignment
    (Bandelt 2008 Tables 1 and 3, Huber 2018 3.1, the SWGDAM examples), each named in the row,
    and the call with the tree's node, or for the examples with the line's call, beside the
    two variant tests.
  - **What the bundled trees cannot separate.** The hotspot length variants (row 15), by
    haplogroup. The placement of an insertion or deletion on a node that carries it (rows 13,
    14): the match forgives it, so only H's `extra_mutations` shows it. An inherited deletion,
    by call (row 12). _Corrected (review of stage 1c):_ a multi-base insertion can be told by
    call, on L1b1a16*, which is L1b1a16 with `8289.1C 8289.2C` and nothing else; rows 11 use
    `missing_mutations`, which catches a lost or reversed base, and a row on that node is a
    follow-up. `N` against a position outside the range
    (row 8), by anything. `score` and `quality`, for want of an independent value. Not tested
    here because no single fault in the reader breaks them: the order of tokens at different
    positions, a header line, a comment line, a trailing tab, CR LF. Only the rCRS tree is used;
    `rsrs`, `rcrs17` and `mitoleaf` are not.
  - **What each xfail that nothing in today's reader turns green will assert.** The option
    does not exist, so today every `--notation` test fails on its absence. Each was therefore
    run against a stand-in option planted in the scratch copy (N1: a `--notation` choice in
    `cli.py`, the three readings in `hsd.py`, `notation=` in the options text), under which
    all 59 pass with the 22 xfails of the decisions, and then against wrong variants of it:

    | Test (`tests/test_empop_notation_option.py`) | Exact value asserted | Wrong variant that leaves it red |
    |---|---|---|
    | `phylotree_notation_calls_as_haplogrep_does` | `haplogroup ==` `H1am` (`4763a`), `H1` (`3010a`), `H+152` (`152c`, `152C 152d`, `152d 152C`), `H40a` (`5752.1a`), `H2a5b` (`249a`), `H2a5b1` (`249D`, `249d`) | N2 modes swapped; N6 a transition unclear; N12 an insertion unknown |
    | `phylotree_notation_covers_the_position` | `coverage_fraction == 0.99994` for all nine | N2; N6 |
    | `phylotree_notation_gives_no_warning` | `warnings == []` for the seven single tokens | N2; N7 warns as the default (`249D` only: the stand-in's phylotree branch never reaches the lower-case warning) |
    | `phylotree_notation_warns_of_two_tokens` | `warnings == ['HSD_TWO_BASES']` for the two pairs | N14 |
    | `empop_notation_leaves_the_sample_its_node` | `haplogroup ==` `H1`, `H`, `H`, `H40`, `H2a5b`, `H2a5b`, `H2a5b`, `H`, `H` | N2; N3 transversion firm; N4 `D` a deletion; N5 `d` a deletion; N10 a base kept beside a deletion |
    | `empop_notation_does_not_cover_the_position` | `coverage_fraction == 0.99988`; `0.99994` for `5752.1a` | N2; N3; N4; N5; N10 |
    | `empop_notation_scores_no_firm_variant` | the firm token (`4763A`, `3010A`, `152C`, `5752.1A`, `249d`) in neither list | N3; N4; N5; N10 |
    | `empop_notation_reports_a_capital_d_as_a_g_or_t` | `mixed_site_list == [(249, 'AGT')]` | N4; N13 a mixture with a gap |
    | `the_options_column_names_the_notation` | `notation=phylotree`, `notation=empop` among the `;`-separated options | N8 |
    | `the_warning_with_no_option_names_the_option` | `--notation` in what the CLI says of the token file | N11 |
    | `the_option_is_refused_for_an_input_that_is_not_hsd` | `HSD` in the message, for a FASTA | N9 |

    Weak, and said plainly: the last two assert a word, not a sentence (the texts are not
    written; step 11's table of sentences and claims is where each is held to its
    behaviour); "scores no firm variant" is an absence, and stands beside the call and the
    coverage for that reason; "no warning" under `phylotree` is asserted for nine rows, not
    for every token a file may hold; and nothing asserts what `--notation empop` warns or
    says beyond the options column. The 88 xfails on SWGDAM's examples assert equality with
    the published list (`sorted(found + extra) ==` the motif and the example's tokens, less
    Haplogrep's hotspots) and one call for the sequence and the line: a reader that gives
    any other alignment leaves them red, and the faults in the FASTA reader that turn some
    green (F5, F6) break passing tests beside them. The gap 10 pair asserts `'H40'` and
    `'16191.1C' in extra_mutations`; the text xfails of the transversion assert two words,
    and are weak as the two above are.
  - **Fixture trees.** `tests/test_empop_notation.py` uses no fixture tree. Of the five HSD
    test files under `tests/test_adapters/`, four assert the profile and no call. The fifth,
    `test_hsd_code_deletion_placement.py`, has five tests on the bundled tree and two on a
    three-node JSON tree (X `73G 16223T`, X1 `263G 249d`, Y). That tree holds the nodes its
    two tests ask about (X1's `249d` beside a code at 248; X's `16223T` beside `16222d`), and
    both also assert the variant lists near the position, not the call alone. They were left
    as they are.
  - **Found on the way** (stage 1c, all strict xfails): the FASTA reader makes wrong calls in the
    C tracts and the AC repeat, not only other spellings (gap 6, A39): U4a2 with `315d` is
    `U4a`, M30a with `523d 524d` is `M30`, X2b+226+16192 with `16191.1C` is `X2b+226`, and
    H1+16189 with `16193.1C` lists `16188.1C` with no `HOTSPOT_VARIANT`. `A3010A` is read as
    the rCRS base and `5752.2A` alone as `5752.1A`, each without a warning (gap 5). The HSD
    reader changes a line written as published: `16191.1C 16192T` is listed as `16192T
    16193.1C` (step 7).
  - **Plan**, to the owner's decisions of 2027-01-01. Nothing below is built: this stage is
    tests. The fixes come after `hsd-speed` lands. Gaps 1 to 4 are B21's and are worked there,
    as one change to the HSD reader; 6 is A39's; the rest stay here. The warning codes are
    proposed names, which the tests assert from three constants in
    `tests/empop_notation_forms.py`.
    1. **Deletions with `-` or with a base** (`249-`, `A249-`, `249delA`, `A249del`, and one
       token for each position, `8281-`): read as deletions. Merge into B21, which names `249-`
       and `8281-`; B23 adds the three spellings with a base (the base must be the rCRS
       base). Moves a call only on a line that uses them, from refused to counted.
    2. **EMPOP's insertion spellings** (`-315.1C`, `315+C`, `309+CC`): read. Merge into B21
       (it names `-315.1C`). Moves calls as gap 1 does.
    3. **Lower case, by the split rule (R-284).** The rCRS base (`249a`) or a transition from it
       (`152c`, `3010a`) in lower case: unclear, the position not covered, not scored,
       `HSD_LOWER_CASE`. An inserted base in lower case (`315.1c`, `5752.1a`): the insertion
       is unknown and not scored, with `HSD_LOWER_CASE`, and its anchor stays observed, as
       for an inserted `N` today (`tests/test_adapters/test_inserted_n.py`). A lower-case transversion (`4763a`,
       `16318t`): firm, with `HSD_LOWER_CASE` and a text on stderr naming both readings (the tests ask
       the text for `4763A` and for EMPOP). A letter-first
       token (`c299`) is the rCRS base in lower case: unclear. Merge into B21. **Moves calls**
       on an HSD file with a lower-case transition or insertion (today firm). Use one table of
       symbols with A43, which reads the same letters in a motif; keep the two tasks apart.
    4. **The reference form** (`T152`): the rCRS base, checked against the rCRS; no
       difference. Merge into B21 (widened there). The position becomes observed.
    5. **Contradictions.** Two tokens at one position (R-286, R-293), whether the other is
       the rCRS base, another base or a deletion: the tree's variant is scored whatever the
       order, with `HSD_TWO_BASES`; today the last base wins and a deletion wins over a base,
       so `152C 152T`, `152C 152A` and `152C 152d` in either order are `H`. The behaviour
       pinned is Haplogrep's: the variant the tree knows is scored, and the other token is
       listed as private (`152A` or `152d` in `extra_mutations`). **The fix needs a design
       for it:** eveHap's profile holds one observation a position, and the reader does not
       know the tree, so which of two bases is "the one the tree knows" and where the other
       is kept are to be designed (the tests use one base the tree has and one it has not;
       whether the rCRS base `152T` is listed is left to that design and not asserted). A base beside a code (`152C 152Y`) is a mixed site
       already, in both orders (`tests/test_adapters/test_hsd_ambiguity.py`), and stays
       one. Refused aloud, as `3010A/G` is: a base before the position that
       is not the rCRS base (`A3010G`, `A3010A`) and an insertion numbered from 2 (`5752.2A`
       alone). Stays in B23. Moves a call only on such a line.
    6. **The FASTA reader writes the phylogenetic alignment in the length-variant regions**:
       303-315, 16180-16193, 568-573, the AC repeat, and 50-70, with Huber 2018 3.1's exception
       for a lineage with its own pattern there (M39, whose full motif already reads correctly
       from a FASTA). Merge into A39, with A38 (`16189d`): one fix, the ISFG rules as the
       specification and **SWGDAM's 36 examples as the acceptance list**
       (`tests/test_empop_notation_examples.py`: each on the bare rCRS, on H and on U, which
       has `73G`). Today 23 of the 36 list other variants on the bare rCRS and on H, 22 on U;
       11 change the call on the bare rCRS and none on H or U (the challenge found 14, 16 and
       22 on 74 other backgrounds). Example 17 is read wrongly only with `73G`, 18 and 23 only
       without. **Moves calls and lowers scores** (see the correction under the audit); A39
       already asks for the golden set, the simulation and the owner's rule.
    7. **An HSD line written another way is re-aligned** in those regions, with the code of
       gap 6. **Moves calls** on HSD files not written
       phylogenetically; list them on the HSD fixtures and the golden set.
       _Moved (owner, 2027-01-01, R-306):_ to B25, a point release. 2.0.0 warns instead
       (`HSD_UNALIGNED_INDEL`, below).
    8. Say in `docs/inputs.md` and `classify.md` which notation HSD input follows, and link
       the page of step 11 (B21 asks for the first). Say there, in the skill and in the
       guidance that the output is not an EMPOP profile and how to get one (R-287; the
       reference's recipe is corrected in this stage).
    9. **A capital `D` warns (R-285).** `249D` and `249d` are both a deletion; `D` carries
       `HSD_CAPITAL_D` (ISFG and EMPOP read it as A, G or T), `d` nothing. No call moves.
    10. **`--notation phylotree|empop` for HSD input (R-292), in 2.0.0.** With no option the
        rules of steps 3, 5 and 9 hold, and each of their warnings names the option that
        settles the reading. `--notation phylotree`: the PhyloTree and Haplogrep reading
        throughout (lower case is the base, transition or transversion; `d` and `D` a
        deletion), with no convention warning. `--notation empop`: the ISFG and EMPOP reading
        throughout (lower case a mixture that includes a deletion; `D` A, G or T; `d` that or a
        deletion): all unclear, nothing guessed, and the output says which convention was
        applied. A base and a deletion at one position (R-293): kept both, with
        `HSD_TWO_BASES`, with no option and under `phylotree`; under `empop` unclear and not
        scored, as `152c` is. Under `phylotree` the two-tokens warning stays and the
        convention warnings (lower case, capital `D`) are silent: a contradicting pair is not
        a matter of convention. That follows from R-292 and R-293 (lead, 2027-01-01): what
        the owner said yes to was "`152C 152d` keeps both with the warning by default and
        under `--notation phylotree`". Given with an input that is not HSD it is a
        usage error naming HSD (exit 2),
        as `--root` is for a tree that is not XML and `--top-n` for output that lists no
        alternatives: the CLI's existing pattern, so nothing else is proposed. The `options`
        column carries `notation=`, so two runs differ visibly; the design proposes no entry
        when the option is not given, as `root` and `callable_bed` are recorded
        (`docs/design/hsd-notation.md`, question 8). Tests:
        `tests/test_empop_notation_option.py`, strict xfails that fail today on "No such
        option". Under `phylotree` a lower-case transition and a lower-case insertion are firm
        too, as Haplogrep 3.3.2 calls them (`3010a` `H1`, `152c` `H+152`, `5752.1a` `H40a`).
        That follows from R-292, not from words of the owner's: what the lead put to her and
        she accepted was "the PhyloTree reading applies throughout, with no warning" (lead,
        2027-01-01).
    11. **Guidance in the output (R-285).** Where eveHap's reading of a token depends on the
        convention (lower case, `D`, two tokens at one position, the spelling of the
        length-variant regions, output that is not an EMPOP profile), the output says what was
        read, what the other convention would mean, and where to read more. Planned, not
        built; it stays in 2.0.0 (R-298). The sentences, when each is said, its anchor on
        the page and the tests that hold each are in `docs/design/hsd-notation.md`, "The
        guidance in the output". Design:
        - **One page.** `docs/notation.md`, linked as
          `https://github.com/trianglegrrl/eveHap/blob/vVERSION/docs/notation.md`, the page
          of the tagged version that prints the link, built from the package's version, so a
          release candidate's link resolves as soon as its tag exists (the lead, from the
          review; a link to `main` is dead until the merge). It becomes the one source. The skill's
          `evehap/skill/empop-notation.md` must be in the package (the skill is read offline),
          so it is generated from the page by a script, and a test fails when the two differ,
          as `THIRDPARTY-LICENSES` is kept: two files, one text, no drift.
        - **Where the text goes.** The code in `warnings` (TSV and JSON), which is the
          machine-readable part and is already a stable column. The sentence on stderr, once a
          file for each code, by the route `HSD_SKIPPED_POLYS` already uses for its note, and
          so under `-q` too, as every warning is (an earlier draft of this step said "not
          under `-q`", against the CLI's rule that errors and warnings are still printed;
          `docs/design/hsd-notation.md`, question 6). The one-line meaning of each code in
          `docs/outputs.md`, which a test
          already holds to the program. No new TSV column and no prose in a JSON row: a list
          of rows has no place for a once-a-file text, and the columns stay as they are.
        - **Each sentence is tested against the behaviour it describes.** The texts live in one
          table, each entry with its code, its sentence, and the claim as data: a token, a
          node of the bundled tree and the call or field the sentence promises. One test runs
          every claim through the CLI, so "read as a deletion" fails if the reader stops; one
          fails for a text with no claim.
        - **Stable output.** The codes are in every row that earns them; the TSV header and
          the JSON keys do not change.
    The design of steps 1 to 5 and 9 to 12, written before any package code, is
    `docs/design/hsd-notation.md` (2027-01-01): how two tokens are held, the fit with R20,
    R22 and R28, the texts, the calls that move (0 of 2,534 on the 1000 Genomes HSD file),
    the speed, the guidance sentences and the order of commits. Its first draft (78f0081)
    was reviewed and the review challenged (1 finding held, 4 corrected, 0 wrong, 0 not
    required, 1 added); draft 2 makes the challenge's 16 changes and is what is built:
    - The other states of a position written twice are held on the observation
      (`AlleleObservation`), not on the profile, and a deletion run that touches such a
      position is not moved. Keeping both as a set the tree scores was confirmed: 9,854
      pairs at one position, none dependent on order, none scored above both tokens.
    - A firm token beside an unclear one leaves the position unclear, with the alleles of
      the unclear tokens joined. Lower-case codes (`152r`) include the deletion under
      `--notation empop`. A `d` range under `empop` is refused aloud.
    - The sentence for two tokens names the sample and its tokens; the sentence for an
      indel stored elsewhere is left to the alignment task.
    - None of the design's eleven questions went to the owner: the lead's decisions from
      the review, with what settles each, are in the design ("Decisions from the review").
      They are not the owner's words.
    - _Told to the owner by the lead, 2027-01-01; she may reverse each:_ two different
      inserted bases at one place (`5752.1A 5752.1C`) are refused aloud, since Haplogrep
      3.3.2 crashes on the file and there is no call of its to match; `152C 152T` scores
      `152C` and the warning names `152T`, which is not listed as a mutation (the rCRS
      base is no difference); `--notation empop` ships only together with B21's spellings
      (`249-`, `-315.1C`, `T152`), so steps 1, 2 and 4 are part of this build.
    12. **Gap 10: an insertion beside a listed substitution is stored as another sequence.**
        The HSD reader moves an insertion 3' along the rCRS, not along the sample, and so
        past a substitution the line lists: `16191.1C 16192T` (Bandelt 2008 Table 1; SWGDAM
        examples 1, 2 and 13) is stored at 16193, and H40 with `5748.1A 5750G` is called
        `H40a` (Haplogrep 3.3.2 and eveHap's own FASTA reader: `H40`). The guideline places
        an indel 3' "unless the phylogeny suggests otherwise"; it never allows a different
        sequence. Cause: `add_insertion` (`evehap/core/profile.py`) and `_by_stored_anchor`
        (`evehap/adapters/hsd.py`); a deletion already stops at a listed variant. The FASTA
        row `X2b+226+16192+16191.1C` stores through the same function
        (`evehap/adapters/fasta_columns.py`), so it stays red after the alignment fix of gap
        6 alone. Found by stage 1c and its review. Stays in B23. **Moves calls** (the H40
        line today); list every moved call on the HSD fixtures, the golden set and the
        simulation when it is fixed.
  - **Two tokens at one position, measured** (Haplogrep 3.3.2, tree `phylotree-fu-rcrs@1.3`,
    each line on H's motif through its CLI, 2027-01-01; eveHap at `f55e6fb`):

    | Tokens | Haplogrep 3.3.2 | eveHap today |
    |---|---|---|
    | `152C` | `H+152`, nothing left over | `H+152` |
    | `152C 152T`, `152T 152C` (variant and rCRS base) | `H+152`; `152T` a private mutation, either order | `H`; `H+152`: the last token wins, no warning |
    | `152C 152A`, `152A 152C` (two bases, neither the rCRS's) | `H+152`; `152A` a private mutation, either order | `H` with `152A` left over; `H+152` |
    | `152C 152d`, `152d 152C` (a base and a deletion) | `H+152`; `152d` a private mutation, either order | `H` with `152d` left over, either order |
    | `152C 152Y`, `152Y 152C` | `H+152`; `152Y` a private mutation | `H`, `AMBIGUOUS_BASE`, either order |
    | `152C 152C` | `H+152`, quality 0.9916; the second `152C` a private mutation | `H+152` |
    | `3010A 3010G`, `3010G 3010A` | `H1`; `3010G` a private mutation | `H`; `H1` |

    Haplogrep keeps every token: the one the tree knows is scored and the other is listed as
    private, at no cost to the quality. eveHap's profile holds one observation a position, so
    for it "keep both" is: the tree's variant is scored, and the row warns. The tests assert
    the call itself, `H+152`, for the first three pairs in both orders, with
    `HSD_TWO_BASES`; "the same call in both orders" would pass with both tokens refused.
    Settled after the hand-back of the first pass: two bases of which neither is the rCRS's
    are covered by R-286 (the review's challenge); a base and a deletion by R-293; a base
    beside a code is not a contradiction but a mixed site, as today.
  - **Questions for the owner:** the four of stage 1 are decided (R-284 to R-287, at the head
    of this task). What stage 1 wrote under question 2 is corrected: SAM 2 does not read `d`
    and `D` as a deletion. Huber 2018 2.2 lists both among the ambiguous symbols, and 2.1
    only reads the `d` of one GenBank record as a deletion; mitoLEAF converts a capital `D`
    only.
  _Progress (empop-notation, 2027-01-01):_ the reader is built as `docs/design/hsd-notation.md`
  designs it, in eight commits (34106a7 to acb6206) and two of tests after them: the page
  `docs/notation.md` with its copy in the skill; malformed tokens refused aloud with the
  reason; an insertion not moved past a listed position; two tokens at one position both
  kept (`AlleleObservation.other_states`, `HSD_TWO_BASES`); the lower-case rule
  (`HSD_LOWER_CASE`); `D` (`HSD_CAPITAL_D`); `--notation phylotree|empop`; B21's spellings.
  128 expected failures turned green (8, 11, 11, 16, 1, 59 and 22 by commit), and none
  that was not meant to. **105 stay red, which is why the task is not ticked:** 99 of gap 6
  (a FASTA record is not read as the published alignment; merged into A39) and 6 of gap 7
  (an HSD line that writes an indel at another place of a repeat than the tree does is not
  re-aligned: `513d 514d` on M30a, `310.1T` on J2a1a1a, `151d 152.1C` on M37+152+151,
  `456.1T` on H5'36; plan step 7 of this task, moved to B25, a point release, by R-306:
  their xfail reason names B25, 2.0.0 warns of such a line, and the warning makes two
  more of gap 7 red until then, 107 in all). So A39 alone
  does not turn all 105 green. Checked on the laptop at the head against 21e6e63, row by
  row on every field but provenance: 1000 Genomes as HSD, 2,534 rows, 0 differ on each of
  `rcrs`, `rsrs`, `rcrs17` and a mitoLeaf tree; the same without `3107`, 0 of 2,534; the
  fixture, 0 of 4; Haplogrep 3's examples, 0 of 120; a local set of 130, 2 differ, both in
  `warnings` alone (`16183C 16183d` now carries `HSD_TWO_BASES`). 3,000 random lines with
  tokens that contradict each other, each in both orders, under no option, `empop` and
  `phylotree`, on `rcrs` and the mitoLeaf tree: 0 of 18,000 pairs depend on the order, no
  error row. `--workers 1` and `4` give the same bytes, and both scorers the same rows. The
  2,534 rows take 9.6 to 9.7 s before and after. 185 planted faults, the design's wrong
  builds among them: at least one test fails under each but three, of which two change
  nothing in the built code and one did not take; every passing test of the notation files
  fails under at least one. The fast tier passes with 2 workers.
  _After the build's review (empop-notation, 2027-01-01, 4e75c50 to 467445b):_ four fixes,
  each test first. (1) A lower-case inserted base after `ins` in any case (`5752Insa`)
  follows the lower-case rule; it was firm and silent, H40 called H40a. The same pattern
  no longer takes 46 s on a corrupt token of 128,000 letters. (2) A deletion range with a
  space in it (`8281- 8289d`) is refused aloud, both tokens, its span unobserved: a dash
  with no base before it, directly followed by a deletion written with `d` or `del` 2 to 8
  positions on. 9 is the longest deleted run of the tree, so `249- 290d 291d` (C1) and
  `523- 524d` read as before, and a split range longer than 9 is not detected. The rule
  reads the tokens in the order written: `8289d 8281-` is two deletions. (3) Two tokens at
  3107 carry `HSD_TWO_BASES` with a sentence that is true there: neither is read. (4) The
  note of a skipped token quotes it as the line writes it (`5752.2a`, not `5752.2N`).
  Proved again at the head against 21e6e63: 0 of 2,534 rows differ on each of the four
  trees, the 130-row set differs in the same 2 rows' `warnings`, the random lines, the
  workers and the two scorers as above; 68 planted faults on the changed lines, a test
  fails under each.
  _Progress (empop-notation-stack, 2027-01-02):_ B23 is put on the depth rule (A42) and
  R29, at 3545be0. One thing decided where they meet: a position an HSD line writes with
  two tokens is one variant of the sample if either token is not the rCRS's base,
  whichever is written first, as the row lists it (R-286, R-293). `get_variants` and the
  profile's facts already read it so; `differences_from` (`evehap/core/backoff.py`), which
  the depth rule's "nearer the reference" test and the root's distance limit count by,
  read the observation's own state alone, so `249A 249d` (the reference's base and a
  deletion) was no difference and `150T 150C` was one. It is one for both now, and once a
  position. `tests/test_hsd_two_tokens_depth_rule.py`: on the rCRS with `5459T`, which the
  depth rule backs off to L3 (H2a2a1 with `249d` or `150T`, which the tree has), the call
  is the same in either order of the two tokens.
  _Corrected (PR 37's review, 2027-01-02):_ the count does not decide the call on that
  line. The two lines it decides are in the same file: the root's motif with 33 private
  transitions and a `<ref> <pos>d` pair is no call, ROOT_TOO_DISTANT (the pair's position
  is the 34th difference; mt-MRCA if it is not counted), and `3010A 4769G 8803G 8860G
  15326G 249A 249d` is the call of the line with `249d` alone, H1c5 (H1 if not counted).
- [ ] **B24** An export in EMPOP's notation _(owner, 2027-01-01, R-287: "Keep; export after the fix (Recommended)")_  
  Not worked. Moved to a point release (owner, 2027-01-01, R-298: "Export and wheel move;
  guidance stays"; R-299 leaves the export out of 2.0.0's EMPOP scope). eveHap's output is
  not an EMPOP profile: its lists leave out the
  length variants PhyloTree does not use and `16519C`, and EMPOP reads a position inside the
  range that is not listed as the rCRS base (B23). Write the sample's whole profile in
  EMPOP's notation (`DEL`, one token for each inserted base, capital IUPAC codes for mixed
  sites, lower case for a mixture with a gap, the range), as its own output or file. Depends
  on the alignment fix of A38, A39 and B23's gap 6: until a FASTA is read as the published
  alignment, an export would print the wrong spelling in the length-variant regions.
  Expected values from EMPOP's example file and the SWGDAM examples; prove by a round trip
  through B23's HSD reading under `--notation empop`.
  _A39 built (fasta-alignment, 2027-01-02):_ 98 of the 100 gap 6 expected failures pass
  and are plain tests; 10 stay strict xfails, all naming B25 (the 8 of gap 7 and the name
  of H5'36's `455.1T`).

- [ ] **B25** An HSD line written another way than the tree is re-aligned _(owner, 2027-01-01, R-306: "Warn only in 2.0.0"; B23's gap 7)_  
  Not worked. A point release. An HSD line whose insertion or deletion is the same bases as
  another spelling the tree has is read as written in 2.0.0, with `HSD_UNALIGNED_INDEL`
  (B23). Re-align it: read `513d 514d` as M30a's `513A 523d 524d`, `310.1T` as `311T
  315.1C`, `151d 152.1C` as `151T 152C`, `16183d 16189C 16193.1C` as `16183C 16189C`. With
  the alignment fix for FASTA (A38, A39, B23's gap 6), so that one code places a length
  variant for both readers. **Moves calls.** To settle in its design: which spelling is
  taken when the tree's gives up a mutation the line has (`309.1CT 310C` for `309.1C
  315.1C`, which loses `310C`) or when two of the tree's spellings have as few differences;
  the lines the warning leaves in silence because no node carries the published spelling
  (`16183d 16189C`, `56.1A`, `310.1T 315.1C`); and how an insertion is named in
  `extra_mutations` where the tree writes `456T 456.1T` (R8b2) and Huber 2018 `455.1T 456T`.
  The acceptance list is the gap 7 rows of `tests/empop_notation_forms.py`: eight strict
  xfails that name this task, the six B23 counts and two the warning adds (M37+152+151
  and H1+16189 carry `HSD_UNALIGNED_INDEL` until they are re-aligned, so 107 stay red, and
  108 on the depth rule, where example 16 on H is one more of gap 6); the warning's tests (`tests/test_hsd_unaligned.py`) then assert no
  code on those lines. On the 1000 Genomes HSD file one row of 2,534 is such a line
  (HG01842, `513d 514d`, F1a1a either way); that file has no insertion token.
  _From A39's build (2027-01-02):_ a FASTA is now re-spelled and an HSD line is not, so
  an HSD file an aligner wrote can differ from its FASTA: `kg2534.hsd` against its FASTA
  goes from 0 rows differing to 20 on `rcrs` (2 calls, HG04209 and NA19654). The function
  to turn on for HSD is `evehap.core.length_variants.respelled`; it takes any profile.
  Two things for this task's design. The warning fires on a line written as published:
  17 of 2,289 complete GenBank records as HSD lines in the new spelling carry
  `HSD_UNALIGNED_INDEL`, 12 C at 303-315 written `310C 315d` (SWGDAM's example 27) being
  told "315d is read where the tree writes the same bases as 309d". And the two gap 6
  expected failures left are the name of an insertion beside a substitution (`456T
  456.1T` printed for `455.1T 456T`), on every format.
  _From the combined review (2027-01-02):_ the warning is silent on lines that lose their
  call. Of the tree's own indels moved to another placement of the same bases: 4 of 1,187
  with no more differences than the tree's spelling, 57 of 2,806 with up to 2 more, 45 of
  2,488 motifs with a hotspot length variant. Those were counted before B23 was put on the
  depth rule (A42); on it, with the review's scripts run again at the stack's head, they
  are 0, 32 and 28 (B4d3 and R24 keep their call as complete sequences), and the warned
  lines stay 0, 299 and 377. The two widenings were not measured again; their numbers
  below are from before the depth rule. Two widenings measured, neither made in
  2.0.0: allowing a spelling that gives up a state the line has (the 4 are B4d3 and R24
  with `16185d 16186T` for `16185T 16193d`, which gives up `16186T`) cuts the silent
  losses from 57 to 26 and from 45 to 6 and catches the 4, and adds 159 warnings, 70 of
  them on lost calls, none on the 1000 Genomes file or the 1,611 motifs with an indel; it
  reverses a rule the design chose. A reach of 14 for 12 catches 10 more of the 57 and
  none of the 4. `568.1T` on V27 (for `569T 573.1C`) is called V with no code: the tree
  writes 573's insertion with no stated length, which is not offered as a spelling.
- [x] **B26** A VCF compressed with plain gzip is read, where it was called a bug of eveHap's _(lead, 2027-01-02; found by R17's build on 2026-12-31, present on its base)_  
  A `.vcf.gz` written by `gzip` rather than `bgzip` got one failed row and exit 1 with
  "unexpected error NotImplementedError: seek not implemented in files compressed by method
  1 (a bug in eveHap; please report it with what evehap --debug prints)". Those are pysam's
  words (0.24.1: `VariantFile` asks the file its offset on opening, which htslib gives only
  for an uncompressed file or BGZF blocks), raised in `vcf_records._open_vcf` at the first
  open, so before any record is read. No call was wrong and no row was missing: what was
  wrong is the message, which sends a user to report a bug and does not say what to do.
  `docs/inputs.md` lists `.vcf.gz` without saying which compression.
  Reproduced at `3545be0` from the CLI, each with `EVEHAP_VCF=fast` and `reference` and
  `--workers` 1 and 4, 20 runs: a hand-made VCF of 1 sample, of 2 and of 1,100 (three
  units of 512), each compressed with `gzip`; and the first two beside the tabix index of
  their bgzipped copy (tabix will not index a gzip file, so an index can only be left
  over). Every run: the row and the text above, exit 1, and for each file the same bytes
  on stdout and stderr whatever the reader and the worker count. `evehap info` printed
  the same error and exited 1.
  _Done (a41-gzip-vcf, 2027-01-02):_ refused in plain words, not read. `_open_vcf` turns
  pysam's refusal of a file that `vcf_text.is_plain_gzip` finds to be gzip without a BGZF
  block (no `BC` subfield in the first member's extra field) into an `InputError`:
  "FILE: the VCF is compressed with gzip, not bgzip, and cannot be read: a compressed VCF
  is read from bgzip's blocks. Compress it again (gzip -dc FILE | bgzip > bgzipped.vcf.gz)
  or decompress it (gzip -dc FILE > plain.vcf), and classify the file written". It is one
  failed row and exit 1, as any VCF that cannot be opened, from `classify` and `info`. A
  pysam that opens such a file is held to the same refusal after the open (tested with
  pysam's opener replaced), so the result does not turn on the pysam installed. A fault in
  the header is still reported first (a file that is no VCF, a sample named twice): it
  would be there once recompressed. Why refused and not read: every pass over a VCF opens
  it by path through htslib (the sample list, each unit of 512 samples, each worker), so
  reading one would mean a decompressed copy on disk for each run; `--reference` already
  refuses plain gzip and names bgzip (the `--reference` task's progress note of
  2026-12-09). Reading it is a feature the owner can ask for. No call moves: a bgzipped
  VCF of 1,100 samples, base `3545be0` against head, 1,100 rows, same bytes, on both
  readers and 1 and 4 workers. After the fix the 20 runs above give the new row and exit
  1, for each file the same bytes across readers and worker counts.
  `tests/test_vcf_plain_gzip.py` (51 tests; the cases failed first with
  pysam's words in the row); `docs/inputs.md` and the skill's VCF row say bgzip.
  Not run: another pysam than 0.24.1; Linux; a `.bcf` or BAM compressed again with gzip.
  **Owner decision (R-326, 2027-01-02, topic evehap-gzip-vcf):** "we should definitely support
  gzipped VCF." A VCF compressed with plain gzip is to be read, not refused. The refusal
  above (`1be26bf`) is replaced by the build below.
  _(The process and the pipe of the two notes that follow are gone: see "third build"
  at the end of this task. What they say of rows, cuts and layouts still holds.)_
  _Done (a41-gzip-vcf, 2027-01-02, second build):_ a gzip VCF is read through a pipe
  (`evehap/adapters/vcf_gunzip.py`). pysam refuses a gzip file given by its path but reads
  a VCF from a file descriptor without asking its offset, as it reads standard input. So
  `_open_vcf` starts a process of this interpreter (`python -I -c`, the standard library's
  `gzip` alone) that writes the decompressed text to a pipe, and gives pysam the pipe's
  reading end under the file's own name (`_NamedVcf`). **Streamed, no temporary file,
  because no pass seeks:** every pass opens the file anew and reads it from the start
  (the sample list, each batch of 512 samples, each worker, the second read of a gVCF's
  early records), and without an index none of them seeks. So nothing is written to disk
  and there is nothing to keep private or to remove after an error, Ctrl-C or a kill. **A
  process, not a thread:** a thread would need the interpreter's lock to feed a reader
  that may hold it while it waits on the pipe, which rests on pysam letting the lock go
  in each of its versions. An index beside a gzip file is not used (it cannot be: tabix
  does not index gzip), so a stale one changes nothing.
  - **Gzip data that cannot be read.** The process exits 3 and names what gzip raised;
    the file is then one failed row, "the gzip data ends early (the file is cut short)",
    "is damaged" or "has bytes after the compressed data", with `gzip -t`, in the words a
    gzip FASTA gets (H8). Whether the text ended is read off the pipe, not timed. Text
    that stops where a record ends reads well with fewer records, so the exit code is
    asked after every pass that read to the end, and what the pass read is dropped.
    When a pass fails on the text itself, what is left of it is read and dropped (at most
    256 MiB) to learn whether the data was at fault; past that the file's row is pysam's
    own refusal.
  - **Memory.** The process decompresses a piece at a time and stops when the pipe is
    full. 2 GiB of zero bytes in a 9 MB gzip file: "not a VCF or BCF file", exit 1, 1.4 s,
    105 MB at the peak for the whole run. Found on the way and fixed, since a bgzipped or
    plain file met it too: when pysam refuses a file, its text is read again for a sample
    named twice or a record's fault, a line at a time, and a file with no line end was
    held whole (4.8 GB for the 2 GiB). A line of more than 16 MiB now ends that look
    (`vcf_text.LINE_LIMIT`); so a record longer than that is refused without its fault
    being named. zlib's own error for damaged data escaped the same look as "unexpected
    error ... (a bug in eveHap)" and is now caught.
    **Not bounded, and the same for bgzip:** a record of 1 GiB on one line under a sound
    header is held whole by htslib: 2.3 GB at the peak for gzip and for the same file
    bgzipped (4.5 GB bgzipped at `3545be0`). The row is "a VCF record cannot be read".
  - **Nothing left behind.** Tests count the decompressing processes after a run, an
    error and a KeyboardInterrupt (none running) and the files in the temporary directory
    and beside the input (none). From the CLI, a 12 MB gzip VCF interrupted after 5 s by
    SIGINT to its process group, on 1 and 4 workers: exit 130, 1 and 4 decompressing
    processes while it ran, 0 a second later, 0 files in `TMPDIR`.
  - **Proof, from the CLI, head against itself and against `3545be0`.** VCFs of 1, 2 and
    1,100 samples made by hand, and the 1000 Genomes phase 3 chrMT VCF (2,534 samples,
    `ab1a8264...`, fetched from the URL in `validation/results/1kg-phase3/README.md`),
    each bgzipped, gzipped, gzipped in two members, gzipped beside the stale index of its
    bgzipped copy, and uncompressed; both readers (phase 3: the fast one, and the
    reference reader once); `--workers` 1 and 4; 72 `classify` runs, every one exit 0.
    | Compared | Comparisons | Differ |
    |---|---|---|
    | gzip, two-member gzip and gzip with a stale index against bgzip: stdout and stderr | 42 | 0 |
    | Uncompressed against bgzip, but for the file's name | 14 | 0 |
    | `info` on the three gzip forms against bgzip, but for the size | 12 | 0 |
    | Phase 3 on the reference reader: gzip, bgzip and the fast reader's rows | 2,534 rows | 0 |
    | bgzip, `3545be0` against head: 1,100 samples; phase 3 | 1,100; 2,534 rows | 0; 0 |
    Cut, damaged and trailing-bytes copies of the phase 3 file, both readers, 1 and 4
    workers, 12 runs: one failed row each with the words above, exit 1.
  - **Time, laptop, three runs each in turn (s).** bgzip, 1,100 samples: `3545be0` 3.02,
    2.84, 3.19; head 2.79, 3.72, 2.93. bgzip, phase 3: `3545be0` 4.97, 5.28, 5.39; head
    4.36, 4.22, 4.60. gzip, phase 3, head: 4.73, 4.31, 5.19. No slower for bgzip within
    the spread; gzip costs a process start for each pass.
  - **Other places that do not read plain gzip, none changed here:** an HSD file and an
    array export compressed with gzip are not recognised ("cannot tell its format"; with
    `--format`, "not a text file"); a tree file compressed with gzip is refused (exit 3).
    HSD and array exports are text read from start to end, as FASTA is: reading them
    gzipped is B28, for a point release (owner, R-339). `--reference` is no longer an option of `classify` or
    `info` on this branch, so nothing refuses plain gzip there; the Python API's reference
    for a CRAM is opened by `pysam.FastaFile`, which needs bgzip and an index to fetch
    from, and should stay. A callable-regions BED and a FASTA are read gzipped already; a
    damaged gzip BED was not tried.
  - An interpreter with no `sys.executable` (embedded) cannot start the process: the
    file is then refused with the commands that bgzip or decompress it.
  Tests: `tests/test_vcf_plain_gzip.py`, 85 (4 slow), failed first with the refusal; the
  pipe reader was then seen to fail them with the exit code not asked, with the pass's own
  error kept over the gzip fault, and with the pipe's name kept for the file's.
  Not run: another pysam than 0.24.1; Linux; the fast tier and the whole suite.
  _After the review of `1be26bf` (a41-gzip-vcf, 2027-01-02, `c79e782` and the commit after
  it):_ three things, run on Linux (devnuc, Python 3.12, pysam 0.24.1).
  - **The error-site inventory.** `tests/test_error_sites.py` failed at `1be26bf` (1
    test) and at `4d82df4` (5): the second build moved three raise sites into `_opened`.
    The inventory and the three triggers now name it, and a cut gzip VCF is a new trigger
    for `_open_vcf` (`vcf-gzip-cut`). 110 pass. `tests/test_vcf_plain_gzip.py` now holds
    141 tests (4 slow).
  - **A cut or damaged gzip VCF never gives a call.** The review cut a one-sample
    all-sites gzip VCF at 40 points: once decompressed with `gzip -dc`, as the refusal
    advised, 23 classified `ok` and 2 kept the true call. Read by eveHap itself: an
    all-sites VCF of HG02334 made from its 1000 Genomes FASTA record (16,568 records,
    46,980 bytes gzipped, `J2b1a 0.899 medium` whole, the uncompressed file's row), cut
    at 40 even points and 9, 8, 5, 4 and 1 bytes before its end, with its checksum
    inverted, its length inverted, one bit changed half way, and as two members cut 1, 2,
    10 and 500 bytes into the second and 8 and 1 bytes before its end: 54 files, both
    readers, 108 runs, each exit 1 and one failed row that names the gzip data (50 "ends
    early", 3 "is damaged", 1 "has bytes after the compressed data"), none a call. The
    tests hold the same on a hand-made all-sites VCF (15 cuts, checksum, length, 6 cuts
    in a second member).
    **One cut cannot be seen, by eveHap or any tool:** a file of several gzip members
    cut exactly where one ends. Nothing in gzip data says how many members there should
    be, so it is a whole gzip file (`gzip -t` passes it) holding a shorter VCF. The
    HG02334 file as two members with the second one gone (8,000 of its lines) reads `ok`
    as `R2'JT 0.745 medium`, the row its uncompressed first 8,000 lines give. An
    uncompressed VCF cut at a line's end is read the same way.
    A test pins it and `docs/inputs.md` says it. If the first member ends inside a line,
    the cut record is refused ("4 columns where a record needs at least 8"), unless what
    is left of the line is a whole record. Whether a VCF that may be cut and cannot be
    checked should carry a warning is B27, for a point release (owner, R-339).
  - **Gzip is told from bgzip as htslib tells it.** `is_plain_gzip` looked for BGZF's
    subfield `BC` anywhere in the first member's extra field; htslib (probed through
    pysam 0.24.1) takes a member for a BGZF block only if `BC` is the field's first
    subfield. A file with another subfield before `BC` was therefore handed to pysam by
    its path and ended as "a bug in eveHap". `is_plain_gzip` now asks what htslib asks,
    so that file is read through the pipe, and one with a subfield after `BC` is read by
    htslib as before: both give the whole file's row (HG02334, both readers). A member
    whose `BC` subfield holds a wrong block size is BGZF to htslib, which cannot read
    it: "not a VCF or BCF file", as at `3545be0`.
  - **The proof again, on Linux.** The files of the table above: 75 `classify` runs, all
    exit 0; gzip forms against bgzip 45 comparisons, 0 differ; uncompressed against
    bgzip 15, 0 differ; `info` 12, 0 differ; phase 3 on the reference reader gives the
    fast reader's bytes; bgzip at `3545be0` against head, 1,100 and 2,534 rows, 0 differ.
  - **Time (s), devnuc at load 8 to 12 from other work, five runs each in turn, so only
    the spread can be read.** bgzip, 1,100 samples: `3545be0` 10.2, 11.6, 11.9, 11.1,
    11.4; head 10.4, 9.0, 13.6, 13.0, 8.8. bgzip, phase 3: `3545be0` 12.0, 12.8, 14.6,
    17.0, 15.5; head 12.3, 15.3, 18.8, 14.3, 12.9. gzip at head: 1,100 samples 10.6,
    9.0, 9.1, 8.8, 10.6; phase 3 13.3, 12.9, 18.5, 13.5, 11.8. What a bgzipped VCF gained
    is one read of the file's first 64 bytes each time it is opened: 16.5 microseconds,
    measured alone (20,000 calls, three times).
  - **The fast tier, at `c79e782`:** 9,447 passed, 32 skipped, 3 failed, 48 min 31 s on
    2 workers. Two were `test_spoiled_gzip_data_...[damaged]` on each reader: 64 bytes
    inverted half way decompress to the data's end on Linux's zlib ("ends early") and not
    on the Mac's ("is damaged"). The row was right and the test's data was not: it is now
    a second member that starts with a block type no zlib has. The third,
    `tests/test_workers_start.py::test_ctrl_c_leaves_no_file` (a FASTA on 2 workers),
    fails in any job started in the background, as this run was: such a job ignores the
    interrupt the test sends. Run in the foreground it passes, at head and at `3545be0`.
    The fast tier was not run again after the test's data changed. Run at the commit
    after: the 7 test files this task touches or that read its triggers, 507 passed, 1
    skipped; ruff and black clean; mypy 3 errors, in `evehap/workers.py` and
    `tests/test_core/test_state_answers.py`, neither touched here and not compared with
    `3545be0`.
  - **Seen to fail.** With the exit code not asked after a pass that read to its end:
    the cut at a quarter of the data fails on both readers (it falls where a record
    ends), with the test that writes a whole VCF and then reports a cut. With `BC`
    anywhere in the extra field taken for BGZF: the three tests of a subfield before
    `BC` fail, the row being "a bug in eveHap".
  _The decompressing process's exit status (a41-gzip-vcf, 2027-01-02, `07b0f3a`; found by
  the security review of `4d82df4`):_ once the text had ended, any exit code but the gzip
  fault's was taken for a clean end. A process killed for memory or by a signal, one that
  met an I/O error reading the file, or one that did not start, leaves text that stops
  early and may be a VCF that reads well: its samples were called as if the file were
  whole. **Now only exit 0 is a whole file.**
  - The gzip fault (exit 3 with gzip's error named) keeps its words. An I/O error is
    exit 4: "could not be read to its end (Input/output error)". Any other status, or a
    signal, is "could not be decompressed (the decompressing process ended with status 1)"
    or "(... was ended by SIGKILL)"; exit 3 with no error named is said the same way (it
    was "a bug in eveHap", a KeyError). Each is one failed row and exit 1, and nothing
    read from the text is used.
  - **A reader that leaves early is told apart, and is never a file read whole.** When
    a pass closes its end before the text ends (the sample list reads the header alone),
    the run stops the process itself and does not ask its status: what was read is the
    file's start, and every pass that uses records reads to the end and asks. The process
    exits 5 if it finds the pipe closed; the run holds the pipe open until it has asked,
    so 5 at the text's end is an error like any other.
  - The process now runs in a session of its own. Ctrl-C reaches the run's process
    group: without this it could kill the process first, and the run would report a
    fault in the moment before it was interrupted itself. The run stops the process on
    its way out, as before.
  - Tests, failed first with the samples called: a process that writes a whole VCF of
    1,100 samples and is then ended by SIGKILL, by SIGTERM, with status 1, with status 3
    and nothing said, with status 5, and the real code on a file that gives an I/O error
    after the VCF; each on both readers and on 1 and 4 workers (24 cases): exit 1, one
    failed row, its words. Also a process killed from outside by SIGKILL and by SIGTERM
    while the pipe is full, a reader that leaves after the header (no error), and the
    process's session. **The tests were wrong at first on 4 workers:** they changed the
    process's code in the command's own script, which workers do not import, so workers
    read the real file. They now change it in a `sitecustomize` module that every
    interpreter of the run imports, and a control case runs on a cut file with a process
    that exits 0, on 1 and 4 workers: 1,100 calls only if every process read the test's
    text (`d523ebb`).
  - **Run on the VM popmix-fast (44 cores, Python 3.12.3, pysam 0.24.1), not the
    laptop.** Fast tier at `d523ebb`, 10 workers, with the
    interrupt signal given back to the job: 9,487 passed, 32 skipped, 0 failed, 4 min 37 s.
    `tests/test_vcf_plain_gzip.py` with its slow tests: 172 passed. ruff and black clean;
    mypy 3 errors in `evehap/workers.py` and `tests/test_core/test_state_answers.py`, the
    same 3 at `3545be0`. With any status but the gzip fault's taken for a clean end
    again, 22 of the tests fail.
  - **The proof again at `ef19a25`, on the VM** (the code of `d523ebb`; its three
    files' hashes unchanged during the run): 75 `classify` runs, all exit 0; gzip forms
    against bgzip 45 comparisons, 0 differ; uncompressed against bgzip 15, 0 differ;
    `info` 12, 0 differ; phase 3 on the reference reader gives the fast reader's bytes;
    bgzip at `3545be0` against head, 1,100 and 2,534 rows, 0 differ. The cut sweep on
    HG02433 (`L0a1a2 0.990 high` whole): 54 spoiled files, both readers, 108 runs, 0
    calls; cut between two members it reads `ok` as `L0a'b'f'g 0.556 low`, as said above.
  - **Time (s), the VM at load 3 to 7 on 44 cores, three runs each in turn.** bgzip,
    1,100 samples: `3545be0` 6.30, 6.33, 6.33; head 6.13, 6.20, 6.17. bgzip, phase 3:
    `3545be0` 7.98, 7.99, 8.06; head 7.83, 7.79, 7.89. gzip at head: 1,100 samples 6.22,
    6.23, 6.30; phase 3 7.89, 7.88, 7.79. A bgzipped VCF is no slower, and a gzip one
    takes the time of its bgzipped copy.
  - **A41 on the VM:** `kg2534.fasta` on `rcrs`, `3545be0` against `ef19a25`, 2,534 rows,
    32 fields, 0 differ, none warns; the A41 test file, 57 passed.
  _Done (a41-gzip-vcf, 2027-01-02, third build, `3d8904b`): read from an open descriptor,
  the process and the pipe deleted._ Decided by the lead after the review of the second
  build (`/tmp/b26-review/report.md`) and its challenge (`/tmp/b26-challenge/report.md`).
  - **Why.** pysam refuses a gzip VCF given by its path and reads one given as an open
    descriptor, on every pysam eveHap supports (0.21.0 to 0.24.1), and htslib then checks
    each member's checksum and length itself. The challenge: 19,131 cut or bit-flipped
    files on each of pysam 0.21.0, 0.22.1, 0.23.3 and 0.24.1 and 3,794 on macOS, none
    read that gzip refuses; pysam may give thousands of records before it reports a cut
    trailer, and eveHap writes none of them, since a pass's rows are held until the pass
    ends; the same rows as bgzip on both readers and with workers; nothing seeks
    (`fetch` is used only with an index, and a descriptor has none). The process cost
    about 34 ms a file (500 files of 13 records: 21.5 s against 4.5 s bgzipped) and was
    one more thing that could die and be taken for the file's end (the fault `07b0f3a`
    closed). So `evehap/adapters/vcf_gunzip.py` and its tests are deleted.
  - **What it is.** `_open_vcf` opens the path itself and gives pysam the descriptor
    under the file's name (`_NamedVcf`), closing it on the way out. When a read fails the
    file is decompressed once more, at most 256 MiB, to say whether the gzip data "ends
    early", "is damaged" or "has bytes after the compressed data": the words are
    unchanged. A read error of the file system is let through as itself.
  - **pysam says a failed read again when it closes the file**, as a TypeError from
    0.23 on (it takes the descriptor's number for a file name) and a FileNotFoundError
    with an old errno before. With the reviewer's prototype a zero-padded file and a read
    error that happens once ended as "unexpected error TypeError ... (a bug in eveHap)".
    Now: after a block that read without an error, the error at close is the file's
    ("a VCF record cannot be read"); after a block that raised, the block's error stands.
  - **Refused through a descriptor though `gzip -dc` reads them, each one failed row
    and never a call** (`docs/inputs.md` lists them with what to do): zero bytes after
    the gzip data ("the gzip data is followed by zero bytes"); a VCF gzipped twice ("the
    VCF is compressed with gzip twice"), which is also what a bgzipped VCF that lost its
    end and was gzipped again is, the review's open case; a gzip header over about 2,000
    bytes, and on pysam 0.21 only a first member that is empty or a few bytes long ("not
    a VCF or BCF file ..."). Zero padding is known by more than eight zero bytes at the
    file's end, which sound gzip data cannot have.
  - **A wrong call of the second build that this closes** (the challenge's finding 6,
    `/tmp/b26-challenge/nested.py`): a bgzipped VCF cut where a block ends and then
    gzipped is sound gzip data, so the process ended well, and htslib cannot look for
    bgzip's missing last block in a pipe. The samples were called from what was left,
    exit 0: the challenge's one-sample all-sites file, `U5a'b 0.981 high` whole, gave
    `HV+73 0.864 medium`, and `HV+73 0.881 medium` as a gzip file without its second
    member, gzipped; cut at each of its 17 block ends it was called 17 times of 17. No
    release had the second build. Through a descriptor htslib reads no file compressed
    twice, whole or cut, so each is one failed row: "the VCF is compressed with gzip
    twice; decompress it once (gzip -dc FILE > once.vcf.gz) and classify the file
    written". The file written is then judged as itself: a cut bgzip file is refused, and
    a gzip file without its last member is the cut B27 is about. Tests, seen to fail on
    the second build with a call and exit 0: a bgzip file cut between blocks then
    gzipped (one sample; 1,100 samples), a gzip file without its last member then
    gzipped, a sound file gzipped twice; both readers, 1 and 4 workers, and `info`.
    **Closed by neither design:** a file that starts with a plain gzip member and goes on
    in bgzip's blocks, cut between two blocks (the challenge: `HV+73 0.864`). It is a
    gzip file of several members cut between two, B27's case; `docs/inputs.md` says so.
  - **The bomb guard is `vcf_text.LINE_LIMIT`, unchanged**, not the process: the
    challenge measured 2 GiB of zeros refused in 0.6 s at 86 MB through a descriptor.
    Three inputs are bounded by nothing, bgzipped or not, as before: one record of 1 GiB,
    2 GiB of header lines, 2 GiB of short records.
  - **Unchanged:** a file cut exactly between two gzip members reads as the shorter VCF
    (B27); `is_plain_gzip` and htslib's rule for a BGZF block.
  - **Tests.** Kept and passing unchanged: gzip against bgzip and text, the cuts, the
    wrong checksum and length, the members, the layouts, `info`, no file written. Gone:
    the process's (its endings, its session, the pipe, no `sys.executable`). New, failed
    first on the second build, which read these files or called the close's error a bug:
    each refused kind on both readers and 1 and 4 workers; three unusual sound files
    against bgzip; a close that raises TypeError in every process of the run, made in a
    `sitecustomize` module so that workers have it too, with a bgzipped control that is
    called in the same run; no descriptor left open after 5 runs. The error-site
    inventory has `_close` (no trigger: it needs a read that fails once) and a
    zero-padded trigger.
  _Run at `23a87c0`, after the tests of a file compressed twice and the second rebase
  (the VM, load 0 to 15, signals at their default):_ fast tier, 10 workers, 12,049
  passed, 83 skipped, 108 xfailed, 0 failed, 6 min 31 s; `tests/test_vcf_plain_gzip.py`
  with its slow tests, the error sites and the thresholds, 413 passed; ruff and black
  clean; mypy clean on 546 files. The code under `evehap/` is that of `c707ccb`, whose
  proof and timings stand.
  _After the review of the descriptor reader and its challenge (a41-gzip-vcf, 2027-01-02;
  `/tmp/b26-fd-review/report.md`, `/tmp/b26-fd-challenge/report.md`; on `5c10f92`):_ no
  damaged file gave a call on pysam 0.21.0 to 0.24.1 or Python 3.11 to 3.13. Two faults.
  - **A descriptor left open by each gzip file pysam could not open** (gzip holding
    gzip, zeros, a CRAM, a zip, text): pysam copies the descriptor it is given and does
    not close its copy when the open fails. The challenge: 300 such files under a limit
    of 256 open files, and the sound file after them is "cannot be read: Too many open
    files"; on 4 workers it takes 1,100. pysam is now given the descriptor itself
    (`duplicate_filehandle=False`) and closes it with the VCF; when the open fails, the
    descriptor is closed here if it is still the file's (`_variant_file`). No row or
    message changes (the challenge compared stdout and stderr with and without the fix).
    Test: 5 runs over each of five such files, on each reader, leave no descriptor;
    seen to fail with 5 lost in 5 runs.
  - **`GZIP_END_ZEROS` was 8 and is 9.** A sound gzip file whose last member is empty
    ends with nine zero bytes: the last byte of the empty data, the checksum, the length.
    When its VCF was refused for a reason of its own, the row said "followed by zero
    bytes" instead. Test: a REF that is not the rCRS's before an empty last member says
    "was not called against rCRS"; seen to fail. The check stays on the file's end: one
    made by decompressing would stop at 256 MiB.
  - The reason `_close` has no trigger is corrected: no input was found whose error
    shows only when pysam closes the file.
  _Rebased (a41-gzip-vcf, 2027-01-02):_ onto `c7e03d8` (A43's head on the stack), from
  `3545be0`, and then onto `515b789` (two commits of documents more on the stack). The
  commits named in this task and in A41 are named as they are now. Before the first and
  after: `a17a75f` `43b582d`, `d98c108` `1be26bf`, `fa68615` `7daf756`, `d6b43ee` `4d82df4`,
  `699af20` `c79e782`, `3839936` `9804e38`, `4e10230` `ca0e5ce`, `b652809` `07b0f3a`, `a2bc460`
  `0ececb5`, `270f0ac` `ef19a25`, `d089631` `d523ebb`, `b3c65a8` `dc70ea6`, `ffbfa1f` `ff972da`,
  `10ed850` `3d8904b`, `75fb80b` `e1a7d79`.
  Conflicts in `TASKS.md` and `CHANGELOG.md` alone, where the stack and this branch
  added entries at the same place; both are kept. The runs above that name `3545be0`
  as the base were made before the rebase; those after it name `c7e03d8`, and were made
  on the tree the commit had before the second rebase, which added the stack's two
  commits of documents and changed no code.
  _Run after the third build and the rebase (`c707ccb` against `c7e03d8`; the VM popmix-fast,
  44 cores at load 1 to 3, Python 3.12.3, pysam 0.24.1, every job with the interrupt signal
  at its default):_
  - Fast tier, 10 workers: 12,033 passed, 83 skipped, 108 xfailed, 0 failed, 6 min 5 s.
    `tests/test_vcf_plain_gzip.py` with its slow tests, the A41 file, the error sites, the
    thresholds and the plain errors: 486 passed. ruff and black clean; mypy clean on 546
    files (and on `c7e03d8`'s 543).
  - The proof: 75 `classify` runs, all exit 0; gzip, two-member gzip and gzip beside a
    stale index against bgzip, stdout and stderr, 45 comparisons, 0 differ; uncompressed
    against bgzip 15, 0 differ; `info` 12, 0 differ; phase 3 on the reference reader
    gives the fast reader's bytes; bgzip at `c7e03d8` against head, 1,100 and 2,534 rows,
    0 differ.
  - The cut sweep on HG02433 (`L0a1a2 0.990 high` whole, the uncompressed file's row): 54
    cut and damaged files on each reader, 108 runs, each one failed row that names the
    gzip data (50 "ends early", 3 "is damaged", 1 "has bytes after the compressed data"),
    0 calls. Zero bytes after it and the file gzipped twice: one failed row each with the
    new words. Two members, and a first block with another subfield before or after
    `BC`: the whole file's row. Cut between two members: `L0a'b'f'g 0.556 low`, as B27
    says.
  - Time (s), three runs each in turn. bgzip, 1,100 samples: `c7e03d8` 6.38, 6.41, 6.41;
    head 6.37, 6.37, 6.39. bgzip, phase 3: `c7e03d8` 7.89, 7.87, 7.87; head 7.88, 7.85,
    7.93. gzip at head: 6.41, 6.38, 6.37 and 7.81, 7.97, 7.84. 500 files of one sample
    and 8 records in one run, one process: bgzip 4.28, 4.26, 4.26; gzip 4.29, 4.27, 4.28,
    with the same rows. A gzip VCF takes the time of its bgzipped copy.
  - A41: `kg2534.fasta` on `rcrs`, `c7e03d8` against head, 2,534 rows, 32 fields, 0
    differ, none warns.
  - macOS (arm64, Python 3.15.2, pysam 0.24.1), `tests/test_vcf_plain_gzip.py` alone in
    one process, without its slow and 4-worker cases: 152 passed.
  Not run: the whole suite, the simulation; pysam below 0.24.1 on this code (the
  challenge ran its patch, which this code follows, on 0.21.0 to 0.23.3); the 4-worker
  cases on macOS.
- [ ] **B27** Warn on a VCF whose end cannot be checked _(owner, R-339, 2027-01-02; found building B26)_  
  For a point release after 2.0.0, not 2.0.0. **Owner decision (R-339, 2027-01-02):** "Go
  with your recommendations.", in answer to the lead's question on what B26 left open: this
  warning and B28 go to a point release.
  What is known. A gzip file may hold several members, and nothing in it says how many
  there should be: a file cut exactly where one member ends is a whole gzip file to every
  tool (`gzip -t` passes it), and eveHap reads the shorter VCF it holds with status `ok`.
  Measured in B26 on one-sample all-sites VCFs made from 1000 Genomes FASTA records, as
  two members with the second gone (the file's first 8,000 lines): HG02334, `J2b1a
  0.899 medium` whole, is called `R2'JT 0.745 medium`; HG02433, `L0a1a2 0.990 high`
  whole, is called `L0a'b'f'g 0.556 low`. An uncompressed VCF cut at the end of a line is
  read the same way. Every other cut of gzip data is one failed row (B26), and a bgzipped
  file that lost its end is refused, since bgzip ends a file with an empty block.
  `tests/test_vcf_plain_gzip.py::test_a_file_cut_between_two_members_reads_as_the_first_member`
  pins today's behaviour and `docs/inputs.md` says it.
  To decide when built: which files warn. Candidates: a gzip VCF of more than one member;
  any VCF text that does not end with a line end (a cut inside a line that leaves a whole
  record is not refused today). A one-member gzip file and a bgzipped one can be checked
  and need none. A warning, not a refusal: `cat a.vcf.gz b.vcf.gz` is a sound file. It
  moves no call.
- [ ] **B28** Read HSD and consumer-array input compressed with gzip _(owner, R-339, 2027-01-02; found building B26)_  
  For a point release after 2.0.0, not 2.0.0 (owner decision R-339, quoted under B27).
  What is known, at B26's head: an HSD file or an array export compressed with gzip is
  not recognised ("cannot tell its format"), and with `--format` it is "not a text file"
  or not an export; exit 1, no call, so nothing is wrong, only unread. FASTA, a
  callable-regions BED and now VCF are read gzipped. Both formats are text read from
  start to end, so they can be read as a gzip FASTA is (`evehap/adapters/fasta_reading.py`:
  cut or damaged data is one failed row that names `gzip -t`), with the limits B20 set for
  a file that expands greatly. The format is to be told from the decompressed content, as
  for FASTA. Expected of it: the rows of the uncompressed file, byte for byte. Not in
  scope: a tree file compressed with gzip (refused, exit 3).
- [x] **B29** pysam below 0.23.0 misreads malformed VCF records, and the sample is called from what is left _(lead, 2027-01-02; found by the challenge of B26's descriptor reader)_  
  About every VCF, not gzip: uncompressed and bgzipped files on the stack's base and on the
  released 1.3.2 do the same, and gzipped ones on B26's head. eveHap asked for
  `pysam>=0.21.0`. The challenge (`/tmp/b26-fd-challenge/report.md`, its `scripts/recs.py`)
  ran six pysam versions on a one-sample VCF that is `U5a'b 1.000 high` when sound, with
  the five records that decide U5 written badly:
  | The five records have | pysam 0.21.0 | 0.22.0, 0.22.1 | 0.23.0, 0.23.3, 0.24.1 |
  |---|---|---|---|
  | POS `zz`, `-3197` or ` 3197` | `U 1.000 high`, `OUT_OF_RANGE_RECORDS` | failed row | failed row |
  | spaces for tabs, or a NUL byte first | `U 1.000 high`, no warning | `U 1.000 high`, no warning | failed row |
  | a blank or junk line between records | called, line ignored | called, line ignored | failed row |
  htslib 1.17 (pysam 0.21.0) takes the digits a POS starts with and drops the rest: one
  record with POS `3x97` is read as position 3, a variant the sample does not have and
  one it has gone (`U5a'b 0.944 high`, exit 0, no warning). htslib up to 1.19 (pysam
  0.22) reads a line with spaces for tabs as a contig named after the whole line, which
  eveHap passes over as not mtDNA. Nothing is dropped that a count of records would
  show, and checking each line's text on any pysam would mean reading every file twice:
  the requirement is the fix.
  _Done (a41-gzip-vcf, 2027-01-02):_ `pysam>=0.23.0` in `pyproject.toml`,
  `requirements.txt` and `packaging/bioconda/meta.yaml`; the minimum is written nowhere
  else (the pipelines' environments and the skill install eveHap and take its
  requirement; `.github/tool-versions.txt` pins tools, not pysam). **The owner confirmed
  the raise (R-344, 2027-01-02).** Asked "Do you want the minimum raised to
  pysam>=0.23.0 in 2.0.0?" and offered a task to measure noodles after 2.0.0, she said:
  "Yeah, that's great. Uh, if we could add a task and in the meantime, just pin the
  version and move on, that would be great." The lead reads "pin the version" as the
  minimum she was asked about, `pysam>=0.23.0`, not `pysam==0.23.0`: an exact version
  would keep every install off 0.24 and later, which read these files rightly too. The
  task is R31. What it costs (the challenge's table): no Python from 3.11 or platform loses
  its last pysam (0.23.0 has PyPI wheels for 3.11 to 3.13 on Linux and macOS arm64 and is
  on bioconda for 3.11 and 3.12; 0.24.1 covers the rest); a new install takes 0.24.1
  already; an environment that holds pysam at 0.21 or 0.22 must move, and those are the
  ones at risk. 0.23.0's Linux wheels need glibc 2.28.
  Tests, `tests/test_pysam_floor.py`: the sound file is U5a'b, and a letter in POS,
  spaces for tabs and a NUL byte first are each one failed row with no haplogroup, on
  uncompressed, gzipped and bgzipped files and both readers, so a pysam that went back
  to reading them is caught; the three files ask for 0.23.0 or later, and the pysam
  installed is not below it. `docs/inputs.md` loses its row for pysam 0.21.
  **CI tests the floor without a new job:** the Python 3.11 leg of `ci.yml`'s `test` job
  installs `pysam==0.23.0` before its tests (19 jobs, as before); every other job takes
  the newest. A test holds that version to `pyproject.toml`'s. Not seen to run on GitHub:
  nothing is pushed by the builder. `tests/test_reference_option.py` gave pysam its CRAM
  options as text, which 0.23 refuses and 0.24 takes: they are bytes now.
  Run on the VM popmix-fast (Python 3.12.3, signals at their default), this branch with
  B26's commit before it:
  | pysam | Run | Result |
  |---|---|---|
  | 0.24.1 | fast tier, 10 workers | 12,089 passed, 83 skipped, 108 xfailed, 0 failed |
  | 0.24.1 | the gzip file with its slow tests, the floor tests, error sites, thresholds | 453 passed |
  | 0.23.0 | fast tier, 10 workers | 12,089 passed, 83 skipped, 108 xfailed, 0 failed |
  | 0.23.0 | the same four files | 453 passed |
  | 0.23.3 | the same four files | 453 passed |
  | 0.22.1, installed past the requirement | `tests/test_pysam_floor.py` | 13 failed of 28: spaces for tabs and a NUL byte first, each form and reader, are called; the installed version is below the floor. A letter in POS is refused, as the challenge found |
  ruff and black clean, mypy clean on 547 files. bgzip at `515b789` against head: 1,100
  and 2,534 rows, stdout and stderr, 0 differ; gzip at head gives the same bytes.
  **The four `tests/test_error_sites.py` failures the challenge met on pysam 0.23.3 were
  not met here:** the file passes on 0.23.3 (119 passed, alone and among the four files).
  Their cause is not found; the challenge ran Python 3.11 and a copy of the tree, this
  run Python 3.12 and an archive of the commit. CI installs the newest pysam (no pin in
  `.github/tool-versions.txt`), so it never ran 0.23.3.
  Not run: pysam 0.21.0 and 0.22.0 (no Python 3.11 on the VM for 0.21.0; the challenge
  ran both); the floor on Python 3.11, which is what CI's leg will run (the challenge
  ran the fast tier there before these fixes: its one failure and one error were its
  copy's missing link and the CRAM options above); macOS on the floor.
- [ ] **B30** A VCF header with a byte that is not UTF-8 is refused as "a bug in eveHap" _(lead, 2027-01-02; found by the review of B26's descriptor reader)_  
  For a point release after 2.0.0. A sound VCF with one Latin-1 letter in `##source`, a
  Description, a contig or record ID, or a sample name (`José`) gets one failed row,
  "unexpected error UnicodeDecodeError ... (a bug in eveHap; please report it ...)", exit
  1. Uncompressed files do it on the stack's base too (the challenge's `logs/hdr.log`).
  No call is made, so nothing is wrong but the words, and the file is not read. The fix
  belongs in `vcf_records._opened`, which every VCF passes through (not in the gzip
  branch of `_open_vcf`): catch it there and say that the file is not UTF-8 and where.
  To decide when built: whether such a file is then read (VCF 4.3 asks for UTF-8; 4.2
  and earlier do not say) or only refused in plain words.
- [ ] **B31** A VCF record with an empty CHROM is passed over with no warning _(lead, 2027-01-02; found by the challenge of B26's descriptor reader)_  
  For a point release after 2.0.0. On every pysam, 0.24.1 too, a record whose CHROM is
  empty is taken for another contig's and skipped without a word, and one whose POS is
  empty is read as position 0 and skipped with `OUT_OF_RANGE_RECORDS`. The challenge's
  sample with its five deciding records written so: `U 1.000 high` in both cases, for a
  sample that is U5a'b; with 3197's record alone, `U5a'b 0.975 high`. B29's requirement
  does not change it. No tool is known to write such a line. Recommended by the
  challenge: refuse a record whose contig name is empty, and treat position 0 as a
  record that cannot be read when the POS text is empty.

## C. Validation

- [x] **C1** Neither validation script can start _(PD, AI, PR, SR; reviewer-verified)_  
  `run_matrix_validation.py:1321, 1411` (`UnboundLocalError`, a shadowing import); `run_validation.py:41`
  (PyYAML is in no dependency list). All data paths are `/home/a/mtdna_poc/...` (38-39 places).
  _Progress (ticks15, 2026-12-07):_ both scripts now start and print `--help`; their data paths are options relative to the repository
  (d5b1f73, e85863a, e64ab11, ef8af09). Left: PyYAML is still in no dependency list (the `validation` extra
  has tqdm, pandas and tabulate).
  _Progress (valid14, 2026-12-08):_ done. `run_matrix_validation.py` is deleted (ef8abb9); `run_validation.py` runs the
  installed `evehap classify` (4635e08) and imports no PyYAML, so the dependency question is gone.
- [x] **C2** The validation harness does not test what users run, and its metric cannot fail _(PR, AI; reviewer-verified)_  
  `run_validation.py:429` builds `Classifier(phylotree)` with no reference: 174 exact against the CLI's 294
  on 300 perfect samples. `run_haplogrep3_batch` returns `{}`. The pass criterion is "same letters before
  the first digit": `L3` matches `L0a1a`, and `unknown` matches every U haplogroup. Test thresholds are
  0.5-0.7. Fix: run the CLI; score with the tree (exact / ancestor / descendant / other / no call) with n
  and an interval; record version, SHA, tree hash and arguments in each results file.
  _Progress (valid14, 2026-12-08):_ done. The harness runs the CLI and refuses a CLI that is another eveHap (9c9cbc8); scores
  exact / ancestor / descendant / other / no call on the tree from its mt-MRCA node with a Wilson interval (74a5f44,
  5c370f3); keeps every expected sample in n (5360186, 57e5cce); records commit, package, reference sha256 and arguments (adc1b0a).
- [x] **C3** Re-run validation on public data and commit the results _(owner decision)_  
  1000 Genomes against Haplogrep3, AADR ancient samples, HGDP BAMs. Data is on razorback under
  `/home/a/mtdna_poc/`; reviewers could not copy it, so no real-data figure exists yet. State that
  agreement with Haplogrep3 on the same tree and weights is concordance, not accuracy (PR P1-4).
  _Decided (2026-12-07):_ validation runs on fresh public downloads on the popmix-fast VM, with source URLs and checksums
  recorded, not on the Razorback copies this task names (the decisions block "Made by the owner on 2026-12-07").
  _Progress (valid14, 2026-12-08):_ done at b9cabb9 on fresh public downloads on the VM (246134a, bae8b43, 397662c, ea9216a).
  Concordance, not accuracy: 1000 Genomes (2,534) FASTA 93.0%, VCF 92.7% exact vs Haplogrep 3 (rcrs); NYGC 30x BAM (500)
  90.4% vs Haplogrep 3, 95.4% vs eveHap's own FASTA calls; HGDP BAM (828) 91.9%; AADR (100 ancient) 59.8% rcrs, 58.1% rsrs.
- [x] **C4** Commit the truth simulation as a regression suite _(PG, PR, PD, AI)_  
  Samples built from the bundled trees, per tree and per adapter, with the degradation grid (breadth,
  depth, error, damage). Reviewer scripts in the scratchpad are a starting point. See K1.
  _Progress (regress25, 2026-12-08):_ done (204e123): `tests/truth/simulation` builds the probe's 88 cells x 2 trees x 400
  nodes from seed 20261206, classifies through `evehap classify` and scores with `tests/truth/outcome.py`, now the
  one scorer (`floors.placements` uses it). Fast tier `tests/test_truth/test_simulation_fast.py` (680 samples,
  ~40 s on 4 cores, ~100 s on 1) bounds wrong, wrong-high and exact calls per cell; on 9469cc7 five 0.1x cells break
  their wrong ceiling (7, 9, 6, 13, 8 wrong; ceiling 2 or 3). Full tier on the VM at 204e123:
  `tests/truth/simulation/results/` (table + every call); all 70,400 calls and labels equal table-head4's run.
  Totals 45,948 exact / 172 wrong (11 high) / 2,715 NA versus head4's 45,949 / 171: one descendant (rCRS E1a1 ->
  E1a1a, whose branch is the back mutation 14766T!) the probe counted exact is wrong under the stricter scorer.
  `pytest -m simulation` reruns it against the committed table.
- [x] **C5** Archive the validation record on Zenodo with a DOI _(SR, AI)_  
  The cited `10.5281/zenodo.18305868` is not registered. Reserve the DOI in the draft that will be
  published.
  _Decided (2026-12-07):_ archiving on Zenodo waits for the owner's go-ahead, with the push, the tag, the release and the
  bioconda update (the decisions block "Made by the owner on 2026-12-07").
  _Decided (2026-12-09):_ the owner turned on Zenodo's GitHub link for trianglegrrl/eveHap, so publishing the
  v1.0.0 GitHub release archives it. CITATION.cff has an abstract and keywords for the record and the README
  no longer cites the 404 DOI (42bcabc). After the release: add the all-versions DOI to CITATION.cff and README.
  _Progress (lead, 2026-12-09):_ done. Publishing the v1.0.0 GitHub release archived it: all versions
  10.5281/zenodo.25009977, 1.0.0 10.5281/zenodo.25009978 (both resolve; title, author, MIT, keywords and abstract read from
  CITATION.cff). CITATION.cff's `doi` and the README's Citation section carry the all-versions DOI.
- [x] **C6** `.github/workflows/validation.yml` cannot validate _(SR, AI; reviewer-verified)_  
  Download step commented out, last step an unconditional `echo`, Haplogrep3 fetched without a checksum,
  workflow inputs interpolated into `run:`. Make it real or delete it.
  _Progress (valid14, 2026-12-08):_ done: the workflow and its extra are deleted (aa67b96); validation runs by hand with
  `validation/results/rerun.sh`.

## D. Documentation

- [x] **D1** Every documented `classify` example fails _(all five; reviewer-verified)_  
  `README.md:33-46, 88-95, 350-362`, `pipelines/README.md`, and the tool's own hints at `cli.py:610,
  723-727, 766-772`: `--tree rsrs --reference rcrs` with no `--tree-type` exits 2. `download` without
  `--outdir` and `version --check-updates` fail too. Fix (decided): `--tree-type` defaults to `rcrs`; generate
  option tables from `--help`; test every documented command.
  _Progress (docs21, 2026-12-07):_ 25ccd16, f78dcc0: the commands in `classify --help` and `download --help` are tested too; `--tree-type` defaults to rcrs; `--top-n` help says it has no effect (H5).
- [x] **D2** README statements that do not match the program _(AI, PR, PG; reviewer-verified)_  
  "~2400 haplogroups" (6,380); the dual-strategy and 80% switch (`HIGH_COVERAGE_THRESHOLD = 0.0`);
  automatic rCRS/RSRS translation; `--damage-filter`; `--top-n`; the `evehap version` sample output; the
  project structure; requirements; install from source only; "Confidence scores" printed as a percentage.
  Note (damage work): `--damage-filter` is now a read-level BAM filter, `evehap damage` prints per-position
  rates and a three-way verdict, and `--min-depth` / `--min-major-fraction` exist; README lines 40-48,
  136-141 and 303-307 describe none of it.
  _Progress (docs21, 2026-12-07):_ 9922de0, 9045248: README matches the program except the output-field sections, which wait for report20 (G); pipeline examples wait for wrong18's `--tree-type mitoleaf`.
  _Progress (docs26, 2026-12-08):_ ee354de: every TSV column in order, every JSON key and text line, and QC_WARNINGS's meanings documented and tested against the program (tests/test_readme_output.py, tests/test_warning_codes_documented.py). c79430a: the pipelines refused a downloaded mitoLeaf tree (they always pass `--tree-type`, rcrs by default); they accept `tree_type` mitoleaf, the README and pipelines/README.md examples give it and download the pinned tree, and each documented Nextflow/Snakemake run's classify command is run (tests/test_pipeline_commands.py).
- [x] **D3** The README Python API fails, and differs from the CLI when repaired _(PD, AI; reviewer-verified)_  
  `README.md:240-260` loads a path that does not exist; `Classifier(phylotree)` gives `U5b1b1a1a1` where the
  CLI gives `U5b1b1a`. Fix: one public entry point used by the CLI, README and validation (I1).
  _Progress (docs21, 2026-12-07):_ abc1e71: the README Python example works; tests/test_readme_python.py compares it with `evehap classify`.
- [x] **D4** Name and cite the trees; explain emitted names _(PG, SR, AI; reviewer-verified)_  
  The `rcrs` tree is PhyloTree-FU 1.2 (Dür et al. 2021), not Build 17; 945 names carry `*` (FU cluster
  labels). Document `*`, `+`, `+@`, `!`; cite van Oven and Kayser, Dür et al., Haplogrep 3, mitoLeaf.
  _Progress (docs21, 2026-12-07):_ 9922de0, 9045248: rcrs named as PhyloTree 17 Forensic Update (genepi/phylotree-fu-rcrs at 75fde97; upstream states version 17.0, not "1.2"); `*`, `+`, `+@`, `!` explained.
- [x] **D5** `SPEC.md` describes a different program _(AI, PR)_  
  `evehap validate`, `--parallel`, an exception hierarchy, FASTQ input, ">90% coverage" (measured 62%).
  Mark as a historical design note or delete.
  _Progress (docs21, 2026-12-07):_ d5bcabe: SPEC.md marked as a historical design note.
- [x] **D6** Document expected accuracy at low depth and breadth, and every threshold _(PR)_  
  From the C4 tables: what to expect at depth 1-3 and below 90% breadth.
  _Progress (docs21, 2026-12-07):_ 12ce2a2, 9045248: simulation accuracy and every call-changing threshold documented; the real-data section waits for C3.
  _Progress (docs26, 2026-12-08):_ 1c5897b: "Real data" gives every C3 result file as one row (n, share, Wilson interval), as agreement not accuracy, with the rsrs VCF comparison left out and why, the 7 of 2534 VCF/FASTA differences, the AADR double- vs single-stranded gap, and rerun.sh; simulation figures checked against table.txt (1x wrong 0.26%, 2% error 0.89% corrected) with 1-3x and below-90% guidance; Thresholds lists every numeric constant or names it in tests/test_readme_thresholds.py as not a threshold. tests/test_readme_accuracy.py checks each figure against its file. array24's constants are not in yet.

- [x] **D7** A short README, with the reference in `docs/` _(owner, 2026-12-10)_  
  The README is 13,560 words; popmix's is about 1,400, Haplogrep 3's 231, bwa's 1,356. Model it on popmix's
  README: what eveHap does, install, a quick look with real output, how much to trust it (one table,
  linked to the full figures and DEVIATIONS.md), the agent skill, citation, licence. Say that eveHap,
  yallHap and popmix are one suite of pipeline- and CLI-first tools, with links. Move the rest to
  `docs/` (options, inputs, outputs, accuracy, thresholds, method, Python API) and point each README
  test at the file its section moved to. Then a readability pass, one file per commit
  (writing-clearly-and-concisely). PyPI shows the README, so its links are full GitHub URLs.
  _Decided (owner, 2026-12-10):_ part of the 1.2.0 gate. yallHap and popmix get the same treatment in
  their own repositories.
  _Done (b-docs, 2026-12-10):_ the README is 1,151 words (was 13,560): what it does, install, a quick
  look, how much to trust it (one table), the agent skill, building, citation, licence, and the suite
  with yallHap and popmix. The quick look's two runs are real (the 1000 Genomes golden FASTA's
  HG00140, H4a1a4b; `ERR1341839.chrM.bam`, backed off to L3'4'6), and a test runs them. The reference
  moved verbatim first (commit 1), then had a readability pass, one file per commit: `docs/cli.md`
  1,780 words, `inputs.md` 966, `outputs.md` 3,149, `method.md` 2,139, `accuracy.md` 2,832,
  `thresholds.md` 2,002, `python-api.md` 239, and the index `docs/README.md` 139. Each README test
  now reads the page its section moved to; new tests check the README's accuracy table against
  `docs/accuracy.md` and its quick look against the program, and `tests/test_doc_links.py` checks
  every link and anchor of the README and `docs/`. Test files keep their names, as
  renaming would drop their recorded durations (`tests/durations.json`). Pipeline integration (a copy
  of `pipelines/README.md`), testing, project structure and the dependency versions were cut.

## E. Reference data
- [x] **E1** Ship the upstream notices and record provenance _(SR; reviewer-verified)_  
  Trees and weights are byte-identical to `genepi/phylotree-fu-rcrs` (commit `75fde97`) and
  `genepi/phylotree-rsrs-17` (`1b6e677`), both MIT; their copyright notice must ship and does not. Add
  `evehap/data/NOTICE` with sources, commits, sha256 and citations; print them in `evehap version`. Needed
  under the current licence too.
  _Progress (a-lic16):_ done. `evehap/data/NOTICE` carries the upstream MIT notice ("Copyright (c) 2022 Institute of Genetic
  Epidemiology", identical in both repositories) and a record for each bundled file: source, commit, sha256, licence,
  citation. Trees and weights re-verified byte-identical at the two commits. `rCRS.fasta` has the same sequence as
  NC_012920.1 and the upstream `rcrs.fasta` but is not byte-identical (CRLF), and where this copy came from is not
  recorded; NOTICE says so. `evehap version` prints one source line per file; `tests/test_data_notice.py` checks every
  file has a record with its sha256. NOTICE ships in the wheel and the sdist (built and listed).
  _Decided (2026-12-07):_ still before 1.0.0, because L3's relicense to MIT needs the notices first, although E moves to 1.x
  otherwise (the decisions block "Made by the owner on 2026-12-07").
- [x] **E2** `evehap download` has no pinning, no checksums and exits 0 on failure _(SR, PD, AI; reviewer-verified)_  
  `cli.py:52-85, 492-505, 676-727`: an HTML error page is saved as `rCRS.fasta` and kept; a missing
  Content-Length aborts; a trickling server holds it open; mitoLeaf is an unversioned "latest";
  `--check-updates` says "Up to date" offline. Fix: immutable URLs with sha256 and size, `.part` then
  rename, a deadline, non-zero exit.
  _Progress (ticks15, 2026-12-07):_ download failures exit 1, a wrong body is refused, a missing Content-Length works, each download has its own
  temporary file, a deadline covers the whole request, and the size and encoding are checked as it streams (b2e31c2
  and the B10 commits). Left: immutable URLs with a sha256 and size (nothing is pinned; mitoLeaf is still the
  latest), and `--check-updates` offline was not rechecked.
  _Progress (b-download, 2026-12-09):_ done. Every resource comes from an immutable URL with the
  sha256 and size of the file there recorded (`DOWNLOAD_RESOURCES`): `rsrs` and `rcrs` from Internet
  Archive `id_` captures of phylotree.org (the bytes the archive has held since 2015 and 2012), the
  three mitoLeaf files from mitoLeaf commit 25b6076. A body that differs is refused, nothing is kept,
  exit 1, and the message names the resource, both sha256s and sizes, and what to do
  (`tests/test_download_pins.py`). `--check-updates` says whether each file in `--outdir` is the pinned
  one and compares the pin with the file the source serves today (`upstream`: phylotree.org,
  forensicgenomics.github.io): `the same file` or `a different file`, which changes nothing downloaded.
  Upstream unreachable, an HTTP error or a body that is not the resource: `could not check`, exit 1;
  it never says "Up to date" (`tests/test_download_check_updates.py`).
  _Decided (owner, 2026-12-09):_ RSRS ships in the package like rCRS, so `download` fetches no
  reference: `rsrs` and `rcrs` are gone, `--category reference` and `--resource rcrs|rsrs` are
  usage errors naming the bundled files, and `--check-updates` checks the mitoLeaf files only. The
  download metadata removal (82ec400) stays.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **E3** Strip and normalise node names at load _(PD, PG; reviewer-verified)_  
  214 RSRS names end in a space (`'L3b1a+152C! '`); some carry typographic quotes (`M4’’67`).
  _Progress:_ done (e89f859); `Phylotree.get_haplogroup` now applies the same normalisation to its
  argument (e47183b). Output mutation lists use one notation (`73G`, `8281d`, `2232.1A`, no `!`). Left:
  the mitoLeaf JSON loader (A9).
- [x] **E4** One copy of the data, inside the package _(SR, AI; reviewer-verified)_  
  `data/` (6.9 MB) duplicates `evehap/data/`; `tree.xml` equals `tree-rcrs.xml`; three copies of rCRS under
  different contig names; an orphan `RSRS.fasta.fai`. Remove root `data/`; move test-only files to `tests/`.
  _Done (b-data, 2026-12-10):_ root `data/` removed (15 files). Byte-identical copies of
  `evehap/data/` dropped: `tree-rcrs.xml`, `tree-rsrs.xml`, `weights-rcrs.txt`, `weights-rsrs.txt`,
  `rCRS.fasta`, `rCRS.fasta.fai`, and `tree.xml`/`weights.txt` (= the rcrs files). Dropped as unread:
  `rCRS_MT.fasta(.fai)`, `rCRS_chrM.fasta(.fai)`, the orphan `RSRS.fasta.fai`, and
  `phylotree-fu-rcrs.yaml` (a non-upstream copy, replaced by E5's bundled `tree-rcrs.yaml`). Moved:
  `dbsnp/mtdna_rsids.tsv` to `tests/fixtures/dbsnp/` (read by `test_integration/test_microarray.py`
  and `scripts/generate_23andme_from_vcf.py`; `scripts/generate_rsid_lookup.py` writes the same
  bytes, checked). Readers repointed: `tests/conftest.py` (`evehap_data_dir`), `test_classifier.py`,
  `test_phylotree.py`, `test_hgdp.py` (these skipped when the file was missing, so they now read
  `tree-rcrs.xml`/`weights-rcrs.txt` in the package and run), `test_damage_filter.py`,
  `run_integration_tests.py`, the two scripts, `.gitignore`, `MANIFEST.in`, `AGENTS.md`.
  `test_the_package_holds_the_only_copy_of_the_data` fails if git tracks anything under `data/`;
  `tests/installed` checks every NOTICE file is installed with its sha256. Wheel and sdist built
  from a2b55d3 and from this branch: listings differ only by E5's three files (root `data/` was
  never packaged); the installed tests pass on the built wheel from outside the checkout (12 passed).
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **E5** Bundle Haplogrep's `rules.csv` and hotspot list _(PG)_  
  Needed by A13 and A20; both ship with the MIT upstream trees.
  _Done (b-data, 2026-12-10):_ A20 had already put the 13 hotspot polys in code
  (`core/hotspots.py`), checked against root `data/phylotree/phylotree-fu-rcrs.yaml`, a copy that is
  not byte-identical to either upstream file; A13 chose the 3' shift over `rules.csv`, which was in
  neither `data/` nor the package. Now bundled, byte-identical and recorded in NOTICE (source,
  commit, sha256, MIT): `phylotree/tree-rcrs.yaml` (phylotree-fu-rcrs 75fde97, sha256 fea56048...),
  `phylotree/tree-rsrs.yaml` (phylotree-rsrs-17 1b6e677, 80b36660...) and `phylotree/rules.csv`
  (1df29352..., the same bytes in both repositories, so one copy). `test_hotspots.py` reads each
  bundled YAML with PyYAML and requires its list to equal `HAPLOGREP_HOTSPOTS`;
  `test_every_bundled_file_is_package_data` requires every file in `evehap/data` to match a
  package-data pattern (`*.yaml`, `*.csv` added). `rules.csv` is not read by the code: the 3' shift
  stays. No call changes (no code path changed).
  _Review fix (b-data, 2026-12-10):_ the `rules.csv` of the trees' first commits (sha256 1df29352...) was a
  draft that upstream replaced in 2023; the bundled one is now Haplogrep 3's current file
  (0a4834cd...), pinned to phylotree-rcrs-17 4fc8e79 (the bundled rcrs17 tree's) and the same
  at phylotree-fu-rcrs 1.3 (5c74097), checked with curl. NOTICE says so. Still not read by the code.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **E6** Offer PhyloTree Build 17 rCRS as a tree type; note tree currency _(PG; suspected need)_  
  Build 17 names are what AADR and the literature use. FU 1.2 dates from 2021; Mitotree and mitoLeaf are
  newer.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-data, 2026-12-10):_ `--tree-type rcrs17`, bundled by the owner's decision of 2026-12-10
  (Decisions). Source genepi/phylotree-rcrs-17 (MIT, the LICENSE byte-identical to the other bundled
  trees') at release 17.3, commit 4fc8e79: `phylotree/tree-rcrs17.xml` (sha256 5490d375..., 1,949,319
  bytes), `weights-rcrs17.txt` (d0962699..., 130,364 bytes), both unchanged since 17.0, and
  `tree-rcrs17.yaml`; NOTICE records each. Haplogrep 3.3.2's installed `phylotree-rcrs@17.3` has the
  same tree and weights sha256 (checked by the lead on the VM). A first, download-only version
  (37a7128) was replaced; no download resource is left for it, as for RSRS. The pipelines accept
  `rcrs17` (`test_each_pipeline_accepts_every_tree_type_classify_does`). Docs: `docs/method.md`
  (table, source, "Which tree is current", names differ between trees), `docs/cli.md`,
  `docs/outputs.md`, `pipelines/README.md`, the skill. Proof on real data: the 129 golden 1000 Genomes
  records against Haplogrep 3.3.2's `phylotree-rcrs@17.3` calls (`tests/fixtures/golden/haplogrep3.rcrs17.txt`,
  run by the lead on the VM): 116 agree, 13 differ and each is explained in `explained.tsv` (11 back-offs
  to an ancestor, D1; HG00543 and NA19011 as on `rcrs`, D1/D5 and D7); `test_golden_haplogrep3.py` now
  checks rcrs17 too. Existing types: the golden set on `rcrs` and `rsrs`, base a2b55d3 against this
  branch, 129 + 129 rows, 0 differ on every field but provenance.
- [x] **E7** Test-fixture provenance _(SR)_  
  `tests/fixtures/*.bam` are real reads from ENA runs ERR1341819 and ERR1341839 with no note on study or
  terms. Document, or replace with synthetic BAMs that have a known truth.
  _Done (b-data, 2026-12-10):_ documented, BAMs kept. ENA portal API (2026-12-10): both runs are
  study PRJEB13123 (ERP014659, "bam files of The genetic history of Ice Age Europe", MPI-EVA, public
  2016-05-01; Fu et al. 2016, Nature 534:200, doi:10.1038/nature17993), targeted capture on HiSeq
  2500. ERR1341819: sample SAMEA3913304, GoyetQ56-16, submitted `GoyetQ56-16.bam` (md5 661ed9fc...);
  6 MT reads. ERR1341839: sample SAMEA3913324, Vestonice15, submitted `Vestonice15.bam` (md5
  531395dd...); 30 MT reads. Terms: INSDC, no restriction on use; no licence attached. How the slice
  was made was not recorded (added in the first commit); the header and reads are consistent with
  every MT read of the submitted BAM, not checked by download (whole genomes stay off the laptop).
  `tests/fixtures/README.md` records them and the other top-level fixtures with sha256;
  `tests/test_fixture_provenance.py` checks it. README's third-party section points at it.
  _Decided (owner, 2026-12-10):_ the BAMs stay; public INSDC data from ancient individuals, now
  documented, is enough.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **E8** Custom trees: root choice fails or mis-roots, with no override _(reviewer)_  
  Exported subtrees P, P2, K1a4c1, L2e1 and M35b2 fail "fits neither root"; RSRS subtrees U and U5 fail at
  0.54%; L0 and L3e1 load silently as RSRS. Fix: `--root rcrs|rsrs|FASTA`, and a minimum-count rule before
  a root is inferred.
  _Progress:_ a tree with no node equal to the RSRS now warns `ROOT_ASSUMED` on every result the back-off
  decides, a placed call or `NO_SUPPORTED_NODE` (ac015b1; wording 89be1e1);
  the `--root` override is still open.
  _Progress (b-roots):_ `--root rcrs|rsrs` on `classify` and `info` states the root (35daee4). Without it, a root
  is inferred only when at least 10 substitutions fit one root only and at most 20% as many fit only the other;
  otherwise the tree is refused with exit 3 and the message names `--root` (b34a9ef). Over every haplogroup's
  subtree of both bundled trees, none is inferred with the wrong root. Of the reviewer's subtrees, the rCRS
  tree's U, U5 and L3e1 and the RSRS tree's L0 load with their own root; the rest are refused. `--root FASTA`
  is left out: PhyloTree XML trees are written against rCRS or RSRS, and the Python API already takes any
  root sequence (`root_sequence`).
  _Progress (b-roots, review fixes):_ a stated root the tree's substitutions contradict is refused, and a wrong
  `--root` is reported as not fitting it (012c265); a substitution below a deletion at its position is no vote
  (2c38c7b); the singular in the refusal (fe58a90); `--root` in the validation runner and rescore (ceb5044).
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").

## F. Performance

- [x] **F1** FASTA alignment path: 5.7 s and 773 MB for a 1-bp length difference _(PD; reviewer-verified)_  
  Any sequence not exactly 16,569 bp takes it. Use a banded aligner (`edlib`/`parasail`).
  _Progress (b-fasta, 2026-12-09):_ the strand judge (`_judged_reverse`) scores with parasail's striped Smith-Waterman
  (`sw_striped_sat`, the same +1/-1/-4/-1 scoring, N 0): equal to Biopython's score on 400 random records and
  half-masked genomes, 0.16 s instead of 5.4 s per strand on the VM. A dependency on x86-64 (pip wheels exist
  only there; bioconda's `parasail-python` everywhere); elsewhere Biopython still scores.
  _Progress (b-fasta, 2026-12-09):_ the global alignment is cut (`fasta_alignment.py`) in the middle of anchors (unique
  20-mers of the linear reference) on the longest rising chain, at least `SPLIT_SPACING` (1,000) record bases apart and
  only where the next anchor is on the same diagonal; each piece is aligned by Biopython with the same scoring (a
  fragment's first piece frees the reference's left end, its last the right). rCRS one base short: 0.13 s and 70 MB
  on the Mac (was 1.73 s and 786 MB). Pieces equal the whole alignment's profile for L3e2b1a, L0d1a and fragments
  (`test_fasta_alignment_cost.py`). A record without anchors is one piece, as before.
  _Review fix (b-fasta, 2026-12-09):_ a cut at any anchor did not keep the optimal alignment: beside a tandem duplication
  the chain took an anchor in the copy, the pieces scored lower and calls changed (38 of 2,500 windows with two events
  within 25 bases of a cut; rCRS + 35 bases at 6990 read 6991:CTTTT, not the whole's insertion). A cut now lies in the
  middle of `CUT_RUN` (121) chain anchors in a row on its diagonal, and an anchor's 20-mer must occur once in the record
  too. Seeded windows (300 in the fast tier, 3,000 marked slow) and the reviewer's 8 genomes: the pieces score as the
  whole. Genomes keep 14-15 of 15 cuts; rCRS one base short 0.11 s, 73 MB.
  _Review fix (b-fasta):_ two FASTA insertions stored at one anchor overwrote each other (`add_insertion` replaces);
  `fasta._add_insertions` now joins them in record order (309.1C + 309.1C is 309.1CC). FASTA only: VCF, HSD and BAM
  still replace.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **F2** Scoring recomputes path walks and `major_allele` per node _(PD; reviewer-verified)_  
  0.16-0.22 s per sample; 12,759 path walks and 70,909 sorts. Cache per node. Low priority.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-scorefast, 2026-12-10):_ profiled at c8eab22 (cProfile, the 129 golden records on
  rcrs): the path walks were already once per scorer (`_get_expected_positions`, 12,894 walks in
  all); per sample the time was `AlleleObservation.major_allele` (36.5 million calls, each with
  a sort), the weight lookup (36.4 million) and the insertion-key regex (31.4
  million) in `_expected_weights`. Now the major allele is a `cached_property` (the alleles are a
  read-only copy; `replace` makes a new observation), and the scorer builds each node's states
  with insertion and weight once (`_scored_states`, sorted as before, G13/M5) and every node's
  path length once (G15's tie key). The sums add the same floats in the same order. Caches live
  on the observation or the scorer, so none outlives its tree or sample; each is published in
  one assignment. With the tree loaded, s/sample base -> branch: rcrs 0.162 -> 0.062, rsrs
  0.155 -> 0.044, rcrs17 0.131 -> 0.042. Against c8eab22, 9 fixture and 11 simulated inputs x
  3 trees, 537 rows in TSV and JSON, 0 differ on every field but provenance
  (`tests/test_scoring_cache.py` holds 10 of them).
  _Done (b-scorefast, 2026-12-10):_ VM proof, c8eab22 against 7166c81: the truth simulation,
  80,000 calls, 0 differ; the 1000 Genomes phase 3 FASTA under rcrs, rsrs and rcrs17, 7,602 rows,
  0 differ on every field but provenance. The simulation took 51 min (was 63) on 20 workers. The
  later commits (one cache dropped, the fixture cut to 10 rows) were checked on the 537 rows.
- [x] **F3** FASTA: an `N` counts as a difference, so a masked full-length sequence is aligned _(lead; found in A1 work)_  
  A 16,569-bp FASTA with N runs takes the alignment path (2-5 s each, F1) instead of the direct
  comparison. Treat `N` (and other ambiguity codes, B4) as missing before deciding to align.
  _Note (2026-12-09, K8):_ profiled: of 32.7 s for six half-masked G2a1 records, 18.2 s is the two local alignments
  that judge the strand (`fasta_placement._judged_reverse`) and 10.2 s the global alignment; scoring is 3.7 s. It is
  also most of CI's time (K8). Any change here must leave every call the same: the 70,400-sample simulation and the
  real FASTA validation sets.
  _Progress (b-fasta, 2026-12-09):_ an N or another ambiguity code (`AMBIGUITY_CODES`, `fasta.py`) is missing, not a
  difference, in `_count_naive_differences`: a 16,569-bp record with N, R or Y runs is read position by position
  with the calls the aligned path gave (`test_fasta_alignment_cost.py`). A base that differs still counts.
  _Review fix (b-fasta):_ an indel pair that keeps the length (16193.1C, a C deleted at 16260) in a record with 300 Ns
  passed the count and was read position by position: 52 false substitutions. `_needs_alignment` now also aligns
  when any anchor of the chain (`fasta_alignment.anchor_chain`) lies off its own position. Unmasked records with
  such a pair under 100 differences were read so before F3 too; they are now aligned.
  _Review fixes (b-fasta, low):_ the cap's message says when a record has no cut at all; the parasail import also
  catches OSError (its library failing to load); a test sets `parasail = None` and compares with parasail's score; the
  padded-genome test asserts nothing is aligned; README notes musl Linux has no parasail wheel. Not done: caching
  the anchor index on the unrotated rCRS (a rotated reference misses the cache, 3.6 ms a record).
  _Fix (b-fasta):_ "once in the record" left a genome written twice with no anchor at all, so it was refused at the
  cap (1.1-work read it). An anchor's 20-mer now must not recur within `DUPLICATE_REACH` (2,000) record bases; a copy a
  genome away does not count. Two and three copies of H2a2a1 are cut and read in under a second. B5's three copies of
  rCRS with a base changed every 50 have no run of 140 equal bases (`CUT_RUN`) and are refused at the cap; 1.1-work read
  them in 13 s and 1.7 GB on the VM.
  _Re-review fix (b-fasta):_ a 20-mer recurring over `DUPLICATE_REACH` away reopened the duplication failure for
  2.1-5 kb tandem duplications (6 of 300 of the reviewer's 12-kb windows, seed 1). A recurrence is now allowed only a
  whole number of genomes away (1 or 2, within `COMPLETE_GENOME_SLACK`; `GENOME_COPIES`): genomes written twice or
  three times are still cut, any duplication's copy stops the anchor. The 6 windows align as the whole
  (`test_a_large_tandem_duplication_aligns_in_pieces_as_whole`), as do the 3,000 slow windows.
  _Note (b-fasta, L2):_ end Ns are stripped before aligning only past 18,106 bp (length x 16,569 over
  `MAX_ALIGNED_CELLS`) or 49,707; a genome padded with 500 N at each end is still aligned with its Ns, as in 1.1-work.
  _Proof (b-fasta, 2026-12-09, VM):_ d96faa4 against 1.1-work (99ac279), row by row: the full simulation, 70,400 calls
  (800 FASTA), 0 differ; the real FASTA sets, 1kg-phase3 (2,534) and HGDP consensus (828) under rcrs and rsrs, 6,724
  rows on every field but provenance, 0 differ. Timings on the VM (base -> 347626c, parasail): rCRS one base short 5.08 s,
  588 MB -> 0.29 s, 73 MB; 16,569 bp with N runs 4.22 s -> 0.14 s; a half-masked genome 16.41 s -> 0.26 s; half-masked
  and one base short (no cut) 15.50 s -> 3.72 s, 601 MB. The real FASTA sets took 11 minutes on 10 processes, against
  about 2 hours.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").

## G. Honest reporting

- [x] **G1** `confidence` is not a probability, and `quality` contradicts it _(PR, PG, AI, PD; reviewer-verified)_  
  `classifier.py:756-763, 812-818, 882-905`: `quality` uses the unadjusted score, so `0.3000 high` is
  normal output. "High" calls were exact 34% of the time, "medium" 46% (PR, 4,800 calls). Fix: rename to
  `score`, stop printing a percentage, replace `quality` with a status and evidence counts; a calibrated
  posterior is H2.
  _Progress:_ `quality` now comes from the coverage-adjusted confidence (A1, 178e97a), so `0.3000 high` no
  longer occurs; the rename and status columns remain.
  _Note (review round 2):_ the wrong calls still printed "high" are calls at a best-scoring node, whose
  Kulczynski confidence and thresholds are this task's and A17's: 47 over the 64 set/tree combinations of
  the reviewer's simulated sets, 46 of them on hotspot-flipped input (rCRS tree hot1x 9, hotvcf 3,
  hotbam 5; RSRS tree 17, 6, 6) and 1 on perturbed BAM. No backed-off call is "high" (G9).
  _Progress:_ a backed-off call's confidence and quality now come from its lineage evidence (G9,
  9a56104), not its Kulczynski score.
  _Progress (report20, 2026-12-07):_ done (9847cbf): `confidence` is `score` in TSV, text, the progress line and the
  QC report; JSON has `score` and keeps `confidence` as the same number. `classify --help` and the README
  say it is a score in [0, 1], not a probability, how it is made, and the quality thresholds (0.9, 0.7;
  capped calls at most 0.899). Not calibrated (H2). `tests/test_score_and_quality.py` checks on 120 HSD
  rows at three ranges and the BAM fixtures that `quality` is the score's label on every row. The
  status column and evidence counts are G2's (eecb5d6).
  No G change moves a call: 613ad49 against a6d1bd8 on 1,439 rows per tree (400 nodes as HSD at three
  ranges, 200 FASTA, 40 simulated 1x/3x BAMs, the two fixtures) gives the same haplogroup, score and
  quality on every row; the one warning change is `HETEROPLASMY` dropped from the 1.2x fixture.
- [x] **G2** Status and evidence in every row _(PR, PD)_  
  `status` (`called` / `resolved_to_ancestor` / `no_call`); sites expected, observed, derived and ancestral
  on the path and the terminal branch; number of tied nodes and their common clade. Same columns for a
  no-call.
  _Progress (report20, 2026-12-07):_ done (eecb5d6): `call_status` (`called`, `resolved_to_ancestor`,
  `no_call`); `path_sites`, `path_observed`, `path_supporting`, `path_conflicting` (the states the call
  differs from the root at, net of back mutations; summing branch by branch counted a perfect J1c2f's
  reverted root states, 40 of them, as conflicts) and the same four for its own branch; `tied_nodes`. In
  TSV and JSON, empty on a no-call (`tied_nodes` set when the back-off ran). The tied nodes' common clade
  is `backed_off_from` (JSON) as before.
- [x] **G3** `coverage` means something different per input _(PR; reviewer-verified)_  
  Positions/16,569 for BAM and FASTA, always 1.0 for VCF, variants/16,569 for HSD. Report the share of the
  candidate's defining positions observed.
  _Progress (report20, 2026-12-07):_ done (6881ee0): one meaning, documented per input in the README and
  `--help`: the share of the 16,569 positions the input gives a base or deletion for (BAM: called
  positions at `--min-depth`; FASTA: bases not N or an ambiguity code; HSD: the range plus listed polys
  outside it; arrays: probed positions with a call); a VCF reports none (since A3). The share of the
  call's defining sites seen is `path_observed / path_sites` (G2). The code already did this; the
  tests (`tests/test_coverage_definition.py`) pin it.
- [x] **G4** `HETEROPLASMY` and `LOW_DEPTH` carry no information _(PR, PG; reviewer-verified)_  
  `HETEROPLASMY` fired for 100% of simulated samples with no heteroplasmy; `LOW_DEPTH` fires on a perfect
  10x BAM. Require minimum depth and minor-allele reads; report the count of such sites.
  _Progress (ticks15, 2026-12-07):_ the warning split (0188d07): an IUPAC code in FASTA or HSD raises `AMBIGUOUS_BASE`; `HETEROPLASMY` is
  kept for reads that disagree and a VCF or array genotype with two alleles (5641095). Left: a minimum depth and
  minor-allele read count before `HETEROPLASMY` is raised, and the count of such sites in the output (G11).
  _Decided (2026-12-07):_ the warnings are split: `AMBIGUOUS_BASE` for an IUPAC code in FASTA or HSD, `HETEROPLASMY` for a VCF 0/1
  genotype and reads that disagree (the decisions block "Made by the owner on 2026-12-07").
  _Progress (report20, 2026-12-07):_ done with G11 (12ac969): `HETEROPLASMY` from reads needs a site 10 reads deep
  with 3 minor-allele reads (`evehap/core/mixed_sites.py`, justified there); input without reads counts
  every mixed site. Rows count `mixed_sites`, `unresolved_mixed_sites` (read sites left out below the
  thresholds) and `low_depth_positions` (positions under 10 reads, which the `LOW_DEPTH` message names).
- [x] **G5** Record provenance in the output _(SR, PG)_  
  Input path, eveHap version, tree name, version and sha256, reference, parameters: in JSON and as TSV
  comment lines.
  _Progress (report20, 2026-12-07):_ done (1ff93eb): every row, failed ones too, has `evehap_version`,
  `tree_sha256`, `weights_sha256`, `reference` (`rcrs` or the path), a hash of the reference file (in 1.1.0
  `reference_sequence` and `reference_md5`) and `options`
  (format, method, damage filter, library type, min depth, min major fraction, include filtered). TSV
  has them as the last columns rather than comment lines: the pipelines' merge keeps only the first
  file's header, and per-row columns survive merging. JSON has a `provenance` object per row (the
  top level stays a list). Input path was already a column (B3).
- [x] **G6** Output is not reproducible to the last digit _(PD, PR, AI, PG; reviewer-verified)_  
  `classifier.py:189-196, 273-304`: float sums over a `set` vary with `PYTHONHASHSEED`; alternatives swap
  order. Sort before summing, round, define the tie rule.
- [x] **G7** Output details _(PD, SR, AI)_  
  Unrounded depth; depth 0.0 printed as empty; `info` on a VCF prints "27 positions / 100.0%"; sample ids
  starting with `=`, `+`, `-`, `@` pass through to a table opened in Excel. Since A3, `info x.vcf` prints
  "Positions covered: 30" beside "Coverage: unknown" (reviewer).
  _Progress (report20, 2026-12-07):_ done (a6d1bd8): a TSV field starting with `=`, `+`, `-` or `@` gets a
  leading `'` (JSON and text keep it); an NA row from reads reports its mean depth; `info` on a VCF says
  "Positions with a record". Unrounded depth and 0.0 printed empty were fixed before (G13 notes).
- [x] **G8** `rsrs` and `rcrs` disagree on the same sparse data with no indication _(PG, PD; reviewer-verified)_  
  Fixture `ERR1341839`: `K1a1b1*2` against `H5a2a`. Resolved by A1 and A16; add an equivalence test.
- [x] **G9** A backed-off call can print confidence 0.0000 _(lead; found in A1 work)_  
  The reported confidence is the called node's own score; an ancestor with nothing observed on its path but
  its own supported branch can score 0 (fixture `ERR1341839`: `L3'4'6 0.0000 low`). Report the evidence for
  the called node instead, with G1/G2.
  _Progress:_ a backed-off call reports its lineage evidence (9a56104): the fraction of observed branch
  states from the root to the call that are as expected, with the same coverage factor and quality
  thresholds. `ERR1341839` is `L3'4'6 0.3000 low` on both trees (NA with `--damage-filter`). The formula is
  A17's to change and the label G1's.
  _Progress (review round 2):_ the lineage fraction let a vague call look more certain than a precise one
  (rCRS tree, damaged ~1x with `--damage-filter`: ancestors "high" 71 of 129, exact 34 of 270). A
  backed-off call's confidence now means: of its own branch's observed states, the fraction observed as
  expected, at most the best-scoring node's score, times the coverage factor (a138107); its quality is at
  most "medium" (d302322). Four candidates were measured (whole lineage, own branch, branches below the top
  candidates' common ancestor, the same to the start node), with and without caps (best node's score;
  "medium" on a one-state branch; "medium" with a contradicted ancestor). a138107 capped quality only on a
  one-state branch; after 368dbc1 that left RSRS single-stranded ~1x filtered with ancestors "high" 9 of
  82 against exact 17 of 218, and no candidate met it, hence d302322. Now no backed-off call is "high"
  on any of the 64 set/tree combinations, and ancestor calls are "high" no more often than exact calls on
  every set but one, whose 4 are calls at a best-scoring node (rCRS tree, double-stranded ~1x, unfiltered;
  see G1). Cost: rCRS-tree perturbed VCF ancestors "high" 14 -> 5 of 23. `ERR1341839` is `L3'4'6` 0.178
  (rCRS tree) and 0.183 (RSRS tree), "low"; the reviewer's s01359 (rsrs dmg1x) is `H` at 7144e10 (truth
  H1af; it was H2a2a before the consensus change), 0.96 "high" -> 0.50 "low". Owner to confirm the
  "medium" ceiling (G1 may replace the label).
  _Progress (a-backoff3):_ a backed-off call's confidence is at most 0.899, one printed step below
  `HIGH_QUALITY_SCORE` (35160c6): 89.9% in text, 0.8990 in TSV, 0.899 in JSON. Over 80 set/tree runs
  (28,200 calls) 225 of 3,903 backed-off calls move, from 0.8993-1.0; they now tie with each other, and
  keep their order against every other call.
  _Progress (a-py310):_ `QCReport` printed 0.899 as `0.90`. Every text format (text output, the progress
  line, `QCReport`) now goes through `format_confidence`, 89.9% (fc33e01); TSV keeps four decimals, JSON
  the full value.
- [x] **G10** Variant-only VCF always reports `missing_mutations` empty _(reviewer)_  
  `Mutation.matches` ignores `assumes_full_coverage`, so an expected mutation absent from a VCF is "not
  observed" in the report while the score counts it as missing. Fix: use the scorer's `carries`.
  _Progress (ticks15, 2026-12-07):_ done (8cd4f93): the report asks the scorer's `carries`, so a variant-only VCF reports the expected
  mutation it lacks as missing, as the score counts it (`tests/test_vcf_missing_mutations.py`).
- [x] **G11** `HETEROPLASMY` at low depth is noise _(lead; found in A19 work)_  
  A 1:1 split at depth 2, or 1 error in 5 reads, is reported as a heteroplasmic site, so most low-coverage
  BAMs carry `HETEROPLASMY`. Fix: require a minimum depth (and count) before calling heteroplasmy; report
  sub-threshold mixed sites as unresolved instead.
  _Note (a-damage2):_ not fixed by A19's new rule. On the simulated 2-10x sets `HETEROPLASMY` still fires
  for every sample under every rule measured: 1:1 at depth 2 and 2:1 at depth 3 remain mixed sites.
  _Progress (report20, 2026-12-07):_ done (12ac969); see G4.
- [x] **G12** `damage_masked_bases` is in JSON only _(a-damage2; by reading)_  
  The TSV and text outputs do not show it (and TSV does not show `damage_filtered`); the only other
  trace is the non-quiet stderr line. Fix with G2 (status and evidence in every row).
  _Progress (report20, 2026-12-07):_ done (9ae6e33): TSV columns `damage_filtered` and `damage_masked_bases`, and
  a `Damage filter:` line in text output.
- [x] **G13** JSON scores differ in the last digit between runs _(a-py310)_  
  An alternative's score in `--output-format json` depends on Python's string hash seed: the same FASTA
  gives `J1c2f` 0.9871010056843028 with PYTHONHASHSEED=1 and ...027 with 3 (cause not traced; likely a
  sum in set order). TSV and text round it away. Output should be byte-reproducible.
  _Progress (a-root-fix2):_ cause: `KulczynskiScorer` summed weights while iterating sets of (position,
  state) pairs, whose order follows the string hash seed; s01385 (fa50, rCRS tree) scored 1.0 or
  0.9999999999999999 and printed 0.7000 "medium" (seeds 1, 4) or "low" (2, 3). Every weighted sum now runs
  over a sorted cached tuple (ec17262); ties were already broken by evidence, path length and name. A test
  runs the CLI under four hash seeds on FASTA, VCF, HSD, BAM and array input, both trees, and requires
  byte-identical JSON. A placed call's confidence is reported rounded to 0.001, the step text prints, in
  every format (JSON included), and labelled from that value (c29bf46): 12 of 26,400 calls on the review-c
  and review-g sets change label (review-c 6: 4 low -> medium, 2 medium -> high; review-g 6), no call
  changes. Owner to confirm JSON at three decimals (alternative scores stay in full).
  _Note 2026-12-03 (a-fix-km, review-k 8):_ per the owner's decision, TSV (was `0.7000`), text, the
  progress line and the QC report (were `70.0%`) and JSON now all print the confidence through one
  `format_confidence`, to three decimals (`0.700`; JSON the number 0.7). Tests at 0.7, 0.9 and the 0.899
  cap require every format to print one value and the label to be that value's. Digits only: no call,
  label or exit code changed on the before/after CLI comparison. A `HaplogroupResult` built by hand
  keeps the label it is given.
  _Note 2026-12-04 (a-root-fix3, review-o 8):_ coverage was printed three ways (JSON full, TSV `.4f`,
  text `.1%`: 16,568 positions read "100.0%"). One `format_coverage`, five decimals, now serves TSV, text
  and JSON (a number): coverage is k/16,569, 6.0e-5 apart, so five tell every k apart (four do not: 8,284
  positions, under 0.5 and warned LOW_COVERAGE, printed 0.5000); tested over every k. Text prints the
  fraction like the confidence (`Coverage: 0.99994`, was `100.0%`). Mean depth likewise (`format_depth`,
  two decimals rounded down, so a mean under LOW_DEPTH never prints as 10.00): TSV was `str()`, JSON
  full, `info` `.1f`. Before/after on 316 CLI runs: only coverage/depth digits changed; no haplogroup,
  label, warning, stderr or exit code.

- [x] **G14** Text output and `info` call every VCF's coverage "unknown (variant-only VCF)" _(m1-skill, 2026-12-09)_  
  `UNKNOWN_COVERAGE_TEXT` in `output/result.py` labels every VCF so, an all-sites VCF and a gVCF included;
  eveHap never measures a VCF's coverage (`vcf.py` sets `coverage_is_measured = False`). Say "unknown (not
  measured for VCF)", or measure it for all-sites VCF and gVCF with H1. A misleading label: 1.1.0 gate.
  _Progress (b-download, 2026-12-09):_ done. The label is `not measured for VCF input`
  (`UNKNOWN_COVERAGE_TEXT`); README, the skill's `info.md` and `classify.md` quote it, and
  `tests/test_skill_facts.py` fails if one of them stops quoting it. Measuring it is H1.
- [x] **G15** Nodes tied within the tolerance are ordered by float noise _(b-invariance review)_  
  `KulczynskiScorer.score_all` sorts on the exact `-score` first; the evidence, path-length and name
  keys break only exact ties. The back-off takes scores within `TIE_TOLERANCE` (1e-9) of the best as
  tied (`backoff.py` `_tied_names`), but which tied node is first is decided by a last-digit
  difference, and it sets `Placement.best`, `backed_off_from` and the order of `best_haplogroups`.
  Fix: sort on the score rounded to the tolerance (or group within it) before the other keys, with a
  test of two nodes whose scores differ by less than 1e-9. Found by the M5 review; not fixed there.
  1.2.0 gate.
  _Done (b-ties, 2026-12-10):_ `score_all` groups scores within `TIE_TOLERANCE` of each group's
  highest (`backoff.tie_groups`), then orders by evaluated states, path length and name; each node
  keeps its own score (5e610c9). Grouping from the top, not rounding to a grid (which splits two
  scores straddling a grid line) or chaining neighbours (which ties a run of steps wider than the
  tolerance), makes the first group exactly what `_tied_names` takes as tied; `_tied_names` and the
  backed-off score cap now measure from the highest score (`best_score`), since the first may be
  up to the tolerance below it. `tests/test_core/test_score_ties.py`. On popmix-fast, base e14ec78
  against 5e610c9: truth simulation 80,000 calls, 0 differ (table.txt the same but its header);
  1000 Genomes phase 3 FASTA, both trees, 5,068 rows, 15 differ, only in the order of
  `alternative_haplogroups` among near-tied nodes; no call moved. Golden tests pass unchanged.
- [x] **G16** `extra_mutations` lists no private insertion _(the HaploScout session; owner ruling R-23, 2026-12-29)_  
  `_described_mutations` (`core/reported.py`) builds the list from `AlleleProfile.get_variants`,
  which gives substitutions and deleted positions; inserted bases are in `AlleleProfile.insertions`
  and were never listed (0 insertion tokens in 73,165 calls of 1.3.2, t20). A reader counting
  private variants cannot see a private insertion.
  _Decided (owner, 2026-12-29):_ "add private insertions in rc1, leave deletion tokens as is".
  _Done (evehapUpdate, 2026-12-29):_ `evehap/core/private_insertions.py`,
  `tests/test_private_insertions.py`. The bases a sample inserts that no expected insertion it
  carries covers are listed, written as an expected insertion is (`Mutation.canonical`), at the
  3'-most anchor where `AlleleProfile.add_insertion` stores them: `10000.1C`, `10000.1CA` (one
  token for an anchor's bases, as the tree's `60.1TT`). Where the call expects part of what is
  inserted, the insertion at an anchor being one event (A34), the expected insertion stays in
  `found_mutations` and the rest is listed from its slot (`2156.2A` beside a found `2156.1A`,
  as the tree's `455.2T`). Where the call expects other bases there, its insertion is in
  `missing_mutations` and the sample's is listed whole, as a substitution to another base is.
  Not listed: microarray input (`observes_insertions` false); an anchor in
  `unknown_insertions` or `unknown_insertion_anchors`; bases not all A, C, G or T; a hotspot
  insertion (`315.1C`, `309.1C`, `524.1AC`, ...), which `exclude_hotspots` drops before the
  sample is classified, as it drops 16519C. Deleted positions stay one token each. Nothing but
  the JSON list (and `HaplogroupResult.extra_mutations`) reads it: no count, warning, score or
  TSV column. On the laptop, base f01916e against this commit, every JSON field compared: the
  129 golden FASTA records on the three bundled trees, 387 rows, 0 differ (the set holds no
  insertion: its records are in rCRS coordinates); 23 public mitoLeaf records
  (t20's `all23.fasta`) on the mitoLeaf tree, 23 rows, 3 differ in `extra_mutations` only, 0 in
  any other field, 3 insertion tokens, each `309.1CT` (JQ702358.1, MZ386932.1, MZ387429.1).
  Those three carry C8 T C6 at 303-315 (309.1C and 315.1C in PhyloTree's notation), which the
  FASTA aligner writes as CT inserted after 309 beside 310C; `310C` was already listed for
  them, and the hotspot exclusion does not see either spelling. Not changed here.
## H. Features

- [x] **H1** Honour gVCF reference blocks or a callable-regions BED for VCF coverage _(PG, PR)_
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-vcfcov, 2026-12-09):_ 371e0a5, docs 3c30e84 (`evehap/adapters/vcf_coverage.py`).
  gVCF: a reference block (ALTs only `<NON_REF>` or `<*>`, or none, with INFO `END`) observes
  POS..END for a sample whose GT there is a reference call with FORMAT `GQ` and least depth
  (`MIN_DP`, else `DP`) not 0; low but nonzero GQ counts (no VCF record has a GQ or depth
  threshold). Every record with a genotype observes its REF span; no-calls, mixed sites (the bare
  0/1 rule, M5) and conflicts stay unobserved. Filtered blocks are skipped unless
  `--include-filtered`. A file is a gVCF when any mtDNA record is a block (the header does not
  decide: joint-called VCFs keep `##GVCFBlock` lines). Multi-sample: each sample's own GT. A
  block END before POS or past 16569 is refused. `--callable-bed FILE` (classify, VCF only, exit 2
  otherwise or for a BED with no mtDNA interval or one past 16569): only BED positions observed;
  calls, mixed sites and insertions outside are dropped; a sample with no called record stays
  `NO_CALLED_RECORDS`. Both measure coverage (TSV, JSON, text, `info` `Positions covered`); a
  gVCF observing nothing is `NA` `NO_DATA`. Deletions move 3' only across observed positions,
  so one at a block edge or at 16569 with 1-3 unobserved stays put (tests). DEVIATIONS D15.
  Tests: `tests/test_adapters/test_vcf_gvcf.py`, `test_callable_bed.py`,
  `tests/test_vcf_coverage_calls.py` (both trees). Real data: gVCFs made with bcftools
  (`mpileup | call -m --ploidy 1 -g 1`, ALT `.` blocks) from the fixture BAMs: ERR1341839 was
  `H2a2a1 0.499` from its gVCF (coverage unmeasured) and is now `L3'4'6 0.182 low`, coverage
  0.08570, as its BAM (`L3'4'6 0.178`, 0.07731); ERR1341819 was `H2a2a1 1.000 high`, now `NA`
  `NO_SUPPORTED_NODE` as its BAM. Plain VCFs unchanged: 1000 Genomes phase 3 chrMT VCF
  (`--include-filtered`, sha256 ab1a8264...) 2,534 rows per tree, rcrs and rsrs, 0 differ on any
  field but provenance; simulation VCF cells (a_vcf, b1_*, b2_mix, b3_*; 400 nodes, both trees)
  5,600 rows, 0 differ in call, quality or outcome (e14ec78 against the branch).
  _Review fixes (b-vcfcov, 2026-12-09):_ a reference call with no evidence (GQ or least depth 0)
  on any gVCF record observes nothing (122d6e1: a merged gVCF gives a zero-depth sample `0/0`
  at another's variant); NO_CALLED_RECORDS with a BED counts only called records meeting it, and
  its text says a BED does not stand in for a gVCF (dc4485a; the owner to confirm `NA` here);
  the BED is read on mtDNA lines only, split on any whitespace, a header line and empty
  intervals skipped, an interval across the origin refused with how to split it (498e77f); a
  one-sample block with no FORMAT depth is judged by INFO `MIN_DP`/`MinDP`, as bcftools writes
  it (612ba58); a malformed END refuses only a gVCF (e308e80); records are noted only once a
  block is seen (461e890: 1000 Genomes VCF read in 97.2 s, 98.5 s before H1, 114 s with the
  first version); the BED is read once per run (3a76823); D15 wording.
  _Re-review fixes (b-vcfcov, 2026-12-09):_ a gVCF of one-position blocks (END=POS, declared,
  which htslib hides) is a gVCF again: a record with ALT `<NON_REF>`/`<*>` always has its END
  read from the text, only no-ALT records skip it before the first block (83cc2df; this also
  makes a one-position block read the same before or after a longer one); records before the
  first block are read again from the file, not held (0a78b2f); a BED whose mtDNA intervals
  are all empty is refused (2caa59b); `VCFAdapter` refuses a BED and positions together, none,
  or positions outside 1-16569 (a4decfe); only a call that observes its position (an ALT, or
  the reference with evidence) counts as a call in the BED (3f1ae72); a depth or GQ declared
  Number=. is read as its one value (e914425).
  _Third review (b-vcfcov, 2026-12-09):_ `VCFAdapter` refuses a directory or a non-regular file
  (a pipe, socket or device) in the command line's words: re-reading a FIFO's records waited
  for a writer forever (33cc514); records read again are checked by POS, and a file that
  changed meanwhile is refused (8e46b94); callable positions must be integers (f4d777e).
- [ ] **H2** A likelihood-based clade posterior, calibrated on the simulation _(PR)_
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **H3** Heteroplasmy and contamination summary _(PR)_  
  Sites with a minor allele at adequate depth, and whether the minor alleles form a haplogroup.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-hetsum, 2026-12-09):_ built (`evehap/core/minor_haplotype.py`; README "Mixed sites and a
  second haplotype"). Design: every row lists its mixed sites (JSON `mixed_site_list`; fractions and depth
  only for reads and VCF `AD`/`AF`, a bare `0/1`, FASTA, HSD and arrays carry presence only). The minor
  haplotype is the sample with each measured mixed site's minor base in place of the major; elsewhere a
  read site stands for it only at 10+ reads with no read of another base (else unobserved). With 3+ such
  sites it is classified by the same classifier (`minor_haplogroup`), and `minor_support`/`minor_conflict`
  count the minor bases that haplogroup carries or not; `minor_verdict` is `second_haplotype` when it
  is neither the call nor an ancestor of it (review, b-hetsum) and carries at least 3 and 75% of them. With `--damage-filter`,
  `damage_removed_mixed_sites` counts sites the filter stopped being mixed. Five TSV columns appended after
  the provenance (39 columns). Always on: the second classification runs only with 3+ measured sites.
  Thresholds chosen on a relaxed run of the deep cells (11,200 samples, 24.1 min on 16 workers): no
  setting from 2 sites / 2 supporting up flagged any of the 8,000 unmixed deep samples (clean, dmg30,
  dmgtail, 10x/20x, with and without the filter; damaged ones show 4-278 mixed sites, whose minor
  haplotype calls the sample's own haplogroup). 3 and 3 were kept over 2 so that two point heteroplasmies
  at recurrent tree sites (152, 16093) cannot make a verdict. At 3/3/75%: mix15 385 of 800 (sister exact
  347, common ancestor 38; 363 of the misses had under 3 measured sites), mix15df 64; 15% from a distant
  lineage (`tests/truth/simulation/minor_summary.py`, not in the grid) 771 of 800 (contaminant 511, its
  own-side ancestor 256, other 4), with the filter 92. With the minor call required to be neither the
  call nor an ancestor of it (review; decided by the coordinator over excluding descendants too, which
  gave mix15 203): mix15 343 (all the sister, 140 of them below a call backed off to the sisters'
  parent; 42 ancestors of the call no longer count), mix15df 28, distant 770, distant with the filter 92,
  unmixed 0 of 8,000 (the relaxed run's rows re-scored offline).
  Review fixes (b-hetsum): a VCF indel's padded allele is never a minor base; a VCF of bare genotypes is
  `not_measured`; a failed summary keeps the call (`minor_verdict` `error`, MinorSummaryWarning); hotspot
  positions are listed but not used; insertion keys and the sample's insertions stay out of the minor
  haplotype; VCF mixed sites have a depth; a tie lists no major or minor; golden rows from e14ec78 pin the
  existing fields. The b71dfbd VM runs are superseded: the proof reruns on the final code.
  Still open: the base/branch row-by-row proof on every existing field over the full simulation, the
  added run time, a real-data run (AADR, 1kg-nygc, HGDP BAMs on the VM), and the deep-cell table rerun on
  the final code (`python -m tests.truth.simulation.minor_summary`; the hotspot rule may move it).
  _Proof (b-hetsum, 2026-12-10, VM):_ base e14ec78, branch 400a0ae; the merge of 1.2-work (b15cc7a)
  changes no call (fixtures against 4f0884e, 552 rows, 0 differ). Truth simulation, 80,000 samples: 0 rows differ on any of the 37 existing fields;
  the new fields are `damage_removed_mixed_sites`, `minor_conflict`, `minor_haplogroup`,
  `minor_support`, `minor_verdict`, `mixed_site_list`. CLI seconds summed over batches: base 41,792,
  branch 42,898 (about 2.6% more). Real BAMs, 1,528 samples from 1,428 BAMs (AADR 100, the same AADR
  100 with `--damage-filter`, 1000 Genomes NYGC 500, HGDP 828), every JSON field but provenance: 0 differ on an existing field,
  all 148 runs exit 0; seconds summed base 66,752, branch 66,091. `minor_verdict` on them
  (second_haplotype / not_shown / too_few_sites): 1000 Genomes 1/33/466, AADR 0/42/58, AADR
  damage-filtered 0/7/93, HGDP 1/84/743. Deep-cell table on the final code
  (`~/evehap/b-hetsum/minor_summary.txt` on the VM): mix15 348 of 800 (all the sister), mix15df 30
  (sister 29, other 1), distant 761 (contaminant 511, its own-side ancestor 247, other 3), distant
  with the filter 93 (contaminant 28, own side 65); d_clean, d_dmg30, d_dmgtail, with and without
  `-df`, at 10x and 20x: 0 of 800 each. docs/method.md and CHANGELOG carry these numbers.
  _Done (b-hetsum, 2026-12-10):_ every row lists its mixed sites and, for read and VCF allele-fraction
  input with 3+ measured minor alleles, classifies them as one haplotype (`minor_*`, five TSV columns
  after the provenance); the call is never changed (decision above: neither the call nor an ancestor of
  it counts, 3 and 75%). Works from the CLI on real data: 1,528 samples from 1,428 BAMs (AADR, with
  and without `--damage-filter`, 1000 Genomes NYGC, HGDP), 0 existing fields moved, 2 flagged `second_haplotype`. Docs moved with D7 to docs/method.md "Mixed
  sites and a second haplotype", docs/outputs.md and docs/thresholds.md.
  _Fix (b-vcfmeasure, 2026-12-10, found in K5):_ a VCF sample with no record giving allele shares (`AD`, or a known caller's `AF`, as `allele_fractions` reads them) is `not_measured` with no mixed site too, as the docs say (owner, 2026-12-10); over 344 rows (every fixture input on both trees, the reads with `--damage-filter`, and VCFs of GT, `AD` and mutserve `AF`), only `minor_verdict` moved, on the 16 GT-only VCF samples without a mixed site (`too_few_sites` -> `not_measured`).
- [x] **H4** Circular genome: reads and sequences spanning 16569/1 _(PG, PD; suspected)_
  _Note (a-adapter):_ deletion placement now wraps (A24), but `deletion_runs` does not join runs across
  the origin, so `16569d 1d` (one 2-bp event) is two runs, each left where it is.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-bam):_ every place the origin matters, each with a test. Wrong before, right now:
  a deletion written on both sides of the origin is one run (f7d90da): `16568d 16569d 1d 2d` (HSD, tree)
  and VCF `16566 GATG>G` + `1 GA>A` stayed put, while `16566-16569d` went to `16569d 1d 2d 3d`; a BAM read
  aligned past 16569 (CircularMapper's output) has its bases there counted at 1 onwards (48624b7;
  they were dropped); a BAM aligned to a reference rotated off the origin (GATK's chrM shifted by 8000) with no M5
  was read as rCRS and called H2a2a1h, exit 0: refused when over 25% of 200+ called positions differ
  from rCRS (16fd9e6, eb93954; heavy damage at 0.1x with 1% errors reaches 3.2%); an insertion at
  the origin wraps like a deletion, `16569.1G` and `16568.1G` are `1.1G` (a9e15c3). Honest and pinned:
  bases clipped across the origin say nothing, positions no read shows are unobserved and out of the
  coverage, a contig extended past 16569 is refused (its length), and a 16569d/1d deletion cannot be
  seen by reads clipped at the origin (they read rCRS at both; no bundled tree has it). Already right
  and pinned: a FASTA fragment 16024-16569 + 1-576 with variants, a deletion and an insertion at the
  origin (ecd4ab6); VCF records at 16569 then 1 (unsorted) read fine.
  _Progress (b-bam, review fixes):_ an indel in the part of a read aligned past 16569 raised IndexError
  (deletion_footprint/insertion_footprint indexed rCRS past its end) on both BAM paths, so one indel
  stopped a CircularMapper BAM: it is now placed at its position from 1, the reads' stretches past the
  end count from 0, and those reads are read for the indel regions near 1 (cd33da8; deletion of 21-22,
  T after 20). A deletion of 16569 and 1 in one read cannot lie in a region and leaves both positions
  unobserved (pinned). The adaptive coverage estimate counts the past-end bases (6e31fbe); the damage
  estimate and library fit skip them (shares over every read's ends; commented). The read filters drop
  past-end bases on both paths (c359e73). `tree_spellings` joins runs across the origin (5031ed8).
  Left: see H9.
- [x] **H5** Wire in or delete `--top-n` and the unreachable adapter options _(AI, PD, PR; reviewer-verified)_  
  `--top-n` is ignored (always 4 alternatives); `min_depth`, `min_base_quality`, `filter_read_ends`,
  `rsid_only`, `fill_reference` are unreachable from the CLI.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-options, 2026-12-09):_ `--top-n N` lists N alternatives in a JSON row, the best-scoring
  nodes other than the call (`Classifier(top_n=...)`, c61db3a); the default is 4, the old fixed list, so
  output without it is unchanged. TSV and text list no alternatives, so `--top-n` with them exits 2 and
  says to add `--output-format json`. `min_depth` was already `--min-depth`. `rsid_only` no longer
  existed. `fill_reference` (and the HSD adapter's reference path, read only for it) is deleted (90bb517):
  it read every position as observed whatever the range. `min_base_quality`, `min_mapping_quality`,
  `filter_read_ends` and `read_end_length` stay as deliberate Python knobs, documented in
  `python-api.md` with every other adapter keyword; a test fails when one is missing (5c5ce78).
  _Note (2026-12-10):_ `filter_read_ends` and `read_end_length` were later deleted under I2 (f4e4869):
  the CLI never set them.
- [x] **H6** Single-stranded library option for damage _(PG)_  
  _Progress (a-damage2):_ done (1827c87): `--library-type double-stranded|single-stranded` on `damage`
  and on `classify` (with `--damage-filter` only, else exit 2; BAM/CRAM only). Single-stranded: C>T
  counted at both molecule ends; the filter drops T near either end of a forward read and A near either
  end of a reverse read. 30% single-stranded damage read 14.2% / 15.4% with the double-stranded model,
  29.5% / 33.2% with the new one. 5x single-stranded, 100 nodes: spurious extras 3.28 (no filter), 1.74
  (double-stranded filter), 0.37 (single-stranded filter), rcrs; rsrs 3.02 / 1.68 / 0.31.
  _Progress (a-adapter):_ the `--damage-filter` help covers single-stranded libraries; a test catches the
  single-stranded reverse-read ends being swapped, which no test did (4b007ad). `evehap damage` reports
  which library fits (0469c86), from the substitutions only one type makes (ds: G>A at a forward read's
  right end, C>T at a reverse read's left end; ss: the other two), in text and `--output-format json`.
  A library is named when only its own signal is above 3% with 95% confidence from >= 10 terminal bases
  (`MIN_FIT_BASES`), else "cannot tell"; it sets the suggested options only, never `--library-type`.
  Measured on 2,100 simulated BAMs (ds/ss, full/half/no damage, 0.05-3x, 0/1% error, 30 seeds): 1,106
  right, 0 wrong, 574 cannot tell (mostly <= 0.2x), none named on undamaged data; below 10 bases one
  sequencing error gave wrong calls. ERR1341839: single-stranded (15/16 against 0/2 bases); NA12878:
  cannot tell. Was: ds data with `--library-type single-stranded` was told to use single-stranded.
  _Progress (a-backoff3):_ `classify --damage-filter` warns `LIBRARY_MISMATCH` (result warnings and a
  stderr line) when the fit names the other library; never switches; silent on "cannot tell" (af501fa).
  One extra pass over at most 10,000 sampled reads (4-28 ms; the filter's own loop drops the terminal
  bases the fit needs). ERR1341839's default run warns (fits single-stranded); still L3'4'6 either way.
  _Progress (a-root):_ the other library's signal is absent only from >= 10 bases (b5489fe, owner
  decision; `Signal.is_absent`, JSON `absent`): on the a-adapter grid (2,100 BAMs) right 1,106 -> 1,068,
  wrong 0 -> 0, cannot tell 574 -> 612, none named on undamaged data. ERR1341839 is "cannot tell" and
  warns on neither library type. Tests kill the six surviving mutations. `measure_libraries` required
  the double-stranded counts whatever `--library-type` said: forward reads ending in C (never G) made
  `damage --library-type single-stranded` exit 1; it now requires the requested model's (0f6e33a). The
  LIBRARY_MISMATCH stderr line follows `-q` like the other per-sample lines; the code stays in the
  result (398069c).
  _Progress (a-py310):_ a library fit that fails for any reason leaves the call standing with "library
  fit not measured: <error>" (462a11e); anything but OSError/ValueError used to drop the classified sample.
  Tests kill the two surviving mutations (except removed; `max_reads` -> 50).
  _Progress (a-lows, 2026-12-03):_ review-j F7: `library` was inserted before `max_reads`, so an old
  positional `measure_libraries(path, 5000)` would have named a library. `library` and `max_reads` of
  `measure_libraries`, and `max_reads` of `fit_library`, are keyword-only; callers updated.
  _Note 2026-12-03 (a-fix-km, review-k 5):_ the "library fit not measured" line now names the file and
  sample, and gives the exception's type when its message is empty; only `OSError` and `ValueError`
  (what `fit_library` raises for a missing, unreadable, truncated, non-alignment or non-rCRS file) are
  a note again, anything else fails the sample. No QC code was added (not decided).
  _Note 2026-12-04 (a-root-fix3, review-l):_ when no library model counted anything, `evehap damage` said
  "neither library model found a reference C or G at a read end", untrue for reads starting on a
  reference G (no model counts a G at the left end; review-l's leftG.bam). It now says "no library model
  counted a read-end base", true for any number of models; tested on both shapes and both models.
- [x] **H7** Write TSV and JSON in one run _(SR, AI)_  
  Both workflows classify each sample twice to get both.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-output, 2026-12-09):_ `classify --json-output FILE` also writes the rows as JSON from the same
  run, beside the `--output-format` output (file or stdout); `--top-n` is accepted with it; the `-o` file or an
  input is refused (exit 2). Each file is byte for byte what a run of its format alone writes: both trees, BAM,
  VCF, FASTA, HSD, microarray and a mixed run (`tests/test_json_output.py`). Both pipelines run evehap once per
  sample (`--json-output` when `json` is set); the Snakemake JSON matches a separate JSON run. Rejected: a
  list in `--output-format tsv,json` (then `-o` must become a stem or a list, and one `--output-format` value
  no longer names one file), and a repeatable `-o` with the format taken from the extension (a second way to
  choose the format, and a guess for `/dev/stdout` or `.txt`). `--json` itself reads as a flag, and
  `--json a.bam b.bam` would have taken `a.bam` as the file to write.

- [x] **H8** Read gzipped FASTA _(owner, 2026-12-09; 1.1.0 requirement)_  
  A FASTA compressed with gzip or bgzip (`.fasta.gz`, `.fa.gz`, `.fna.gz`, `.fas.gz`, `.fsa.gz`, and one found by
  content) is read as the plain file is: the same calls, rows and warnings. eveHap refuses it today with how to
  decompress it (`formats.py`). Test it with every FASTA case the plain tests cover that matters (one and many
  records, rotated, reverse-complemented, fragments, masked), and the README, `--help` and the skill say so.
  _Progress (b-gzip):_ done (4c44eec, 07ca1de). `adapters/fasta.py` `_records` opens a file whose first
  bytes are the gzip magic with `gzip.open` in text mode (BGZF blocks are gzip members), so detection by name
  or content, sample ids, the `input` column, fragments' note and every refusal take the plain path. The B5
  bound holds on the decompressed text, read a piece at a time: a 20 Mb record compressed to under 1 MB is
  refused with a peak under 16 MB. Truncated or damaged gzip data is one failed row, exit 1, naming
  `gzip -t`. `test_fasta_gzip.py`: plain, gzip and BGZF copies of one and many records, rotated,
  reverse-complemented, fragments, N-masked, unrelated and oversized records give the same JSON rows and
  stderr but for the path; TSV likewise. The skill's format table is on another branch (see the report).
  _Review fixes (b-gzip):_ the skill's classify.md lists the five gzipped suffixes as read (89692b7,
  `test_skill_facts.py` reads a file under each). The reading code moved to `adapters/fasta_reading.py`
  (f885df5; `fasta.py` 743 lines). A spoiled file's row says the gzip data "ends early", "is damaged" or "has
  bytes after the compressed data"; the format sniff keeps what decompressed before a cut, so a truncated
  `reads.gz` gets that row, not "Cannot detect format" (93a22e3). A FASTA starting with a UTF-8 BOM is read,
  plain or gzipped (0df0ed2). The heavy comparisons are recorded as slow (durations.json).
- [x] **H9** Indels at the origin the inputs still lose _(b-bam review, 2026-12-09)_  
  A VCF record `1 G TG` (T inserted before position 1, which is after 16569) is dropped without a
  warning: `inserted_after` has no anchor before 1, so the insertion should be read at 16569 (and placed
  by `right_align_insertion`). An insertion window at anchor 1 (`bam_insertion_evidence.window_starts`,
  `left_align_anchor`) does not reach back across the origin to 16569, so a read must span the window
  on the 1 side only. BAM indel regions do not wrap: a deletion at the origin's edge (a `D` right after
  16569, which is 1d; 16569d; 16567-16569d) comes out unobserved, not called; an insertion between 16569
  and 1 is unknown (its region stops at 16569); and anchor 16569 is an unknown insertion in every BAM
  whose reads run past the end, since after wrapping no read segment spans it. The `tree_spellings`
  footprint of a deletion across the origin starts at the run's first position: its 5' piece is not
  left-aligned.
  _Progress (b-bam):_ one read (or a few, below `_is_supported`) deleting 16569 and 1 among many no
  longer leaves both unobserved, and an insertion between 16569 and 1 is unknown instead of absent
  (0b458c9, 32d5bc0).
  _Progress (b-origin, 2026-12-09):_ every defect above fixed. VCF `1 G TG` (and `1 G ACG`) is an
  insertion after 16569, placed by `right_align_insertion` (7a1e55b; `inserted_after` takes the
  genome's length). `tree_spellings` footprints use `deletion_span`, the circular footprint: `16568d
  16569d 1d 2d` reaches back to 16566, `1d` and `16569d` cover both sides (02b0891). BAM insertion
  windows run across the origin (344f32c): anchor 16569 is no longer unknown when reads run past the
  end; a G after 1 may be written after 16568, so reads clipped at 1 leave it unknown (was none). A
  window across the origin is spanned only by reads aligned past the end, kept unwrapped as
  `IndelCounts.across`. BAM indel regions run across the origin where the indel's placements do
  (`deletion_span`, `insertion_span`; 8ea61fc): 1d, 16569d, 16567-16569d and 16569+1 in one `D` are
  called at their 3'-most placement, an insertion between 16569 and 1 is called; `straddling_deletions`
  and `_capped_insertions` are gone. Neither bundled tree has an indel within 40 bases of the origin:
  both trees' clusters are unchanged, and no simulation or truth call changed.
  _Review fixes (b-origin):_ a region after 1 within JOINED_REGION_GAP of the region across the origin
  is moved past 16569 beside it (`_folded`) and `_merged` joins them (ea9b379): read apart, reads past
  the end voted in both, so 1.1GA was called below `--min-depth` and 60 reads clipped at 1 outvoted 6
  past the end. Where `_merged` still reads them apart (joined wider than MAX_REGION_WIDTH, neither
  overlapping nor within READ_ANCHOR), the moved region goes back before 16569 and is read from every
  read (8ee09db; it was read from the reads past the end only). Anchors 1-4 and 16569 in a region not
  across the origin are unknown (5af18a8) unless the reads call an insertion there that cannot be
  written across the origin (`origin_insertions`, 21364aa: T after 4 is called): `_query_span` takes
  the contig's start for a read end, so reads clipped at 1 read them as none there, unlike outside a
  region. So every 16,569-bp BAM covering the origin with no read past 16569
  (RealignSAMFile's output included) has anchors 1-4 unknown; no tree has a site there.
  `_sample_window` and the substitution check in `_windows` wrap (cb37592). Elongated-contig tests
  (01e95ae). Left, recorded: in a linear BAM an indel at the origin is unknown (insertions) or read as
  rCRS (deletions: clipped reads show G at 16569 and 1); a BAM with reads past the end and an indel
  region stopping at 1 (none across the origin) keeps anchors 1-4 unknown though its past-end reads
  could tell them (the region's votes do not say which reads voted); `_event_regions` widens a region
  over the read's own repeat (`_repeated(before, ...)`) and clamps it at 1 rather than wrapping, since
  a read whose widening wraps would put the same indel's region in another frame from its other reads
  (`_agreed` compares edges); `_widened` likewise stops at the contig's ends.

- [x] **H11** Download a tree and name it on the command line _(owner, 2026-12-29)_
  The owner: "we need the ability to download and specify the tree on the command line", in
  place of the tree cache (R2, dropped). Three gaps: (1) only the pinned mitoLeaf commit could
  be fetched; (2) no other tree, Mitotree in particular, and no tree by URL; (3) a downloaded
  tree was two steps and a path. Design: `docs/design/tree-download.md`.
  _Done (tree-download, 2026-12-29):_
  (1) `evehap download --tree-version pinned|latest|COMMIT`, default pinned and unchanged. Another
  version is resolved to a full commit (GitHub API), must load whole in eveHap's mitoLeaf reader,
  and is saved as `mitoleaf_tree.<commit12>.json` with `<file>.manifest.json` (commit, sha256,
  `verified: none`); stderr says it is not verified and that calls can differ.
  (2) `evehap download --url URL [--sha256 HEX] [--name NAME] [--member NAME]`: https only,
  redirects only to https, at most 64 MiB (JSON 32), the name never from the server, a `.zip`
  read for its one tree and never unpacked, checked in memory then written through a temporary
  file, with a manifest (`evehap/tree_fetch.py`, `evehap/tree_commands.py`).
  (3) The data directory (`$EVEHAP_DATA_DIR`, else `$XDG_DATA_HOME/evehap`, else
  `~/.local/share/evehap`; no new dependency; `evehap/data_dir.py`, `evehap/tree_store.py`):
  `download` without `--outdir` writes there, `classify --tree-type mitoleaf` without `--tree`
  reads the pinned tree there and no other version, `--tree NAME` reads the file of that name
  there when it is not an existing path, and `download --list` lists the trees with sha256 and
  source. Shared with `evehap.classify` (`load_run`). The pipelines are unchanged.
  Identity in the output: no new column. `tree` is the path read (a non-pinned mitoLeaf tree's
  holds its commit), `tree_sha256` its sha256; `classify` says on stderr what a manifest
  records and warns, under `-q` too, when the file has changed since.
  Behaviour changed on purpose: `--tree-type mitoleaf` without `--tree` exited 2 ("needs
  --tree PATH") and now exits 3 when the pinned tree is not in the data directory; `download`
  no longer requires `--outdir`. No call moves: the bundled trees and `--tree PATH` are read as
  before.
  Real data, from the CLI, in a scratch data directory outside the repository: the pinned tree
  downloaded (sha256 bc881ced...), then `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz`
  classified with `--tree-type mitoleaf` by name and with the explicit `--tree` path: 129
  rows, the two outputs byte for byte the same. `--tree-version latest` resolved to 25b6076,
  the pinned commit, so latest and pinned are one file today. The 11 earlier commits of the
  tree tried were each refused at download: the reader does not know their spelling
  `5899.1-` (the pinned tree writes `-5899.1`). Not decided: whether to read that spelling.
  Mitotree: published as two zip archives for Haplogrep 3 at `github.com/genebygene/mitotree`
  (release 2026.05.06, CC BY-NC-ND 4.0), each with a PhyloTree-style `tree.xml`, which eveHap
  already reads, so no new reader. No result of running eveHap on it is recorded: nothing built
  from Mitotree is published before its authors approve (GOAL.md decision 3). Open, for the
  owner: an XML tree is scored with `--tree-type`'s weights, not Mitotree's own `weights.txt`;
  `rules.csv` is not read; nothing from Mitotree is committed, bundled or in a test.
  _Owner's rulings (2027-01-02), after the note above:_ R-340, "It can be tagged without the
  mitotree reply."; R-341, the work is non-commercial ("it's non-commercial"); R-342, which
  supersedes R-16 ("TASKS.md only, not user docs"): asked whether user docs may name Mitotree,
  link to its repository and cite it as its README asks, "Yes." `docs/method.md` now does.
  Unchanged: the tree is not bundled, mirrored or converted; nothing built from it is
  published, committed or in a test. The archive's `tree.xml` is PhyloTree-style XML, the
  format eveHap reads: one trial on 2026-12-29 loaded it in a scratch folder, since deleted,
  to see that it reads. No result on Mitotree is kept or published, and eveHap's calls on it
  have not been measured or compared with any tool's.
  _Review fixes (tree-download, 2026-12-29):_ a second `--url` download is kept as "already
  there" only when it asks for what the manifest records (the URL with its query string, as a
  hash; the `--member` asked for, or none; `archive_sha256` read back), else it exits 1 naming
  what is there and `--force`; `--tree-type mitoleaf` without `--tree` exits 3 when the file
  of the pinned name has another sha256 (a 56-node tree under that name called an H1a1 sample
  H with only a warning); reserved names are compared in lower case; an empty `--tree` is a
  usage error; only stored and deflated archive members are read (a forged bzip2 size took
  437 MB); a corrupt member is a failed download; the changed-tree warning is one line.
  _Weights warning (tree-download, 2026-12-29; its own commit, to keep or drop):_ an XML
  `--tree` that is not its `--tree-type`'s bundled tree byte for byte is warned of on stderr,
  under `-q` too: it is scored with that type's weights (`run._warn_of_another_trees_weights`,
  `tests/test_tree_weights_warning.py`). The Build 17 warning (E6) stands alone where it
  applies. No weights option was added.

- [x] **H12** A tree file is scored with its own weights _(lead, 2027-01-02 UTC, owner's R-300: it stays in 2.0.0; R-325: no depth floor)_
  Left open by H11: an XML `--tree` was scored with the weights of its `--tree-type`, made for
  another tree, never with the `weights.txt` that Haplogrep 3 tree packages (and Mitotree's
  archives) ship beside `tree.xml`. Design: `docs/design/tree-own-weights.md`.
  _Done (tree-own-weights, 2027-01-02):_ `evehap classify --tree TREE --weights PATH|none`
  and `evehap.classify(..., weights=...)`; `evehap download --url` of a `.zip` saves the
  `weights.txt` beside the tree member as `<tree name>.weights.txt`, records it in the
  manifest (`weights_file`, `weights_member`, `weights_sha256`), and `classify --tree` then
  scores the tree with it (exit 3 if the file is gone or has another sha256; its name is
  worked out from the tree's, never read from the manifest). Precedence: `--weights`, then
  the recorded weights, then the `--tree-type`'s as before. A `weights.txt` merely lying
  beside a `--tree PATH` is not read; the H11 warning names it. `--weights` without `--tree`,
  with a mitoLeaf tree, or empty exits 2.
  The file is untrusted (`evehap/tree_weights.py`): at most 16 MiB of UTF-8 text, each line a
  mutation spelled as Haplogrep spells one at a position 1-16569, a tab, a weight from 1 to
  10 (a mutation without a line weighs 5.0, which means something only on that scale), no
  mutation with two weights, at least one line naming a mutation of the tree; else exit 3
  and no row. Mutations of the tree without a line and lines naming no mutation of the tree
  are counted in one warning, under `-q` too (each bundled tree with its own file: 0 of the
  first; with another bundled tree's file: 3 to 658). The bundled files are read by the
  lenient reader as before, now as UTF-8.
  Output: `weights_sha256` is the file's (empty for `none`); `options` gains `weights=` only
  on such a run. Scorers, workers and the R29 hand-over: nothing new, the weights are in
  the classifier's table before it is handed on.
  **Decided (owner, R-300):** the tree's own weights stay in 2.0.0.
  **Decided (owner, R-325, 2027-01-02; her words: "Score every row (Recommended)"):** a
  weights file the user supplies, or that a downloaded tree package brings, scores all
  input, low-depth reads included; no 5x floor. The floor was measured for weights eveHap
  derives (R-39, R-312), nothing is measured for a file it is given, and Haplogrep's own
  files for the bundled trees score reads of any depth. Follow-up from the review, not
  done: rcrs17 with its own weights against none on the low-depth cells of the simulation.
  _After the review (tree-own-weights, 2027-01-02; change first, 2 hold, 1 corrected):_ a
  given or recorded file is read once, at most 16 MiB and one byte; the pin, the check, the
  row's `weights_sha256` and the scorer's table all come from those bytes
  (`tree_weights._read_once`; `Classifier` and `KulczynskiScorer` take `weights=`, a ready
  table, and then read no file). Before, the check and the scorer each read the file: one
  whose lines ended in a form feed, a vertical tab, U+0085 or U+2028 passed the check with
  27 weights and was scored with none (`between` P2, exit 0, nothing said), and a file
  replaced while the run started was scored under the other file's sha256, a recorded one
  past its pin. `tests/test_own_weights_once.py`. Bundled and `--tree-type` weights are
  read as before. The three constants of `tree_weights` are in `NOT_THRESHOLDS`. Not done
  (the review's 4, cut by the challenge): naming `<tree>.weights.txt` in the warning when a
  manifest is lost; download saying that it left a second `weights.txt` out.
  Not done: `rules.csv`; the hotspot list of a tree's yaml (every XML tree leaves out
  Haplogrep's list for PhyloTree 17; a separate task, and for Mitotree its list should be
  compared with that one first); `--weights NAME` looked up in the data directory; a
  weights parameter in the pipelines. No Mitotree file was downloaded, and nothing made from
  one is committed or in a test; whether its `weights.txt` passes the check (its range and
  spellings) is not known. (2027-01-02, after the owner's R-340, R-341 and R-342: H12
  itself fetched no Mitotree file and its `weights.txt` is still unchecked; the one trial
  that read the tree, on 2026-12-29, is in the note under H11.)
  Proof, on a laptop (macOS arm64). Base 3545be0 against the branch, TSV, JSON and stderr
  compared byte for byte: the 129 golden FASTA records, `synthetic_samples.hsd` (4) and the
  two fixture BAMs on each of rcrs, rsrs and rcrs17; the hand-written tree given without
  weights and with no `weights.txt` beside it (5); the mitoLeaf fragment (4); 2,534 FASTA
  records (`kg2534.fasta`, sha256 6df01302...) on rcrs with 2 workers: 12 runs, 2,948 rows,
  0 bytes differ. On the hand-written tree (`tests/fixtures/own_weights`, its README works
  the example): 5 calls, 1 moved against `--weights none`, `between` from P2 at 0.881 to P1
  at 0.968, both as worked by hand; against the rcrs weights the same one call moves.
  Real data, from the CLI: Haplogrep 3's `phylotree-rcrs` package files (the bundled Build 17
  tree and weights byte for byte, MIT, copied out as `tree.xml` and `weights.txt`) on the
  129 golden records: with `--weights weights.txt` 129 rows, 0 differ from `--tree-type
  rcrs17` on any field but `tree` and `options`; scored as before H12 with the rcrs weights
  1 of 129 calls differs (NA11893: V23, with its own weights V+@72), and unweighted 4 of
  129. Both engines (`EVEHAP_SCORER=python`) and 1 against 4 workers: the same bytes, on the
  5 and on the 129.
  _Rebased onto `rsrs-weights` (A44), at 940b52f and then at 4244168 (on `empop-notation`,
  B21 and B23), 2027-01-02:_ a tree scored with weights of
  its own, or none, has no stand-in for reads below 5x and no "reads below 5x" note on its
  `Tree:` line: `_low_depth_weights_sha256` follows the weights chosen, and a scorer given
  a table has no `weights_path`, so `KulczynskiScorer.low_depth` gives it none
  (`tests/test_own_weights_once.py`: the 1.2x BAM on a copy of the rsrs tree carries
  `LOW_DEPTH_WEIGHTS` by its tree type and not with `--weights`). A tree file scored by its
  `--tree-type rsrs` keeps that type's stand-in, as on 940b52f.
  Proof after the review and the rebase, laptop: 940b52f against the branch, TSV, JSON and
  stderr byte for byte, the runs above and the 2,534 FASTA records on rsrs too: 13 runs,
  5,482 rows, 0 bytes differ. The hand-written tree (1 of 5 moved, P2 0.881 to P1 0.968),
  the Build 17 package (0 of 129 differ from `--tree-type rcrs17`; 1 of 129 against the
  rcrs weights, 4 of 129 against none), both engines and 1 against 4 workers: as before.
  Again at 4244168, on a Linux box (12 cores, Python 3.12, each commit with its own build
  of the Rust module): 4244168 against the branch, the same 13 runs and the 2,534 records
  of the 1000 Genomes HSD file on rcrs and on rsrs: 15 runs, 10,550 rows, TSV, JSON and
  stderr, 0 bytes differ. The hand-written tree, the Build 17 package and both engines: the
  same counts and the same bytes; 1 against 2 workers there, the same bytes. `options`
  lists `weights=` after `notation=`.

## I. Structure

- [x] **H10** Support CircularMapper's output and reference _(owner, 2026-12-09; 1.1.0 requirement)_  
  CircularMapper maps to an elongated reference (rCRS plus its first N bases, N commonly 500) and can realign
  reads back to rCRS, leaving reads aligned past 16569 (read at 1 onwards since H4). Also needed: (a) a BAM/CRAM
  aligned to the elongated reference without the realign step, whose mtDNA contig is 16,569 + N long, is read
  with positions 16,570..16,569+N as 1..N, not refused by length; (b) the elongated FASTA given as
  `--reference` (alone or inside a multi-sequence FASTA) is recognised as the rCRS, and eveHap uses the
  16,569-bp rCRS part.
  _Progress (b-bam):_ (a) done (f1bd516; fixtures 800f95d). A contig of 16,569 + N bp with 10 <= N < 16,569
  is accepted (`alignments.elongation`); its `M5`, if given, must be that of rCRS + rCRS[:N]; with no `M5`
  the 25% check applies to the 16,569 positions as before. N below 10 stays refused (hg19's chrM is
  16,571 bp). Positions past 16569 are read as 1 onwards by the H4 machinery (pileup and per-read counts,
  indel regions, coverage estimate), the reads fetched over the whole contig. Fixtures made by the real
  CircularMapper 1.93.5 (bwa 0.7.19, samtools 1.25) from ERR1341839's 30 reads and 10 synthetic reads
  across the origin (`tests/fixtures/circularmapper/`, `make.sh`): the elongated BAM (17,069 bp) and its
  RealignSAMFile output give one profile and one depth at every position, and call as ERR1341839.chrM.bam
  does; the damage estimate and library fit equal those of the same reads on a 16,569-bp contig.
  RealignSAMFile writes a read across the origin as two primary records (`<name>A` at 16521 `49M11S`,
  `<name>B` at 1 `49S11M`), each with the whole sequence; the header is 16,569 bp and no read runs past
  16569; each base is aligned once, so each is counted once. (b), the elongated `--reference`, is not
  done here. A CRAM on the elongated reference is not tested.
  _Review fixes (b-bam):_ reads wholly in the repeated 1..N, which bwa writes at mapping quality 0 with
  their copy in `XA` (or `XT:A:R`, `X0:i:2`), are read as RealignSAMFile reads them, so 1-500 is observed
  (f5a92b3; fixtures rebuilt with 16 more synthetic reads in and across 1-500). RealignSAMFile leaves a
  read ending on base N at mapping quality 0 (the read at 441-500), so its output is one read shallower
  there. Only a BAM is documented as read on the elongated rCRS (79a8695). The floor is pinned at
  N = 9 refused, 10 read (19b833f). The damage estimate and library fit read bases past 16569 at their
  position from 1 (bf6f775). An elongated contig of any name is found by its length (2fe9d9c).
  _Done (b-bam2, b-options, 2026-12-09):_ an XA twin counts only on its own strand, and the damage estimate and
  library fit take repeat-twin reads (b-bam2). A CRAM on the elongated rCRS is decoded with the bundled rCRS and
  its first N bases (38c096e; fixture `elongated.cram`). (b): `--reference` (deprecated) accepts the elongated
  FASTA as rCRS, and every input is read against the bundled rCRS (b-options). Only bwa's tags let 1..N be read.
- [x] **I1** One resource resolver and one public entry point _(AI, PD, SR)_  
  Three definitions of the package directory, four FASTA readers, two weights loaders, three contig lists.
  `evehap.classify(path, tree_type=...)` used by the CLI, README and validation.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-resolver, 2026-12-10):_ inventory at c8eab22: seven definitions of the package directory
  (`cli.py:82-83`, `inputs.py:40,43`, `downloads.py:30`, `notice.py:7`, `core/roots.py:44`,
  `core/weights.py:15`, `adapters/bam.py:65`); three readers of the bundled rCRS
  (`core/roots.rcrs_sequence`, `adapters/bam._load_rcrs_sequence`, `FASTAAdapter._load_reference`
  through the sample-FASTA reader) and pysam in the documented Python example; one weights loader
  already (`core/weights.load_mutation_weights`, A17), its bundled paths named twice
  (`BUNDLED_TREE_WEIGHTS`, cli's `TREE_TYPES`); one contig list already (`adapters/contigs`, B9)
  with list copies in `alignments.py:34` and `vcf.py:78`. f63c789: `evehap/resources.py` names
  every bundled file and `TREE_TYPES`; `rcrs_sequence` is the one rCRS reader (FASTAAdapter no
  longer reads `reference_path`, as BAM and VCF already did not). 6c47f9c: the copies use the
  contig tuple. 8289fe6: `evehap.classify(path, *, tree_type=None, ...)`, the CLI's options as
  keywords with its defaults; the command and the function share `check_options`,
  `load_run` and `inputs.file_results` (`tests/test_api.py`). Validation is left on the
  installed `evehap classify`, which it runs as a user does on purpose (it builds no classifier;
  it loads the tree only to score), and takes `TREE_TYPES` from the resolver; the README has no
  Python example since D7, docs/python-api.md and the skill's python-api.md lead with the function.
  Proof, c8eab22 against 8289fe6: every fixture input (4 BAMs, the CRAM, the HSD, 2 arrays, the
  golden FASTA) under rcrs, rsrs and rcrs17, TSV and JSON, and the BAMs and CRAM with
  `--damage-filter`: 12 runs, 870 rows, 0 differ, provenance included; exit codes and stderr the
  same; the 85 error triggers give the same exit codes, stdout and stderr (3 name the copy's own
  install path).
  After review (same branch, 2026-12-10): b2eee81 raises `ReferenceDataError` at the nine exit-3
  sites, caught once in `classify` and once in `info`, so the function no longer swaps
  `sys.stderr` (it was process-wide and unsafe across threads); 1247b0b moves the shared steps to
  `evehap/run.py`, with no click and no exits (`OptionError` is the command's usage error and the
  function's `ValueError`); `api.py` imports neither `evehap.cli` nor click. 5bb18da derives the
  choices and ranges once (`run.OPTION_CHOICES`, `run.OPTION_RANGES`) for click and the function.
  1519ffd classifies each test input once and marks slow cases by hand; f414dec refuses a
  `FASTAAdapter` reference that is not the rCRS and names a link to the bundled rCRS `rcrs`;
  32d5d19 raises `PermissionError` for an unreadable input. cli.py is 834 lines (1,280 at
  c8eab22), run.py 679, api.py 131. Proof, c8eab22 against 32d5d19: the same 12 runs, 870 rows,
  0 differ, provenance included; the 85 triggers, 0 differ (copy path normalised); `classify
  --help` byte-identical.
- [x] **I2** Delete dead and stubbed code _(AI, PD; reviewer-verified with `vulture`)_  
  `core/reference.py` (179 lines, no callers), `score_with_pruning` (116), `output/report.py`,
  `FASTQAdapter` (raises `NotImplementedError`, exported), `RCRS_REFERENCE`, `Mutation.weight`,
  `QC_WARNINGS` codes never raised, "Stub module" docstrings.
  Also unreachable after A7/A19/A20: `BAMAdapter(filter_read_ends, read_end_length, adaptive_quality)`,
  `DamageStats` on `HaplogroupResult.damage_stats` (never set), `DamageFilter.min_damage_rate`, and
  `Phylotree.hotspots` / `is_hotspot` (positions; `hotspot_polys` replaces them).
  _Progress (b-core):_ `PhyloNode.distance_to` (wrong through any non-root ancestor, no caller) is
  deleted (22df886, I11).
  _Done (b-tidy, 2026-12-10):_ already gone before this branch:
  `core/reference.py` (B14), `score_with_pruning` and `adaptive_quality` (I12), `RCRS_REFERENCE`
  (408b34e); every `QC_WARNINGS` code is now raised (`test_every_warning_code_is_raised_somewhere`).
  Deleted here, each with no caller in `evehap/`, `validation/`, `scripts/` or `pipelines/` by grep
  and mypy; after the deletions `uvx vulture evehap/ --min-confidence 80` reports only `cli.py:257`
  `debug` (click's option parameter) and `download_http.py:50` `trace` (`__exit__`'s), both required by
  their signatures: `adapters/fastq.py` (`FASTQAdapter`, exported from
  `evehap.adapters`), `output/report.py` (`QCReport`, exported from `evehap.output`),
  `Mutation.weight` (set from the weights file at load, never read: the scorer reads the file; the
  loader's `weights` threading went with it), `HaplogroupResult.damage_stats`,
  `DamageFilter(min_damage_rate=)`, `Phylotree.hotspots` / `is_hotspot`, the "Stub module"
  docstring of `output/result.py`, and the skill's lines for these and for `distance_to`. evehap/
  169 lines removed, 11 added. Tests that went: `TestPhylotree.test_is_hotspot_true/_false`, the
  `weight` and `min_damage_rate` asserts, QCReport's lines in three `test_reported.py` tests;
  `test_load_with_weights` keeps 1.7/2.5, read through `tree.weights_path`. `tests/test_removed_names.py`
  (11 tests, all failed before). CHANGELOG under Removed (API change). With `weight` gone, mutations
  compare equal regardless of weight: 12 CLI runs (129 golden FASTA, `synthetic_samples.hsd`, the two
  fixture BAMs with and without `--damage-filter`, rcrs and rsrs, JSON) give 274 rows, 0 differ on any
  field but provenance against a2b55d3. No call changed.
  `BAMAdapter(filter_read_ends, read_end_length)` (owner's decision after review; the CLI never set it)
  went in a second commit with `ReadFilters.read_end_length` and `_near_end`. The 17 "per read" cases of
  `test_bam_origin.py` and `test_bam_circularmapper.py` that reached `_count_reads` through it now pass
  the CLI's `DamageFilter()` to `extract_profile`; with `_count_reads` made to raise, exactly those 17
  fail, so each origin case is still asserted on the per-read path. Gone as tests of the filter's own
  effect: the `[]` branch at `test_bam_origin.py:281` (now `[3]` on both paths),
  `test_extract_profile_read_end_filtering`, `test_read_end_filtering_different_lengths`,
  `test_the_read_end_filter_drops_a_deletion_seven_bases_from_a_read_end`,
  `test_read_end_filter_drops_an_insertion_near_a_read_end`, and the default assert in `test_init_defaults`.
  The two fixture BAMs on both trees, with and without `--damage-filter`: 8 rows, 0 differ against a2b55d3.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
- [x] **I3** Typed mutations _(PD, PG)_  
  Substitution / insertion / deletion / back mutation with the resulting state. Carries A8, A9, A10, A13.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-typedmut, 2026-12-10):_ `evehap.core.polys` has `Substitution(position, base)`,
  `Deletion(position, end)` and `Insertion(position, index, bases)` (frozen, slotted): the state
  a mutation reaches. `state_of(position, key)` is the one reader of the internal keys (`G`,
  `-`, `.1A`); each state's `key` and `poly` write them back. `Mutation.state` is a mutation's
  typed state, None for an unscored notation; for a back mutation it is the letter written,
  and the path replay's results carry the state reached (A8). `state_key` and `canonical` are
  written from it. Parsers, one per notation: `parse_poly` (PhyloTree XML),
  `parse_mitoleaf_poly` (A9), `hsd.parse_polymorphism` (now `(ref, state)`; `insertion_index`
  gone), `state_of`. Migrated: F2's scored and informative states hold the typed `Insertion`
  (sorted by (position, key) as before, so every sum is unchanged); the replay (A10, A13
  notations), found/missing, back-off, tree spellings, minor haplotypes, root damage and
  deletion placement read keys through `state_of`; `split_insertion_key` is removed. Left:
  `Mutation` keeps its `kind`/`insertion_index`/`end` fields (the typed state is derived from
  them; replacing them changes the public constructor); the matching keys stay (position, key
  string) pairs, named `StateKey` in `backoff`, `tree_spellings` and `root_damage`. Found and
  fixed (Python API only): a reported extra deletion had kind `substitution` and no `end`.
  Proof against 5a560a5: every fixture input (two ERR BAMs, the
  CircularMapper BAMs and CRAM, F2's simulated BAMs, VCFs, HSDs and FASTAs, the two arrays, the
  129 golden records) under rcrs, rsrs, rcrs17 and the mitoLeaf fixture tree, reads with and
  without `--damage-filter`, JSON `--top-n 5`: 120 runs, 776 rows, 3,686 alternatives, 0 differ
  on any field but provenance (floats by bits), stderr and exit codes the same; the 85 error
  triggers, 0 differ. Golden FASTA, whole CLI on rcrs: 22.39 s base, 22.64 s branch (3 runs
  each); scoring with the tree loaded, s/sample base -> branch: rcrs 0.051 -> 0.049, rsrs 0.042
  -> 0.040, rcrs17 0.043 -> 0.041. Waits for the VM truth simulation.
  _Note (b-typedmut review, 2026-12-10):_ an insertion written with index 0 (`302.0C`; no
  bundled or mitoLeaf tree writes one) keeps its key `.0C` but is replayed in slot 1, so it is
  right-aligned (`309.1C`), as before I3. Refusing `.0` at load, as an unknown notation, is a
  possible separate task; it would change results for custom trees that write it.
  _Review fixes (b-typedmut, 2026-12-10):_ the index-0 slot restored (M1); extra deletions
  built as deletions (M2); the (position, key) aliases renamed `StateKey` (L1); docs for
  `Mutation.state`, an index-less insertion's key and the reversed `Deletion` / empty
  `Insertion` (L2, L3, L5). The 120 runs again against 5a560a5: 776 rows, 0 differ (43 rows
  carry 91 extra deletions), exit codes and stderr the same.
  _Done (b-typedmut, 2026-12-10):_ on popmix-fast against 5a560a5, at ec8e13a and again at
  0a01634: 80,000 simulated calls, 0 differ; 7,602 1000 Genomes FASTA rows under rcrs, rsrs
  and rcrs17, 0 differ. `Mutation` keeps `kind`, `insertion_index` and `end`; refusing `.0`
  insertions would be a separate results-changing task.
- [x] **I4** File and function size; immutability _(AI)_  
  `classifier.py` 928 lines; 24 functions over 50 lines (`BAMAdapter.extract_profile` 316); mutable
  dataclasses; `_save_metadata` mutates its argument.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-size, 2026-12-10):_ `tests/test_code_size.py` guards it: no module in `evehap/`
  over 800 lines (`cli.py` 831 -> 738, `adapters/bam_indels.py` 1025 -> 516, `adapters/vcf.py`
  1002 -> 785, `core/backoff.py` 867 -> 665; the largest is now `vcf.py`), no function over 50
  lines (21 were, the longest `info` 81; none is excepted, so `LONG_FILES` and
  `LONG_FUNCTIONS` are empty), and every dataclass frozen but two: `region_alleles._Reading`, a
  cursor local to one `read_allele` call, and `vcf._SampleState`, an accumulator over one pass of
  the records local to `VCFAdapter._read_profiles`. `HaplogroupResult`, `PhyloNode`,
  `IndelCounts` and `_Alts` are frozen. New modules `cli_text.py`, `cli_version.py`,
  `adapters/bam_indel_regions.py`, `adapters/vcf_records.py` and `core/branch_evidence.py`; the
  old modules re-export every moved name. `_save_metadata` no longer exists. Still mutating
  arguments: the profile builders the adapters fill in place (`AlleleProfile`, the BAM counters,
  `_SampleState`) and the tree loaders adding children to their parent node; left as builders.
  Base 946f88b and branch compared on the golden FASTA, `synthetic_samples.hsd`, ERR1341819 and
  ERR1341839 with and without `--damage-filter`, the CircularMapper BAMs and CRAM, both arrays, a
  VCF with indels and AD, and the mitoLeaf fixture tree, each under rcrs, rsrs and rcrs17: 60
  classify runs, 592 rows and 2,871 alternatives, 0 differ; 111 other outputs (`info`,
  `version`, every `--help`, `damage`, the 85 error triggers), 0 differ byte for byte.
  Scoring time per sample of the golden FASTA's 129 (as F2: the best of 3 passes, base and branch
  interleaved 4 times), base -> branch: rcrs 0.0478 -> 0.0470 s, rsrs 0.0407 -> 0.0403 s,
  rcrs17 0.0403 -> 0.0397 s, within the runs' noise.
  _Review fixes (b-size, 2026-12-10):_ `PhyloNode` and `HaplogroupResult` keep `__hash__ = None`,
  unhashable as they were before they were frozen (tested); `evehap.adapters.vcf` re-exports
  `AltKey` and `PLAIN_BASES` again; the skill's Python API page calls both classes frozen, and the
  CHANGELOG names `defining_mutations` as filled in place and warns that patching a moved
  constant at its old path no longer reaches its readers; an empty `TYPE_CHECKING` block, a
  split literal and a docstring's parameter name are fixed. Against 946f88b again: 592 rows and
  2,871 alternatives, 0 differ; 111 other outputs, 0 differ. Not ticked: the 80,000-sample comparison is the owner's.
  _Done (b-size, 2026-12-10):_ on popmix-fast against 946f88b at f588cd7: 80,000 simulated
  calls, 0 differ; 7,602 1000 Genomes FASTA rows under rcrs, rsrs and rcrs17, 0 differ. The
  review fixes after it are docs, the restored `__hash__ = None`, two re-exports and dead code.
- [x] **I5** Name or cite every constant _(AI, PR)_  
  0.33/0.67, the 0.7/0.5/0.3 coverage steps, quality 0.9/0.7, default weight 5.0, depth bonus, 3% ancient
  threshold, 10% heteroplasmy, alignment scores.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-tidy, 2026-12-10):_ 0.33/0.67 and the depth bonus are gone (A17 68baff9, A22); the score is
  the plain mean of the two Kulczynski shares. The rest were already named; each now gives its source:
  `reported.HIGH_QUALITY_SCORE`/`MEDIUM_QUALITY_SCORE` 0.9/0.7 (chosen, 9eb8e99; G1, H2),
  `reported.COVERAGE_FACTORS` 1.0/0.7/0.5/0.3 at 50/25/10% (chosen, 795a6b0; kept by G1),
  `scorer.KulczynskiScorer.DEFAULT_WEIGHT` 5.0 (chosen, 9eb8e99; inside Haplogrep's 1-10 weights),
  `damage.ANCIENT_EXCESS` 3% (chosen, 9eb8e99; applied to the excess since A14),
  `profile.HETEROPLASMY_THRESHOLD` 10% (chosen, 9eb8e99); the alignment scores are I13's. None is tuned on
  data. Comments only: no value changed, `docs/thresholds.md` already lists each, and the tests of
  `reported`, `scorer`, `damage`, `profile` and the thresholds pass with slow ones included. No call changed.
- [x] **I6** `classifier.py` tells VCF input by its format string _(reviewer)_  
  `profile.source_format == VCF_FORMAT` picks `NO_CALLED_RECORDS` over `NO_DATA`; the property that
  matters is `not profile.coverage_is_measured`.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-core):_ the rule is `coverage_is_measured` and `VCF_FORMAT` is gone (1efa231). No adapter
  reached a wrong warning (only the VCF adapter leaves coverage unmeasured, and it names its format
  "VCF"); a profile built in Python did: `source_format="vcf"` with unmeasured coverage got NO_DATA, and
  "VCF" with measured coverage got NO_CALLED_RECORDS (`tests/test_core/test_no_data_warning.py`, 3 of 6
  failed before). No call changed.
- [x] **I7** `copy_with` shares `AlleleObservation` objects between the copy and the original _(a-damage2; by reading)_  
  `profile.py` `copy_with` copies each container shallowly; the observations (mutable dataclasses with
  an `alleles` dict) are the same objects in both profiles, while the docstring says changing the copy
  leaves the original as it was. Nothing mutates them today. Fix: freeze `AlleleObservation`, or say so.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-core):_ `AlleleObservation` is a frozen dataclass and its `alleles` a read-only copy
  (`MappingProxyType`) of those given (d85667e); the adapters already used `dataclasses.replace`. Four
  tests in `test_profile.py` failed before (changing the copy's allele or field, the original's alleles
  after, the caller's dict after). Building 16,569 observations costs about 6 ms more. No call changed.
- [x] **I8** `cli.py` is over 800 lines _(a-adapter)_  
  914 lines after the damage report moved to `output/damage_report.py`; `classify` and the download
  helpers could move out the same way.
  _Note (a-backoff3):_ 939 lines after the library-mismatch warning (H6).
  _Progress (a-root):_ the download command and its helpers moved to `evehap/downloads.py` unchanged
  (c7aea28); cli.py 641 lines, help and download/version output byte-identical. `right_align_deleted`
  (63 lines) split into three under 50 (ca2e491; equal results on 20,000 random runs).
  _Progress (a-py310):_ `classify()` 186 -> 49 lines (39 of them signature and `--help` docstring), nine
  helpers under 50 (a6ba003). 92 invocations compared (PYTHONHASHSEED=0, see G13): 91 byte-identical; the
  92nd, `-o` into a missing directory, is the same uncaught FileNotFoundError with other frames. cli.py
  682 lines.
- [x] **I9** The py310 upgrades in `evehap/` _(a-py310)_  
  With ruff's target at py310 (9026eab), `ruff check evehap/` finds 523: UP006 286, UP045 135, UP035 88,
  B905 10, UP033 3, UP007 1 (441 auto-fixable). They are ignored for `evehap/**` in `pyproject.toml`
  until one mechanical pass, when `backoff.py`, `alignments.py` and `library_fit.py` are not under review;
  each `zip` needs `strict=` chosen, not guessed. Then drop the ignore.
  _Note 2026-12-03 (a-fix-km, review-k 6):_ B905 is out of the ignore list (a bug rule, not an upgrade).
  The 10 `zip` calls have `strict=`: True for 8 equal by construction (rCRS/RSRS 16,569 bp; lengths
  checked in `make_polarity`; pysam references/lengths; count_coverage's 4 arrays; a site's 4 counts;
  Biopython's two block lists; the two read ends; VCF alleles and their fractions, built at
  `len(alleles)`), False for 2 (the spine's consecutive pairs; REF and an allele of another length).
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-py310, 2026-12-10):_ with the ignore off, `ruff check evehap/` found 1,472: UP006 851,
  UP045 414, UP035 198, UP007 5, UP033 4; now 0, and the `evehap/**` ignore is gone. ruff's safe
  fixes, then F401 for the 206 typing names left unused; by hand, `typing.AbstractSet` as
  `collections.abc.Set` and the runtime alias `polys.State` as `X | Y`. Nothing in `evehap/` reads
  annotations at runtime. 62 files: ASTs with annotations, typing imports and the cache decorators
  stripped are equal to 01688c2's. CLI on the golden FASTA, `synthetic_samples.hsd`, both ERR BAMs,
  both array fixtures and a 3-sample VCF (rcrs, JSON, `--top-n 5`): 140 calls, 0 differ.
- [x] **I10** The remaining no-call results are built by mutation _(a-root-fix2; by reading)_  
  `classifier._no_call` extends the warnings of a fresh result, and `Classifier.classify` sets
  `damage_filtered` and `damage_masked_bases` on every result after it is built. The back-off's NA row is
  built whole since 260524b; these two should be too. classifier.py is 785 lines.
  _Note 2026-12-04 (a-root-fix3):_ classifier.py split (1157dca): `scorer.py` (KulczynskiScorer, 450
  lines), `pruning.py` (tree-guided pruning, unused by classification, 130), `weights.py` (64);
  classifier.py 179, still exporting `KulczynskiScorer` and `load_mutation_weights`. Results are now
  built whole: `_no_call`, `classify()` (damage fields) and ROOT_ASSUMED use `dataclasses.replace`;
  `reported.placed_result` constructs its result once (mutations from `_described_mutations`). 316 CLI
  runs byte-identical, and every field of 24,000 review-c/review-g samples x 2 trees unchanged.
  Left: `inputs.warn_on_library_mismatch` still appends LIBRARY_MISMATCH to the result it is given; the
  pruning function is 85 lines, moved as it was.
- [x] **I11** `PhyloNode.distance_to` counts every distance through the root _(a-valid14; checked)_  
  `evehap/core/phylotree.py:125-154` walks the other node's path from the root and stops at the first
  node it shares with this one, which is always the root: siblings b and c under a, under the root, are
  4 apart instead of 2. The tests (`tests/test_core/test_phylotree.py:115-136`) use only the root's
  children, where the answer is right. Nothing in `evehap/` calls it and the validation scorer does not
  use it. Fix the walk (the deepest shared node) or delete it with I2.
  _Progress (b-core):_ deleted with its three tests and SPEC.md entry (22df886); grep finds no caller in
  `evehap/`, `validation/` or the test helpers. Noted under I2. No call changed.
- [x] **I12** Code the CLI never reaches _(a-docs26; checked by review-docs26)_  
  Pruned scoring (`core/pruning.py`: `EXCELLENT_SCORE`, `MIN_SCORED_BEFORE_STOP`, `min_score=0.15`) runs
  only with `use_pruning=True`, and `classifier.py:188` passes False. `ADAPTIVE_THRESHOLDS` and
  `ESTIMATE_QUALITY` in `adapters/bam.py` run only with `BAMAdapter(adaptive_quality=True)`, which nothing
  sets. `tests/test_readme_thresholds.py` exempts them. Delete them, or wire and document them.
  _Progress (b-options, 2026-12-09):_ both deleted, with their exemptions: `core/pruning.py`,
  `score_with_pruning` and `score_all(use_pruning=)` (ea4bb6f); `BAMAdapter(adaptive_quality=)`,
  `ADAPTIVE_THRESHOLDS`, `ESTIMATE_QUALITY` (f710a06). No caller existed outside their own tests.
- [x] **I13** The FASTA aligner repeats the alignment scores as literals _(a-docs26)_  
  `adapters/fasta.py` `_get_aligner` writes 2/-1/-10/-0.5 inline, not the constants in
  `region_alleles.py`; the README's Thresholds gives one set for both. Use the constants.
  _Done (b-tidy, 2026-12-10):_ `_get_aligner` sets its scores from `region_alleles`' four constants. The
  local alignment that judges a record with few anchors (`fasta_placement`) wrote its 1/-1/-4/-1 twice,
  for Biopython and for parasail; they are `LOCAL_MATCH_SCORE`, `LOCAL_MISMATCH_SCORE`,
  `LOCAL_OPEN_GAP_SCORE`, `LOCAL_EXTEND_GAP_SCORE`, listed in `docs/thresholds.md`. `fasta_alignment.py`
  has no scores of its own. `tests/test_adapters/test_alignment_scores.py` (8 tests, all failed before:
  each aligner kept its literal). Values unchanged; the FASTA, indel-region and threshold tests with slow
  ones included pass unchanged (641 passed, 3 skipped: parasail is not installed on the laptop). CLI on
  the 129 golden 1000 Genomes FASTA records (`tests/fixtures/golden/`), rCRS tree: 129 calls, 0 differ on
  any field against a2b55d3. No call changed.
- [x] **I14** AADR double-stranded libraries: diagnose the back-offs _(lead, from C3)_  
  On rcrs, exact among rows with no LOW_DEPTH/LOW_COVERAGE: ss 19/21, ds.half 7/10, ds.minus 4/10. Most of
  the ds gap is depth and UDG treatment (README, Real data), but about 6 ds misses with enough reads back
  off with `HETEROPLASMY` (T2a1b1a1->T2a1b1, U5a2a1->U5a2a, J2b1a2a->J2b1a, H10d->H10a, J1c4->J1c).
  Run `evehap damage` on the kept slices on the VM and check whether the minor alleles behind each
  back-off are the damage pattern; if so, keep read-end C>T/G>A out of mixed sites for ds libraries,
  tested on the simulation's damage axis and a larger ds set. Two other-lineage calls at good depth
  (H6a1a->T2; I2051, JK2067 K1a4a1b->H1+152) look like contamination or AADR labels.
  _Progress (b-damage, 2026-12-09):_ done. Diagnosis: `docs/validation/i14-aadr-ds-diagnosis.md` (damage
  decides I15556, X16 and scy193; X05 and I11542 are coverage; I2051, JK2067 and Falkenstein label or
  provenance). Fix (84c4e6e): with `--damage-filter`, a site's minority bases that are a damage-type change
  from its majority (ds: C>T or G>A in read orientation; ss: C>T) leave its counts at any distance from
  the read end, in single-base and indel-region counts alike; nothing changes without the filter.
  Simulation (cf693df, 512335e; full run ee78e94): 12 deep cells, 50-base reads at 10x/20x. Less specific
  with the filter: dmg30 0.1% (1 of 1,600; 0.9% without), long tail 0.0% (2.6% without; 1.2% with the
  read-end mask alone), clean 0.0%; wrong 0 in every deep cell. Guard (15% sister haplotype, 20x): wrong
  0 with and without, exact 50.9% -> 81.8%. Against c945ea4 every call outside the `df` cells is unchanged
  (clean, e05, e2, dmg10, dmg30, a, b with b1_ct_bam30, c); of 16,000 `df` calls 17 change (13 to exact,
  4 to a deeper ancestor) and one call's quality rises (rcrs d_dmg30df_1x_50 H1c17 stays H1c, low to
  medium). AADR (cf626c1): ds and other exact 36 (plain) / 38 (old filter) -> 41 of 70 by the
  diagnosis's scorer, as the prototype; the set differs by I11040 gained and I12980 lost, both from the
  read-end mask. README Real data: rcrs 38 -> 41 of 71, rsrs 36 -> 39 of 69; ss unchanged.
  _Decided (owner, 2026-12-09):_ no cap on the dropped minority in 1.1.0; a cap (e.g. drop only a minority
  under 30%) was considered and deferred until users ask for one. The README documents the limit.
- [x] **I15** A BAM's sample name can be a FASTQ file name _(a-valid14, from C3)_  
  For 27 of 100 AADR BAMs the read groups' `SM` is not the individual (e.g.
  `AL_JK_2067_S0_L005_R1_001.fastq` for JK2067). eveHap reports what the file says; consider a warning
  when `SM` looks like a file name.
  _Progress (b-bam):_ done (738ef77): `SAMPLE_NAME_IS_FILE_NAME` when the one sample the read groups
  name ends (any case) in .fastq or .fq (alone or with .gz, .bz2 or .zst; .bz2 and .zst in 8f35032),
  .bam, .sam or .cram; `sample_id` stays the SM. A file-name fallback (no SM, or pooled) is not warned. `--sample-id` is refused for BAM, so the
  warning says to set SM (samtools addreplacerg) or rename `sample_id` in the output.

## K. Tests

- [x] **K1** No test asserts a haplogroup on the bundled trees; 24 of 32 mutants survive _(AI, PD, PR, PG; reviewer-verified)_  
  A classifier that always answers `H2a2a1`, a loader that drops every mutation, and a VCF adapter that
  skips every record all pass. Coverage 62% (`vcf.py` 20%, `cli.py` 30%). Fix: golden fixtures built from
  the tree, asserted through the CLI for every format and both trees; every A and B task lands with its
  failing test first.
- [x] **K2** Tests that cannot fail, placeholders and machine paths _(AI, PD, PR; reviewer-verified)_  
  `test_cli.py` bodies of `pass`; `>= 0` and `isinstance` assertions; 20 skips and all 30 integration tests
  need `/home/a/...`; `test_bam.py:223` looks in a directory that does not exist; `conftest.py:90` names a
  `.txt` that is a `.yaml`.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-tests, 2026-12-09):_ done. The `pass` bodies and the tree-type tests on an empty `.bam` are gone or
  call a node on each tree (bf1ebd7). The extraction tests in `test_bam.py` (marked integration, on a private HGDP BAM;
  `:223` looked in a missing `tests/test_adapters/fixtures`) run on the fixture BAM and check what each option does
  (4f182ee). The 15 `test_fasta`/`test_vcf`/`test_damage` tests that skipped without private data run on files written
  from the tree (e430706). conftest's `phylotree_path` (`.txt` for a `.yaml`), `sample_bam_path` (a missing
  `data/test/sample.bam`), four unused private-data fixtures and three the integration tests shadow are gone; the 30 integration tests stay skipped, the
  reason naming the private path (c05f5a0). `isinstance`, `len > 0`, `>= 0` and `is not None` assertions with a known
  value assert it; four tests named for a coverage-based confidence adjustment the classifier does not make became one
  test of the reported coverage (2d3f613). No bug found. The fast tier's skips are now snakemake absent (5), an empty
  regression set, and two that need a source checkout or an installed copy of it.
- [x] **K3** Test the built wheel, not the checkout _(SR, PD, PG, AI)_  
  A CI job that installs the wheel in a clean, read-only environment and runs the truth test from outside
  the repo. Would have caught B1 and B2.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-tests, 2026-12-09):_ done (7182e5f). ci.yml's `installed` job (the build waits on it) and release.yml's
  build step install the wheel in a new venv, make the package read-only and run `tests/installed/test_installed.py`
  copied outside the checkout (`python -I`, pytest rooted there, no config): imports from site-packages, the .fai
  shipped, `evehap version`, rCRS a high H2a2a1 on both trees, a J1c2 FASTA and a synthetic J1c2 BAM high J1c2 on
  the installed reference's sha256, the fixture BAM read, `install-skill` into a temporary HOME. 11 tests, 8 s; with
  the .fai removed from the install 6 fail. `pytest.ini` leaves `tests/installed` out; `test_workflows.py` requires both.
- [x] **K4** One pytest configuration _(PD, AI, SR)_  
  `pytest.ini` overrides `[tool.pytest.ini_options]` and they disagree.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Done (b-tidy, 2026-12-10):_ pyproject's table was already removed under L11 (a9c5bbc); `pytest.ini` is the
  one configuration (pytest reports `configfile: pytest.ini` and no "ignoring" line).
  `tests/test_repository_hygiene.py` asserts `pytest.ini` exists and, for every other name in pytest's
  `CONFIG_LOADERS_BY_NAME` (`pytest.toml`, `.pytest.toml`, `.pytest.ini`, `pyproject.toml` with
  `[tool.pytest]` or `[tool.pytest.ini_options]`, `tox.ini`, `setup.cfg`), that the file is absent or its
  loader finds no configuration (an empty stray `pytest.toml`, which overrides `pytest.ini`, fails it). Against a2b55d3, `pytest --co`
  by default (4,557 -> 4,570 of 4,564 -> 4,577, 7 deselected) and with CI's
  `-m "not integration and not simulation and not slow"` (3,411 -> 3,424, 1,153 deselected) differ only by
  the 13 tests I13 and K4 add; `pytest --markers` is the same. No command changes.
- [x] **K5** Equivalence tests _(PD)_  
  Same sample across formats, CLI against API, TSV against JSON, single against multi-sample, and the
  exit-code table.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Progress (b-equiv, 2026-12-10):_ five modules, `tests/test_equivalence_*.py`, beside M5's
  `tests/test_invariance.py`. Formats: FASTA against a VCF with `AD`/`DP` and a BAM (both trees,
  6 seeded nodes and a heteroplasmy); each allowed difference cites the doc words, checked by a
  test. Samples: a sample after an L0 sample with 80 mixed sites (VCF, HSD, FASTA, and by
  `--sample-id`), and a BAM after a damaged one (`--damage-filter`) or a two-person mixture, get
  their rows alone. TSV against JSON: every fixture input (the golden FASTA slow), the reads
  under `--damage-filter`, mixed sites and a failed row. Exit codes: each row of `classify
  --help`'s table triggered (M7's triggers for 0-3; 130 and 141 here), and every trigger's code,
  every `sys.exit` in the package and the `EXIT_` constants in the table. Found: a bare-genotype
  VCF with no mixed site has `minor_verdict` `too_few_sites` where the skill's classify.md says
  `not_measured` (xfail strict, for the owner); the same breaks M5's slow
  `test_one_sample_in_every_format_gets_one_row` at c8eab22. Left: CLI against API waits for I1;
  add `evehap.classify` to `ENTRY_POINTS` in `tests/test_equivalence_api.py` (one line), then tick.
  _Done (b-equiv, 2026-12-10):_ merged 1.2-work at ea60209 (I1, b-vcfmeasure). `evehap.classify` is in
  `ENTRY_POINTS` and equals `classify --output-format json` on every field, `input`, `tree` and
  `provenance` included (BAM, HSD, FASTA, VCF; both trees); the lower-level `Classifier` path stays exempt
  from those three. The bare-VCF finding was fixed on b-vcfmeasure (H3), so its xfail is gone. 104 tests
  in the five modules, 18 in the fast tier (under a second together), 86 slow (about 2.7 minutes). Fast
  tier 4,324 passed, 16 skipped; the five modules with `tests/test_api.py`, `tests/test_invariance.py`
  and `tests/test_minor_summary_vcf.py` under `-m ""`, 206 passed. Tests only: no CHANGELOG line.
  _Review (b-equiv, 2026-12-10):_ merged 1.2-work at 5a560a5 (F2), then M1-M4, L1-L6 and L8 one
  commit each. Every baseline runs before any loud sample and is checked by hand (J1c2, no mixed
  site, its format's minor verdict); a module global leaking the last summary passed all 28 old
  tests and fails 14 new ones. The exit scan sees `raise SystemExit`, click's `Exit` and
  `os._exit` (17 exits); low depth and the BAM's mean depth are checked by value, from
  `write_bam`'s tiling (89 positions, 19.88). 153 tests in the five modules and
  `tests/test_truth/test_samples_vcf_with_depths.py`, 23 fast, 130 slow; under `-m ""` 153 passed
  in 126 s (was 161 s for the five). Fast tier 4,338 passed, 16 skipped.
- [x] **K6** Lint and type-check everything tracked _(PD, AI, SR; reviewer-verified)_  
  92 ruff errors in `tests scripts validation` (one is the C1 crash); 15 mypy errors, hidden in CI because
  pysam is not installed in the lint job.
  `mypy evehap/core` also reports 7 errors at `adapters/bam.py:135` through imports (resolved in
  K6: gone with pysam installed, and the pysam override now fails loudly without it).
  _Note (a-py310):_ at ruff target py310 `ruff check tests/` reports 98: 85 are the py310 upgrades (UP006
  34, UP035 27, UP033 11, B905 7, UP045 6), then F841 7, E741 2, C401 2, B007 2. `black --check tests/`:
  2 files (`test_cram.py`, `test_cram_reference.py`); `ruff format --check tests/`: 10, as ruff format and
  black disagree. Pick one formatter.
  _Progress (ticks15, 2026-12-07):_ `ruff` is clean on `tests/` and CI lints it (4b0ff61). Left: `scripts/` and `validation/` are not
  linted, the `mypy` errors through `adapters/bam.py:135`, and the choice of one formatter.
  _Decided (2026-12-07):_ moves to 1.x. The 1.0.0 gate is A, B, C and G plus the D and L tasks needed to publish, unless this blocks one of them (the decisions block "Made by the owner on 2026-12-07").
  _Decided (b-lint, 2026-12-10):_ black is the one formatter, as CI and AGENTS.md already had it.
  `ruff format --check` would change 24 of the 387; nothing runs it (no pre-commit config,
  Makefile or doc names it). Do not add it.
  _Done (b-lint, 2026-12-10):_ 387 tracked `.py` files; before, ruff and black skipped `scripts/`
  (4), `validation/` (7) and `docs/review/` (1), and mypy checked only `evehap/`. Before / after:
  ruff `scripts/` 54 / 0, `validation/` 0 / 0, `docs/review/` 0 / 0; black `scripts/` 3 / 0,
  `docs/review/` 1 / 0; mypy `scripts/` 11 / 0, `docs/review/` 15 / 0, `validation/` 0 / 0,
  `evehap/` 0 / 0 with pysam installed (CI's lint job installs it, `-e .`). The `adapters/bam.py`
  errors appear only without pysam (4 at lines 155-156 now), so `[[tool.mypy.overrides]]` makes a
  missing pysam an error instead of Any. CI and release run the same three commands, and mypy
  reads its paths from `[tool.mypy] files` in `pyproject.toml`. `tests/` is not type-checked:
  126 errors in 65 files, opened as K9. `tests/test_workflows.py` fails if a tracked
  `.py` file is outside the linted paths, outside mypy's (bar `tests/`), if the two workflows'
  commands differ or AGENTS.md does not give them. No script changes what it does: each `--help`
  is the same, `generate_23andme_from_vcf.py` writes the same files from a small VCF,
  `build_tracker.py` the same page from TASKS.md, and `validation.run_validation` and
  `validation.rescore` ran on the two fixture BAMs (validation/ itself is unchanged).
  Fast tier 4,346 passed, 16 skipped. Tests and CI only: no CHANGELOG line.
- [x] **K7** The left-aligned VCF writer can shift a deletion across the sample's own SNP _(lead; found in A1 work)_  
  `tests/truth/writers.left_aligned_deletion` moves a deletion left past a neighbouring substitution of the
  same sample, so the file is not the node: L0d2b1b (both trees), L1c1c*1 and L1c2b2*2 (rcrs) are called
  their parent. Stop the shift at the sample's own variants.
- [x] **K8** CI takes 45-50 minutes a job _(lead, 2026-12-09)_  
  Measured from the timestamps in the CI log of 5802d98 (Ubuntu 3.12): the suite is 155 worker-minutes, and a
  GitHub runner has 4 cores; six jobs (3.11-3.14, macOS) each take 40-50 minutes. 2,531 of 3,466 tests take under
  1 s (4.4 worker-minutes together); about 900 take the rest, most of them a FASTA through the aligner (5-10 s a
  test, F1/F3) or a truth test that runs the whole program. Worst files: `test_determinism.py` 13 min (2 tests;
  each masked FASTA record aligns, 5 s a record locally, 60% of it the two reverse-strand local alignments in
  `fasta_placement._judged_reverse`), `test_adapters/test_fasta_genome_ends.py` 11 min,
  `test_truth/test_tree_spellings_round_trip.py` 9.5 min, `test_fasta_ambiguity.py` and `test_fasta_placement.py`
  4.5 min each. The repository is public, so standard runners are free and up to 20 jobs run at once.
  Plan: (1) mark tests over about 1 s `slow` (the marker is in `pytest.ini`); 3.11-3.14 and macOS run the rest, about
  3 minutes a job, and a test keeps the fast tier fast. (2) The full suite once, on 3.12, split by `pytest-split` over
  about 6 parallel jobs from recorded durations, distributed per test rather than per file; shorten the determinism
  test's masked FASTA, checked to still fail on the old rounding. A run then takes about 8 minutes. (3) is F1/F3.
  _Decided (2026-12-09):_ the owner wants CI to take a few minutes; (1) and (2) now, before the release's own CI runs, (3) in 1.x.
  _Progress (lead, 2026-12-09):_ (1) and (2) in both workflows. `tests/durations.json` holds each test's seconds from that
  CI log (two ids GitHub masked are left out); `tests/slow_tests.py` marks `slow` any test recorded at 1 s or more
  (965 of 3,502), and is pytest-split's durations file for 8 shards on 3.12 of about 19 worker-minutes each. The
  fast tier took 73 s on 4 local workers. libhts-dev is no longer installed (pysam's wheels carry htslib; macOS never
  had it); ci.yml caches pip, release.yml does not. The determinism test is unchanged: its 6.7 minutes fit a shard.
  First run (4bf2a01): 12.5 minutes, from about 50; fast tier 2-6 minutes a version, 8 shards 5-12 minutes, 3,453
  passed. The 12-minute shard holds the determinism test (F1/F3 would shorten it).
- [x] **K9** Type-check tests/: 126 mypy errors in 65 files _(lead, found in K6, 2026-12-10)_  
  K6 left `tests/` out of `[tool.mypy] files`: `mypy tests/` with the package's settings reports
  126 errors in 65 of 300 files. By code: no-any-return 30, arg-type 28, attr-defined 13,
  operator 10, union-attr 8, return-value 7, misc 6, call-arg 6, var-annotated 5, index 5,
  assignment 3, type-var 2, func-returns-value 2, call-overload 1. Most in
  `test_vcf_coverage_calls.py` (9), `truth/bam_writer.py`, `test_core/test_classifier.py`,
  `test_adapters/test_bam_indel_alleles.py` and `test_adapters/test_bam_circularmapper.py` (6
  each). Fix them, add `tests` to `files`, and drop the `tests/` exception in
  `tests/test_workflows.py`.
  _Not in the 1.2.0 gate:_ a new task; the owner decides when it ships.
  _Done (b-mypytests, 2026-12-11):_ measured again, 126 errors in 65 files, the same counts by
  code; now 0 (`mypy`, 394 files). Fixed by type, none silenced: no-any-return (30) by typing
  the value `json.loads` or YAML gives before returning it; arg-type, attr-defined,
  union-attr, index, operator, type-var and call-overload (67) by narrowing optionals the
  test expects set (`assert x is not None`, a `window_start()` in `tests/truth/bam_writer.py`
  for a trimmed window's first position, `isinstance(option.type, click.Choice)`) or by
  honest types (depths are `float | None`; `_run` returns a `Result`, not a `CliRunner`; a
  workflow's keys are not all strings, YAML reads `on` as True; a `cast` to
  `sys.UnraisableHookArgs` for the stand-in hook argument); var-annotated, misc,
  return-value, assignment (21) by annotations; func-returns-value (2) by functions in place
  of `append(...) or 0.0` lambdas; call-arg (6): pysam's stubs make `BGZFile`'s `index` required, so it is passed as None,
  its default, and three in `test_library_fit.py` call keyword-only arguments positionally
  on purpose. Those three are the only new `# type: ignore[call-arg]` (one also
  `arg-type`); the `sorted` stand-in in `test_scoring_cache.py` loses its old one. One test
  bug: `test_integration/test_aadr.py` printed `result.coverage`, which `HaplogroupResult`
  does not have, so the test would raise after its assertions; it prints `coverage_fraction`.
  No `evehap/` change and no `evehap/` bug. `[tool.mypy] files` gains `tests`, and
  `tests/test_workflows.py` now requires every tracked Python file to be type-checked. Fast
  tier 4,710 passed, 15 skipped (as before); the slow tests of the 58 changed `tests/test_*` files outside test_integration
  355 passed, 2 skipped; ruff, black and mypy clean. The six older ignores
  `mypy --warn-unused-ignores` found unneeded (five in tests/, one in
  `evehap/download_http.py`, annotation only) are gone, and `warn_unused_ignores = true` in
  `[tool.mypy]` fails lint on a stale one from now on; fast tier again 4,710 passed, 15
  skipped.
  _Review fix (b-mypytests, 2026-12-11):_ `check_untyped_defs = true` too, so the bodies of
  unannotated tests are checked: `mypy --check-untyped-defs` found 16 errors in 12 files (14
  in tests/, 2 in `scripts/generate_23andme_from_vcf.py`, a variable reused as Path and str,
  no bug), by code union-attr 8, arg-type 5 (one in the script), index 1, assignment 1,
  call-arg 1; now 0. Fixed as before, by narrowing and honest types; two
  deliberate wrong calls keep a `# type: ignore` with the reason above it
  (`test_kept_sites.py`'s `Rooting(parents=...)`, restored with its test annotated, and
  `test_polys.py`'s `matches(object())`), and `test_root_inference.py` casts its
  SimpleNamespace stand-in to Phylotree. New ignores in K9: five, all `call-arg` or
  `arg-type` on calls wrong on purpose. `_raise` (`test_error_types.py`,
  `test_tree_errors.py`) and the validation placeholder are annotated; `test_probe_hooks.py`
  passes an object with all five `sys.UnraisableHookArgs` fields instead of a cast. Fast
  tier 4,710 passed, 15 skipped; the slow tests of the 13 changed `tests/test_*` files
  outside test_integration 18 passed; ruff, black and mypy (394 files) clean.
- [x] **K10** CI tests on macOS only for a release _(owner, 2026-12-29)_  
  **Decision (owner, 2026-12-29):** "The eveHap MacOS job should only run on releases, like
  for yallHap." GitHub's macOS queue cancelled jobs with no steps run; the release run is
  to move to a self-hosted runner on the owner's Mac (her ruling the same day).  
  _Done (evehapUpdate, 2026-12-29):_ the macOS entry is out of `ci.yml`'s matrix; `release.yml`
  has a `macos` job on every declared Python version that `build` needs, so nothing is built
  or published unless it passes, for PyPI and TestPyPI alike. `release.yml` runs for a `v*`
  tag or by hand only. Six tests in `tests/test_workflows.py` pin this; five failed first
  (`'macos'` in `ci.yml`, `KeyError: 'macos'` three times, `'macos'` not in `build`'s needs)
  and the sixth, no pull-request trigger, is a guard that held already. `AGENTS.md` says to
  run the fast tier on a Mac before a pull request and to start the release run by hand on
  the commit to be tagged.  
  _Runner (evehapUpdate, 2026-12-29):_ the job runs on the owner's runner (labels
  `self-hosted, macOS, ARM64, popgen-mac`), with `uv` in place of `actions/setup-python`,
  by the recipe tested on yallHap; three more tests pin it (failed first: `'self-hosted'`
  not in `'macos-latest'`, a `setup-python` step present, no `env`). _Left:_ not yet run
  on GitHub for eveHap; the first run is the one started by hand before the tag.
  **Decision (owner, 2026-12-29, later the same day; it replaces her earlier choice to keep
  the runner stopped between releases):** "yes, leave harnesskit and eveHap runners on too".
  The runner stays on. A standing runner on a public repository runs whatever job reaches
  it, as its user, on her Mac: fork approval stays required for every outside contributor,
  and no workflow but the release's Mac job may name the runner (two tests).
  The repository's setting for approving workflow runs from forks must cover every outside
  contributor (owner, 2026-12-29: "yes fork PRs reauire my approval"; set so the same day): a
  pull request from a fork runs the workflow files of the pull request, so it can add a job
  of its own on `self-hosted`, and no `if:` or trigger in these files prevents that. On a
  self-hosted Mac `actions/setup-python` writes outside the workspace and may use `sudo`.

- [ ] **K11** The Linux wheel is uploaded for release after its tests have run _(lead, from an automated review of the push, 2026-12-31; for 2.0.0)_  
  In `.github/workflows/release.yml` the `wheels` job checks the built wheel
  (`check_dist.py`), then installs it with pytest and runs `tests/installed` in the same
  job, and only then uploads `dist` for the `build` job to publish. Anything those
  installed packages run could change the wheel between the check and the upload. The
  `macos` job already uploads straight after the check.  
  _Fix:_ move the upload to directly after `check_dist.py`, before any dependency is
  installed; `build` already needs `wheels`, so a failed test still stops the release. A
  test in `tests/test_workflows.py` holds the order in every job that uploads a wheel.

- [ ] **K12** The published Mac wheel is built on a runner that also runs test dependencies _(owner's trade-off, recorded 2026-12-31)_  
  The `macos` job of `release.yml` builds the arm64 wheel on the owner's own runner, a
  machine that persists between jobs, under the account whose other matrix legs install
  the dev dependencies and run the tests. A compromised dependency could leave something
  behind that alters a later build.  
  _Decided (owner, 2026-12-30):_ the Mac wheels are built on her runner ("my runner"),
  because GitHub's macOS queue cancelled jobs (K10).  
  _Known risk, not fixed._ Ways to close it, none chosen: a fresh VM for each job (the
  owner raised Tart on 2026-12-30 and will come back to it); a runner user used only for
  the build; rebuilding the module on a clean machine and comparing before publishing;
  at the least, test dependencies from a hash-pinned lock file.

## L. Packaging and release

- [x] **L1** Write the version once _(all five; reviewer-verified; lead reproduced)_  
  `evehap/__init__.py:3` says 0.1.0 in the 0.1.1 wheel; so do `--version`, `version`, the Nextflow manifest
  and the validation output. Single-source it; test it against the package metadata; set 1.0.0.
  _Note 2026-12-03 (a-fix-km, review-k 3):_ `pyproject.toml` no longer has a static `version`; it reads
  `evehap.__version__` (setuptools `attr`), pinned by `tests/test_packaging.py`. `release.yml` compares
  the tag with both `evehap.__version__` and the installed wheel's metadata version; a scratch build
  with pyproject 0.1.3 and `__init__` 0.1.2 now fails the check. Setting 1.0.0 stands.
  _Progress (a-pkg17):_ done. `__version__` is `1.0.0.dev0` until the release commit sets 1.0.0. The two validation scripts (0.1.0 hard-coded) now import it; the Nextflow
  manifest says `1.0.0.dev0` and a test pins it to `__version__`. Tests in `test_packaging.py` compare `--version`, `evehap version`, the
  installed metadata (when made from this checkout), the manifest and the validation scripts. L2's CITATION.cff test follows.
- [x] **L2** `CITATION.cff` _(SR, AI; reviewer-verified)_  
  Says MIT, cites a DOI that returns 404, has no version or date, and names no person. `pyproject.toml`
  has "eveHap Authors". Needs a named maintainer.
  _Progress (a-pkg17):_ done, apart from the DOI and release date. `CITATION.cff` validates (`cffconvert --validate`, schema 1.2.0), names Alaina Hardie,
  says MIT, has `version: "1.0.0.dev0"` (a test pins it to `__version__`), and no DOI: the Zenodo DOI is not reserved, so a TODO comment
  says C5 adds `doi` and `date-released`. `pyproject.toml` authors name her too (no email).
- [x] **L3** Relicense to MIT _(owner decision; SR for the conditions)_  
  After E1. `LICENSE` today has no Required Notice line, so it names no licensor. Use an SPDX expression
  and `license-files`; setuptools drops the old form on 2027-02-18.
  _Decided (2026-12-07):_ 1.0.0 is relicensed to MIT, after E1 ships the upstream notices (the decisions block "Made by the owner on 2026-12-07").
  _Progress (a-lic16):_ done. `LICENSE` is the MIT text, "Copyright (c) 2026 Alaina Hardie" (first commit 2026-01-01);
  `pyproject.toml` has `license = "MIT"`, `license-files = ["LICENSE", "evehap/data/NOTICE"]`, no `License ::`
  classifier, setuptools floor 77 (PEP 639). README licence section and CHANGELOG updated; `CITATION.cff` already said MIT.
  The built wheel's METADATA shows `License-Expression: MIT` and both files under `licenses/`.
- [x] **L4** Dependencies and Python versions _(SR, AI, PD; reviewer-verified)_  
  `requirements.txt` lists pyfaidx, numpy and pandas (none imported) and omits biopython; the `validation`
  extra lacks pyyaml; `requires-python >=3.8` is past end of life; 3.13 and 3.14 pass and are not declared.
  _Progress (a-py310):_ `requires-python >=3.10`, `click>=8.2`, classifiers 3.10-3.14 (9026eab); the
  full suite passes on 3.10.19 (1128), and the CLI tests on it with click 8.2.0 exactly. `requirements.txt`
  got `click>=8.2.0` only; the rest of this task stands.
  _Progress (a-pkg17):_ done. `requirements.txt` runtime section is `pyproject.toml`'s dependencies (click, pysam, biopython; pyfaidx, numpy,
  pandas dropped, nothing imports them). `dev` gains pyyaml for the CITATION and workflow tests. The `validation` extra is left as it was: branch valid14 removes it. Tests in `test_packaging.py` pin all of this.
- [x] **L5** sdist contents _(SR; reviewer-verified)_  
  No `MANIFEST.in`: the sdist has 2 test files and no fixtures, and `pytest` passes there on 23 tests.
  Ship what the tests read, with a test that guards it.
  _Note 2026-12-03 (a-fix-km, review-k 9):_ chose the other way for now: `MANIFEST.in` prunes `tests/`,
  so the sdist is the package alone (the stray test files had grown to 7). Shipping a working suite
  would mean shipping the repository's 6.9 MB `data/` and `tests/` helpers too; owner to confirm.
  Checked with a real `uv build`: sdist has no tests/, the wheel built from it has the same 52 files.
- [x] **L6** CI _(SR, PD, AI; reviewer-verified)_  
  Zero recorded runs; mypy fails once dependencies are installed; coverage is uploaded from a file nothing
  writes; Ubuntu only; unpinned tools; actions pinned to tags; no `permissions:` block.
  _Progress (a-py310):_ test matrix 3.10-3.14 (9026eab): pysam 0.24.1 and biopython 1.88 publish cp313
  and cp314 manylinux x86_64 wheels. `black --check evehap/` failed on a missing blank line in cli.py
  (ad0fb72).
  _Note 2026-12-04 (a-root-fix3, review-o 2-6):_ ci.yml's actions pinned by SHA with the tag in a comment
  (checkout v4.4.0, setup-python v5.6.0, upload-artifact v4.6.2, codecov-action v4.6.0: what `@v4`/`@v5`
  resolved to; SHAs from `gh api` tag lists). ruff 0.17.6, black 26.10.1, mypy 2.4.1, build 1.6.1, twine
  7.0.0 are stated once in `.github/tool-versions.txt` and installed as pip constraints by both workflows
  (each passes on this code: linters on 3.11, build + `twine check` on 3.12 in scratch; actionlint
  clean). release.yml tests on 3.10-3.14 like ci.yml, and its final-version step fails on a local version
  (`v1.0.0+local`). Also: a test pins the JSON confidence rounding (`HaplogroupResult(confidence=0.12345)`
  -> 0.123; reverting it fails); `test_packaging` compares installed metadata only when it was made from
  this checkout after `__init__.py` last changed, and skips saying why otherwise; `-o` checks where a
  symlink points (a dangling link into a read-only or missing directory is a usage error before work).
  Not run on GitHub. Still open here: the codecov step uploads a file nothing writes; no `permissions:`.
  _Progress (ticks15, 2026-12-07):_ ci.yml has `permissions: contents: read` and no empty coverage upload (d37364d); tools and actions are pinned
  (190fb22). Left: mypy with pysam installed, runners other than Ubuntu, and a first run on GitHub.
  _Progress (a-pkg17):_ the lint jobs (ci.yml and release.yml) install the package, so mypy runs with pysam and biopython present (it passes
  locally that way, mypy 2.4.1); ci.yml tests once on macos-latest (3.12) as well as Ubuntu 3.10-3.14, apt only on Linux; every job has a
  timeout. `tests/test_workflows.py` pins: every action by SHA, `contents: read`, no input in a `run` script, timeouts, the lint install, the macOS leg.
  actionlint 1.7.12 is clean on all three. Still open: the first run on GitHub, which nothing here can do.
  _Progress (lead, 2026-12-09):_ first runs on GitHub, from draft PR #1. Fixes they needed: Java 21 for Nextflow
  (139a08e); the suite in parallel (xdist, a file per worker; serially it passed 45 minutes) (e750707), with
  every version reporting (e75f2cf); too-deep JSON that 3.14 reads (15bcd99) and a too-deep tree 3.10 and 3.11
  could not (865c58d); Python 3.11 the minimum, 3.10 being past end of life (ccb235c); release.yml's tests in
  parallel too (d7d423c); 90-minute test jobs, runs having taken 17 to 52 minutes (5802d98). Green on 5802d98:
  lint, pipelines, Ubuntu 3.11-3.14, macOS 3.12 and build.
- [x] **L7** Tag-driven release by PyPI trusted publishing _(SR)_  
  Copy yallHap's `release.yml`: refuse a tag that disagrees with the version. The owner adds the publisher
  on pypi.org.
  _Progress (a-py310):_ `release.yml` forward-ported from hotfix-0.1.2 (413a32a). Its smoke test
  asserted ERR1341839 is `K1a1b1*2`, untrue here; the installed wheel must now call the rCRS it ships
  `H2a2a1` "high", and write a row for the fixture BAM. Simulated locally; never run on GitHub.
  _Note 2026-12-03 (a-fix-km, review-k 4):_ `release.yml` now runs ruff, black and mypy (as `ci.yml`'s
  lint job) and the full suite before it builds; only a final PEP 440 release publishes (a, b, rc and dev
  tags build and check only, read with `packaging.version`); third-party actions are pinned by commit
  SHA (checkout v4.4.0, setup-python v5.6.0, upload-artifact v4.6.2, download-artifact v4.3.0,
  gh-action-pypi-publish v1.14.3); `id-token: write` only on publish. YAML parsed and actionlint clean;
  still never run on GitHub. The pip-installed tools (build, twine, ruff, black, mypy) stay unpinned.
  _Decided (2026-12-07):_ the owner added the PyPI trusted publisher (release.yml, environment `pypi`); the failed v0.1.2 release run
  was rerun and uploaded the wheel and sdist with provenance (the decisions block "Made by the owner on 2026-12-07").
  _Progress (a-pkg17):_ reviewed against the task: it builds from the tag (checkout of the tag ref), refuses a tag that is not a final PEP 440
  version, checks the tag against `evehap.__version__`, the wheel's metadata and now `CITATION.cff` (run locally against a built 1.0.0 wheel:
  `v1.0.0` passes, `v1.0.1` fails), runs the wheel smoke test, and publishes only on a tag push by trusted publishing (`id-token: write` on the
  publish job alone, environment `pypi`, no token). Two defects fixed. The smoke test read TSV columns by number (`cut -f1,2,4`), which broke when
  `input` became the first column: it now reads them by name (run against a built wheel: rCRS H2a2a1 high, ERR1341839 row). And `python -c` from
  the checkout imported the checkout's `evehap`, not the wheel, and then `chmod -R a-w` hit the checkout: it is now `python -I` and fails if the
  import is not from the venv. `tests/test_workflows.py` pins these. Never run on GitHub; the first real run is the first v1.0.0 tag, or a
  `workflow_dispatch` run (which builds and checks but does not publish), so run one of those first.
  _Release checklist (a-pkg17; the release commit and what follows, in order):_
  1. In the release commit set `1.0.0` (from `1.0.0.dev0`) in: `evehap/__init__.py` (`__version__`, the one source); `CITATION.cff` (`version`, plus `date-released` and the Zenodo
     `doi` from C5); `pipelines/nextflow/nextflow.config` (**both** `evehap_version` in `params` and `manifest.version`); `pipelines/snakemake/envs/evehap.yaml` (the conda pin).
     `tests/test_packaging.py` and `tests/test_pipelines.py` fail if any of these disagree with `__version__`; also check by grep for `dev0`.
  2. Run `release.yml` once by `workflow_dispatch` (builds, runs the wheel smoke test, does not publish).
  3. **Owner, a GitHub setting, done 2026-12-09:** the `pypi` environment requires trianglegrrl's approval and deploys from `v*` tags only (checked with `gh api`).
  4. Tag `v1.0.0` on a commit that is on `main` (the workflow refuses any other), push the tag; approve the `pypi` deployment.
  _Progress (lead, 2026-12-09):_ step 2 done: the dry run on `main` (a22ad30) passed in 14 minutes, the wheel's
  read-only smoke test included; the publish job was skipped, as on any run by hand.
  _Progress (lead, 2026-12-09):_ done. `v1.0.0` tagged on b007543 (the merge of PR #2); the release run passed every check,
  the three tag checks included, and published after the owner approved the `pypi` deployment. PyPI has the wheel and
  sdist (sha256 2afef7c4... and 7c9b2136..., the same as the run's artifact); a clean install from PyPI calls rCRS H2a2a1
  "high". The GitHub release v1.0.0 carries both files and the CHANGELOG's 1.0.0 section.
  5. After PyPI has it: fill `packaging/bioconda/meta.yaml` (`version`, sdist `sha256`) and submit it (owner's go-ahead); once bioconda builds, pass its biocontainer as `--container`.
- [x] **L8** CHANGELOG _(handoff)_
  _Note (a-py310):_ there is no CHANGELOG yet. Its first entry must say 1.0.0 requires Python 3.10 or
  newer and click 8.2 (was 3.8 and click 8.0).
  - [x] _Reminder (a-lows4, D1):_ the changelog must say every row now has a `tree` field (a
    TSV column directly after `method`, a JSON key, a text `Tree:` line), and that TSV
    readers who count columns past `method` must shift by one.
  - [x] _Reminder (a-lows5, review-w):_ the changelog must say a file written with `-o` (TSV,
    JSON, text) now ends with exactly one newline, as stdout does; before, TSV and JSON files
    had none, so `wc -l` counted one line fewer.
  - [x] _Reminder (a-lows6, review-y):_ the changelog must say TSV and text now print `input`
    and `sample_id` as typed, keeping runs of spaces (`a  b.bam` was printed `a b.bam`); only a
    tab or line break still becomes one space, as in the `tree` field.
  - [x] _Reminder (a-lows6, review-y):_ the changelog must say text output on stdout no longer
    ends with a blank line, so it is byte-identical to the same output written with `-o`.
  - [x] _Reminder (a-lows7, review-aa):_ the changelog must say a mean depth of 0 is now
    printed as measured: TSV `depth` is `0.00` (was empty) and `info` prints `Mean depth: 0.00x`
    (was no line); an empty TSV field, a JSON `null` and no `info` line mean "not measured".
  _Progress (lead, 2026-12-09):_ the release commit dates `## [1.0.0] - 2026-12-09` and CITATION.cff's `date-released` alike,
  with the compare links moved on; a test holds the three together for any final version. Each reminder above is in it.
- [ ] **L9** Bioconda recipe _(SR)_  
  Update for 1.0.0 and the licence after PyPI; extend its test beyond `--help` to one real classification.
  _Progress (a-pkg17):_ drafted, not submitted: `packaging/bioconda/meta.yaml` is the updated recipe (MIT, `license_file` LICENSE and `evehap/data/NOTICE`,
  python >=3.10, click >=8.2, setuptools >=77, and tests that run `--version` against the recipe version and classify the shipped rCRS to H2a2a1; the
  test commands were run against a built wheel). Version (`X.Y.Z`) and sdist sha256 (`FILL_AT_RELEASE`) are placeholders, with the steps in the file's header.
  `tests/test_bioconda_recipe.py` keeps the rest equal to `pyproject.toml`. **Submitting it to bioconda-recipes awaits the owner's go-ahead**, after the PyPI release.
- [x] **L10** Workflows fail on their first command _(SR, AI, PD; Snakemake reviewer-verified, Nextflow from reading)_  
  `main.nf:96-123`, `Snakefile:92-103`: no `--tree-type`. Also: BAM and VCF indexes not staged (Nextflow);
  no container or conda package; unquoted interpolation; sample-id collisions on the stem; the SLURM
  profile does not parse on Snakemake 8+; `damage` never fails; each sample classified twice. Pin to the
  released version and its biocontainer; run both in CI; treat `NA` as success.
  _Progress (a-pkg17):_ done, except the biocontainer tag. Already done before this pass (checked): `--tree-type`, quoting, `--`, `NA` is exit 0
  (`tests/test_exit_codes.py`), `damage` exits 1 when nothing could be measured. Now: Nextflow stages the BAM/CRAM/VCF index beside the input; two inputs with one
  sample id (a.chrM.bam and a.fasta) are refused naming the files, in both pipelines (Snakemake also stripped `.vcf`/`.MT` from the middle of a name); each sample is
  classified once (the JSON result, a second run, is opt-in: `--json`, `json: true`); the SLURM profile uses `executor: slurm` (Snakemake 8+; the old `cluster:` fails
  with "Resource definition must start with a valid identifier, but found --cluster" on 9.27.2, reproduced); both pipelines pin the release (`envs/evehap.yaml`,
  `params.evehap_version`, `-profile conda`, tests keep them equal to `__version__`); `-profile docker`/`singularity` take `--container IMAGE`. Run for real on the built 1.0.0
  wheel: Snakemake 9.27.2 locally; Nextflow 25.04.6 in an amd64 container (BAMs with indexes, a FASTA, an `NA` call, `--json`, a sample-id clash, the missing
  `--container` error). ci.yml has a `pipelines` job running both (Nextflow's release file checked by sha256), not yet run on GitHub. `tests/test_pipelines.py`.
  Left: the biocontainer tag (`quay.io/biocontainers/evehap:1.0.0--<build>`) exists only after bioconda builds 1.0.0 (L9); until then `--container` is explicit.
- [x] **L11** Repository hygiene _(AI, SR)_  
  `mtdna_poc.code-workspace` is tracked; `scripts/verify_cli.py` and the rsid scripts depend on `/home/a/`.
  _Progress (a-pkg17):_ done for what could be established. The workspace file (a VS Code folder pointing at `..`, from the project's old name) is removed and
  `*.code-workspace` ignored. The `/home/a/` paths were already gone (verify_cli d906491; the rsid scripts default to `data/dbsnp/...`); a test pins that `scripts/` and `validation/`
  name no home directory. `pyproject.toml`'s `[tool.pytest.ini_options]` was dead (pytest reads `pytest.ini` first and said so on every run) and is removed.
  **Not touched, for the lead to decide:** `data/phylotree/tree.xml` and `weights.txt` are byte-identical copies of `tree-rcrs.xml` and `weights-rcrs.txt` (2.4 MB; `test_phylotree.py:240` still reads
  `weights.txt` and skips without it), and `data/reference/rCRS_chrM.fasta`, `rCRS_MT.fasta` and `RSRS.fasta.fai` are referenced by nothing.
- [x] **L12** History rewrite and identities _(owner decision; SR P2-7)_  
  Two author identities, one a work address. Rewrite and force-push with the release only, with the
  owner's explicit go-ahead; add `.mailmap`. Note there is no `v0.1.0` tag for the yanked release.
  _Decided (2026-12-07):_ a `.mailmap` only, with no history rewrite and no force-push. Published commits and the tags PyPI was
  built from stay as they are, so this task's rewrite is not done (the decisions block "Made by the owner on 2026-12-07").
  _Progress (a-lic16):_ done. `.mailmap` maps `VerbalCant <verbalcant@gmail.com>` and `Alaina Hardie
  <alaina@precisionnutrition.com>` to `Alaina Hardie <alainahardie@gmail.com>`; `git shortlog -sne` now gives one line (413 commits over all refs).
- [x] **L13** Consider yanking or superseding 0.1.1 _(lead; follows from B1)_  
  The released wheel and bioconda package give wrong BAM calls at "high" quality. Decided: publish a 0.1.2 with the B1 fix
  alone, from a `hotfix-0.1.2` branch off `v0.1.1`.
  _Decided (2026-12-07):_ 0.1.2 is published, which is the supersede this task chose (the decisions block "Made by the owner on 2026-12-07").
  _Done (1.3-work, 2026-12-11):_ superseded, not yanked. On PyPI 0.1.2 superseded 0.1.1, and 1.2.0
  is the latest; on Bioconda 1.1.0 superseded 0.1.1 (2026-12-10, #72939), and #73075 brings 1.2.0.

- [x] **L14** Snakemake skips inputs it does not name in lower case _(lead, found in M6's review, 2026-12-11)_  
  `pipelines/snakemake/Snakefile` collects inputs by case-sensitive globs of `INPUT_EXTENSIONS`
  (`.bam`, `.cram`, `.vcf`, `.vcf.gz`, `.fasta`, `.fa`), so `sample.BAM`, `a.fna`, `a.fa.gz`, `.bcf`
  and `.hsd` inputs are never classified, and nothing says so. evehap reads all of them and
  matches names in any case (`evehap/formats.py`). Collect every suffix evehap reads, in any case,
  and report the files in `input_dir` that were left out. Older than 1.2.0; M6 did not change it.
  _Not in the 1.3.0 gate:_ a new task; the owner decides when it ships.
  _Done (b-snakeinputs, 2026-12-11):_ the Snakefile collects every file in `input_dir` whose
  name, lower-cased, ends with a suffix of `evehap/formats.py`'s four lists or `.hsd` (literal in
  the Snakefile, which may run without evehap importable; `test_snakemake_reads_evehap_s_own_suffixes`
  checks they match). `.txt` and `.csv` are not collected: only content tells them. `sample_id_of`
  strips the longest suffix in any case; the clash refusal catches `a.fa` beside `a.fasta.gz`. Every
  other file is named once on stderr in a `WARNING:` and the run goes on; index files (`.bai`,
  `.crai`, `.csi`, `.tbi`, `.fai`, `.gzi`) and hidden files are not named. `--damage-filter` is
  withheld from VCF, FASTA and HSD names in any case (M6's rule). CI's mixed batch gains `UPPER.BAM`
  and a four-sample `.hsd` (8 rows). Real run (Snakemake 9.27.2, damage_filter true): `X.BAM`,
  `Y.BAM` (`.BAM.BAI` indexes, found because macOS ignores case; on Linux the index must be
  `X.BAM.bai`, as CI names it) from the fixture BAMs, `Z.FA.GZ` (gzipped rCRS) and
  `synthetic_samples.hsd` gave 7 rows equal to `evehap classify` run on each file by hand, and named
  `README.txt`. No call changes: which files are classified changes, not how.
  _Review round (b-snakeinputs, 2026-12-11):_ hidden files and directories are passed over
  before the suffix check (`._z.bam` was sample `._z`, and its job failed); `.chrM`, `.chrMT`
  and `.MT` are stripped in any case (`X.CHRM.BAM` is `X`; lower-case ids pinned by a test);
  `.md5`, `.sha1`, `.sha256` and `.dict` files, and the rules' own outputs when `outdir` is
  `input_dir` (names the rules take from `TSV_SUFFIX`, `JSON_SUFFIX`, `MERGED_NAME`,
  `SUMMARY_NAME`), are not named; a `.sam` is named with evehap's `SAM_REFUSAL`. CHANGELOG
  says what this does to existing runs.

- [x] **L15** evehap's sample id strips `.chrM` in lower case only _(lead, found in L14, 2026-12-12)_  
  Snakemake strips `.chrM`, `.chrMT` and `.MT` in any case since L14, so `X.CHRM.BAM` writes
  `X.haplogroup.tsv`, but evehap's own `sample_id` column still says `X.CHRM`. Make evehap's
  file-name sample id strip them in any case too, or say why not. A `sample_id` change, not a call
  change; list every fixture row whose id moves.
  _Not in a gate:_ the owner decides when it ships.
  _Done (b-sampleid, 2026-12-12):_ `bam.py`'s `_sample_id` matches `SAMPLE_SUFFIXES` in any case
  and keeps the stem's own case (`X.CHRM.bam` is `X`); no suffix ends another, so `a.chrMT` is
  `a` whatever the order (pinned). The file name is only the fallback: a single read-group `SM`
  wins (B11), and `--sample-id` is refused for BAM and CRAM. Snakemake's `sample_id_of` strips
  `.mito` too (evehap's direction), and Nextflow's `sampleIdOf` strips the extension and
  `.chrMT`/`.chrM`/`.MT`/`.mito` in any case (it was case-sensitive, without `.mito`); tests in
  `tests/test_pipeline_commands.py` check both against `_sample_id` over a shared table. No tracked
  fixture or validation row moves (none is named with a suffix in another case). Real data:
  `tests/fixtures/ERR1341839.chrM.bam` copied as `X.CHRM.bam`, `x.chrM.bam` and `Y.MITO.bam`:
  `evehap classify` gives `X`, `x` and `Y` (base `X.CHRM`, `x`, `Y.MITO`), every other field equal;
  Snakemake 9.27.2 on `X.CHRM.bam` and `Y.MITO.bam` wrote `X.haplogroup.tsv` and
  `Y.haplogroup.tsv` with rows `X` and `Y`. Nextflow not run (not installed here).
  _Round 2 (b-sampleid, 2026-12-12):_ Nextflow's `sampleIdOf` strips the longest suffix of
  its own `readsSuffixes()` and `noReadsSuffixes()` (formats.py's lists, checked) in any case,
  then the contig suffix, as Snakemake's `sample_id_of` does: `a.fa.gz`, `A.FNA`, `x.vcf.bgz`
  and `s.hsd` are `a`, `A`, `x` and `s` (each was the whole name).
  `tests/test_pipelines.py` runs main.nf's own function in Nextflow over the shared table
  (skipped without `nextflow`; CI's `pipelines` job runs it since L15's review round, below;
  `tests/test_pipeline_commands.py` also checks it by reading, in the fast tier). Real run:
  Nextflow 25.04.6 (Java 21) on `X.CHRM.bam`, `Y.MITO.bam` (copies of `ERR1341839.chrM.bam`)
  and `Z.FA.GZ` (gzipped
  `rCRS.fasta`) wrote `X`, `Y` and `Z.haplogroup.tsv` (base main.nf: `X.CHRM`, `Y.MITO` and
  `Z.FA.GZ.haplogroup.tsv`); rows `X`, `Y` and `rCRS` (a FASTA's id is its record's name).
  _Review round (b-sampleid, 2026-12-12):_ a name that is the suffix alone keeps it in all
  three (`.chrM.bam` is `.chrM`; evehap gave the empty id; Nextflow's pattern takes a
  lookbehind); the read-only stand-in for Java's `(?i)` folds ASCII only (`re.ASCII`); CHANGELOG
  lists what the entry does to an existing run.
  Nextflow's `indexFiles`, the damage filter and EVEHAP_DAMAGE's `when:` match `.bam`, `.cram`
  and `.vcf.gz` in any case (`namedWith`); the `when:` was found by running CI's mixed batch,
  after the filter was fixed. `tests/test_pipelines.py` runs `indexFiles` in Nextflow. CI's
  pipelines job installs `.[dev]` and runs `tests/test_pipelines.py -m ""` with Nextflow and
  Snakemake on PATH (replayed: 66 passed, 0 skipped, Python 3.15, Nextflow 25.04.6, Snakemake
  9.27.2 with the SLURM plugin); Nextflow's mixed batch now takes `UPPER.BAM` and `four.hsd`
  (8 rows, `damage/UPPER.damage.txt`). Real run: Nextflow on `X.CHRM.bam` and `UPPER.BAM` with
  `--damage_filter true` wrote `X` and `UPPER` result and damage files, `UPPER.BAM.bai` staged.
  _Re-review (b-sampleid, 2026-12-12):_ a name that is an input suffix alone (`.bam`, `.BAM`)
  keeps it in both pipelines, as evehap's `Path(".bam").stem` does (each gave the empty id);
  CHANGELOG states the clash rule generally.

- [ ] **L17** Nextflow stages no index for `.bcf`, `.vcf.bgz` or a CRAM's `.csi` _(lead, found in L15's re-review, 2026-12-12)_  
  `indexFiles` in `pipelines/nextflow/main.nf` stages `.bai`, `.crai` and `.tbi` only. No call changes,
  since evehap reads a VCF whole, but a CRAM indexed as `.cram.csi` gets no index. Stage every index
  htslib finds, in any case, with a test per suffix.
  _Not in a gate:_ the owner decides when it ships.

- [x] **R1** Measure where real VCF and BAM runs spend their time _(lead, 2026-12-12)_  
  Before any Rust: time the workloads users run most, VCF then BAM (owner, 2026-12-12). Inputs, public
  and fetched on the VM with URL and checksum recorded as `validation/fetch.sh` does: the 1000 Genomes
  phase 3 chrMT VCF (2,504 samples, one file) and a few deep 1000 Genomes chrM BAMs; also the golden
  FASTA and a truth-simulation slice. For each, at 1, 4 and 20 workers: wall clock, and how it splits
  between startup, reading, scoring and writing, with a profile. Add a benchmark script to the repo so
  every later change is measured the same way. A laptop profile (2026-12-12) found about 3.5 s of
  startup per run (tree and branch evidence) and, for FASTA, scoring at about half the time.
  _Decided (owner, 2026-12-12):_ a Rust engine ships in 1.x, wheels for Linux and macOS only, and
  only where it makes a representative run (the 2,504-sample VCF, or 100 BAMs through a pipeline)
  at least 3 times faster end to end, measured after R2, with 0 calls that differ. Python stays the
  reference implementation behind the same interface (strangler fig).
  _Done (b-bench, 2026-12-13):_ `scripts/benchmark.py` (66ebed1) ran on popmix-fast, idle, with
  eveHap 1.3.1; results and inputs in `validation/results/benchmark/`. The VCF has 2,534 samples,
  not 2,504. 0 calls differ between 1, 4 and 20 workers in every workload. One process: the VCF
  16.0 s (reading 11.8, tree tables 2.0); a deep 1000 Genomes chrM BAM (about 1.7 million reads)
  35.1 s, of which reading 30.8 (pysam's `count_coverage` about 17, the indel passes about 12.5;
  the reads are walked three times) and tree tables 3.8; the golden FASTA 48.8 s, reading
  (alignment) 32.1. 100 BAMs one process each: 3,377 s on 1 worker, 194 s on 20. So R2 makes a
  BAM pipeline about 1.1 times faster, not 3; the 3-times candidate is reading a BAM in one pass,
  in Rust. Every process also burns about 3 s of CPU on 44 OpenBLAS threads loading numpy (L18).
  _Corrected (R4, 2026-12-29):_ the VCF figures above are void: that run called no sample. With
  `--include-filtered` the VCF takes 534.1 s in one process (reading 277.1, scoring 253.5, tree
  tables 3.8), 136.7 s on 4 workers and 32.2 s on 20, 0 calls differing.

- [x] **R2** Cache the built tree so a run does not rebuild it _(lead, 2026-12-12)_  
  Every run spends about 3.5 s building the tree and its branch evidence (`polys.state_of`,
  `branch_evidence`, `expected._replay` lead the profile), and Nextflow and Snakemake start one
  process per input, so a 1,000-BAM batch pays about an hour of it. Build once and cache, in plain
  Python, keyed so a changed tree, rules file or eveHap version never reads a stale cache. Prove
  calls do not change (truth simulation and real-data sets, 0 differ) and measure with R1's script.
  _Decided (owner, 2026-12-29):_ R9 runs before R2. The design (`docs/design/tree-cache.md`,
  reviewed) found that building the tables more cheaply comes first (R10), and that a cache
  then saves about 0.5 s a process on a laptop and nothing by default in a Docker or
  Singularity pipeline. Build the cache only if R9 shows start-up still matters.

  _Decided (owner, 2026-12-29), after R9:_ "We don't need the tree cache, but we need the
  ability to download and specify the tree on the command line." R2 is dropped: start-up is
  1.8 s after R10, level with Haplogrep 3's. `docs/design/tree-cache.md` stays as the record
  of the design and its review. `evehap download` and `classify --tree FILE` are what
  fetches and names a tree today.
- [x] **L18** Loading numpy starts an OpenBLAS thread per core in every process _(lead, found in R1, 2026-12-13)_  
  parasail (FASTA alignment) is built with OpenMP. `import evehap.cli` imports it, so every
  `evehap` process, BAM and VCF too, spins 44 threads on popmix-fast for about 4 s of CPU (0.25 s
  wall, 4.5 s user; 0.19 s user with `OMP_NUM_THREADS=1`). On a node that limits a job to one CPU,
  as Nextflow and Snakemake jobs often are, they compete with the run itself. Import parasail
  only when a FASTA is aligned, and keep it from spinning threads, with a test that a BAM run
  never imports it. No call changes.
  _Not in a gate:_ the owner decides when it ships.
  _Done (l18-parasail, 2026-12-13):_ the cause was numpy, not parasail's OpenMP: Biopython's
  aligner and parasail both import numpy, whose OpenBLAS starts a thread per core as it loads
  (`import numpy` alone 3.3 s user on popmix-fast, 0.06 s with `OPENBLAS_NUM_THREADS=1`).
  `evehap/adapters/aligner_threads.py` loads the aligners only when a record or a read across
  an indel region is aligned, with `OMP_NUM_THREADS=1` unless the user set it, restoring the
  environment; parasail on the first alignment. `tests/test_aligner_threads.py` runs the CLI
  in child processes and records each request for parasail, numpy and Bio with the thread
  setting at the time. On popmix-fast, 1.3.1 against this branch: `import evehap.cli` 4.50 s
  user to 0.12 s, numpy no longer loaded; one NYGC BAM 38.5 s user to 34.9 s (wall 34.3 s,
  35.0 s); golden FASTA 53.0 to 49.7 s user (wall 48.9, 49.8); phase 3 VCF 21.6 to 17.5 s user
  (wall 17.4, 17.5). Calls on every field but provenance: 3 BAMs, 129 FASTA records and
  2,534 VCF samples, 0 differ. Tests on the VM with parasail: 1,315 passed.
  _Corrected (R4, 2026-12-29):_ the VCF run here called no sample (2,534 rows, all `NA`), so
  its "0 differ" and its 17.4 and 17.5 s showed nothing. Redone with `--include-filtered`,
  1.3.1 (`66ebed1`) against 1.3.2 (`e037a68`): 2,534 calls each, 0 no-calls, 0 differ; 532.7 and
  534.3 s. L18's conclusion stands.

- [x] **R3** Classify a large VCF's samples in parallel in one process _(lead, 2026-12-12; reopened 2026-12-29)_  
  On popmix-fast the 2,534-sample phase 3 chrMT VCF takes 16.2 s in one process, about 4.4 s of
  it startup and about 4.7 ms a sample after that (R1's first run, `scripts/benchmark.py` at
  66ebed1). Split into 4 VCFs it takes 4.8 s, into 20 3.2 s, with 0 calls that differ. At that
  rate one process takes about 4 minutes for 50,000 samples and 40 for 500,000, and evehap reads
  a VCF whole. If needed: a `--workers N` that builds the tree once, then forks a pool that
  classifies samples and shares its tables, writing rows in file order; not separate VCFs, which
  pay startup once each. Until then a user can split with `bcftools view -s` and get the same
  calls.
  _Decided (owner, 2026-12-12):_ not now; chrM VCFs of the size users run are fast enough, and
  R2 cuts the larger cost. Take it up when someone brings a cohort in the tens of thousands.
  _Not in a gate._
  _Corrected (R4, 2026-12-29):_ every figure above is from a run that called no sample. With
  `--include-filtered` the file takes 534.1 s in one process, 211 ms a sample (reading 109,
  scoring 100): about 3 hours for 50,000 samples at that rate, and 136.7 s split in 4, 32.2 s
  in 20, 0 calls differing.
  _Decided (owner, 2026-12-29):_ reopened. Do it after R5 and R8 have cut the cost of one
  sample, so the workers share what is left; `docs/design/rust-core.md` has the order.
  _Done (evehapUpdate, 2026-12-29):_ `evehap classify --workers N` (`evehap/workers.py`; design
  and its review in `docs/design/workers.md`). A multi-sample VCF's batches of 64 samples are
  read and classified in N spawned processes that start from the parent's classifier; rows,
  their order and stderr are those of one process. The VCF alone: a FASTA, BAMs, a VCF of one
  batch and a run with the damage filter are read by one process. Proof on popmix-fast,
  `fbb3ceb` (the code of `91cc5c5`) against `4481b05`: the 1000 Genomes VCF and FASTA on three
  trees and the AADR, HGDP and NYGC BAMs, 15,344 calls, 0 differ, and no column of the 59
  whole files differs; `--workers` 4 and 20 against 1 on three trees, TSV, JSON and 2,541
  stderr lines byte for byte the same; the simulation at `4481b05`, 80,000 calls, 0 differ.
  The VCF on PhyloTree 17, idle machine, wall clock and the summed peak memory of the run's
  processes: 141.8 s and 187 MB before; 140.3 s, 72.0 s, 37.8 s, 20.9 s, 11.8 s and 11.8 s on
  1, 2, 4, 8, 20 and 44 workers, with 188, 426, 776, 1,465, 3,400 and 5,050 MB. 2,534 samples
  are 40 units, so nothing is gained past 20 workers. Found by the first proof run and fixed
  with tests: a worker imported the script that started the run (a launcher with no
  `__main__` guard ran the whole command again in each worker and hung), and started with the
  current directory first on its import path (a `multiprocessing.py` among the data was
  run). Not done: workers for a FASTA or for several files.
- [x] **R4** The VCF benchmark timed a run that called no sample _(lead, 2026-12-28)_  
  Every record of the 1000 Genomes chrMT VCF has FILTER `fa`, evehap skips a record that is not
  PASS unless given `--include-filtered`, and `scripts/benchmark.py` never passed it. So R1's
  VCF figures (16.2 s; "reading 11.8 s"; "0 differ" between 1, 4 and 20 workers), R3's "4.7 ms a
  sample" and L18's "2,534 VCF samples, 0 differ" describe runs in which all 2,534 samples were
  `NA` with `NO_CALLED_RECORDS`. Seen on the VM on 2026-12-28 in the kept outputs
  (`~/evehap/bench-66ebed1/work/profile-vcf.tsv` and `~/evehap/l18-check/base.v.tsv`: 2,534 rows,
  2,534 `NA` each) and replayed at `66ebed1` on 32 samples (32 of 32 `NA` without the option, 32
  of 32 called with it). Give the benchmark the option for that VCF; make it stop when a
  workload calls none of its samples, and record the no-call count of every workload; rerun the
  VCF on the VM; correct R1, R3, L18 and `validation/results/benchmark/`; and redo L18's VCF
  comparison (1.3.1 against 1.3.2) with the option. R1's BAM, FASTA and simulation figures are
  not affected: those runs made calls.
  _Done (evehapUpdate, 2026-12-29):_ `scripts/benchmark.py` takes `--vcf-option` (repeatable,
  as `--vcf-option=--include-filtered`), writes a `no_calls` column for every workload, and
  exits when a workload, timed or profiled, calls none of its samples (e037a68). On popmix-fast
  with the real VCF (sha256 `ab1a8264...4a74c726`), eveHap 1.3.2 at e037a68: without the option
  it stops ("vcf: none of 2534 samples was called", exit 1); with it, 2,534 samples, 0
  no-calls, 534.1 s on 1 worker, 136.7 s on 4, 32.2 s on 20, 0 differ. One process: reading
  277.1 s, scoring 253.5 s, tree tables 3.8 s. L18's comparison redone: 2,534 calls, 0 differ.
  Results in `validation/results/benchmark/vcf-r4/`; the void rows and profile are removed from
  the directory above it and its README corrected, with R1, R3 and L18 here. Haplogrep 3.3.2
  took 22.5 to 27.7 s on the same file and VM (a hand-run pilot, 2026-12-28), about 20 times
  faster; R9 measures that properly.

- [x] **R5** Score each distinct state once a sample _(lead, 2026-12-28)_  
  `KulczynskiScorer.score_all` asks whether the sample carries a state once for every node that
  expects it: about 200,000 checks a sample on the rCRS tree, which has 5,068 distinct scored
  states. Look each distinct state up once a sample, then sum each node's states in the present
  order, so the same floats are added in the same order and every score keeps its bits. Plain
  Python, no numpy (a VCF run must load none, L18). A reviewer's prototype (2026-12-28, laptop
  CPU, not in the repo): 46.9 to 14.6 ms a sample, 32 of 32 real VCF profiles bit-equal. Prove
  with the standing comparison (truth simulation and the real-data sets, 0 differ) and R1's
  script. Design: `docs/design/rust-core.md`, step A.

  _Done (evehapUpdate, 2026-12-29):_ `9a5c216`. `score_all` takes its scores from
  `_node_scores`: one `_carries_state` call per distinct state (5,068 on rcrs, counted in
  `tests/test_scoring_once.py`), then each node's sum in the old order. `score_with_evidence`
  is unchanged and the tests compare every node's score with it by float equality on rcrs and
  rsrs. `tests/test_core/test_score_ties.py` fed scores in through `score_with_evidence`,
  which `score_all` no longer calls; its helper now feeds `_node_scores`, its assertions are
  unchanged. Proof on popmix-fast, `bd6d76f` against `9a5c216`, every field from `sample_id`
  to `tied_nodes`: the 1000 Genomes phase 3 VCF (`--include-filtered`) and FASTA under rcrs,
  rsrs and rcrs17, 15,204 calls; 100 HGDP and 100 NYGC BAM slices under rcrs, 200 calls;
  0 differ, 0 no-calls. The truth simulation at `9a5c216`: 80,000 calls, 0 differ from the
  committed `calls.tsv.gz`. Time, one process pinned to one core, old and new run at the same
  moment, one run each (another session's 8-core job was on the machine): VCF 545.4 s to
  368.7 s, peak 296 to 311 MB; FASTA, 2,534 records in one file, 959.3 s to 818.8 s, peak
  162 to 177 MB. The FASTA time is well above the 592 s of the 2026-12-28 pilot for the same
  records; not yet explained (R9 measures it properly). The memory rise is the per-node
  tables; R9 weighs it against the 2.0.0 margin.

- [x] **R6** Skip the aligner for a FASTA piece that has no indel _(lead, 2026-12-28)_  
  For an equal-length piece with no free ends and fewer than 8 mismatches the ungapped
  alignment is the only optimum (match 2, mismatch -1, gap open -10: ungapped scores 2L - 3m,
  any gapped alternative at most 2L - 22), so take it without calling Biopython. Prototype
  (2026-12-28): 678 of 765 pieces in 50 golden records qualify, all equal to Biopython's
  output; reading 115 to 61 ms a record, 50 of 50 profiles equal. Write the proof of the bound
  as a test over generated pieces against the aligner, then the standing comparison.
  _Done (evehapUpdate, 2026-12-29):_ `241dd05`. `align` (`evehap/adapters/fasta_alignment.py`)
  takes a piece as it is when no end is free, the lengths are equal and the mismatches are at
  most `UNGAPPED_MAX_MISMATCHES` (7, worked from the scores). The bound is tested against
  Biopython in `tests/test_adapters/test_fasta_ungapped_piece.py`: 960 generated pieces with 0
  to 7 mismatches (random stretches of the rCRS, tandem repeats, copies moved one base along)
  all come back with no gap, and an 8-mismatch piece that takes gaps shows the bound is tight.
  Proof on popmix-fast, `058afdc` against `241dd05`, every field from `sample_id` to
  `tied_nodes`: the 1000 Genomes phase 3 FASTA and VCF under rcrs, rsrs and rcrs17, 15,204
  calls; 100 AADR, 20 HGDP and 20 NYGC BAMs, 140 calls (3 AADR no-calls on both sides);
  0 differ. The truth simulation at `241dd05`: 80,000 calls, 0 differ from the committed
  `calls.tsv.gz`. Time, 2,534 records in one file, one process on one core, the three commits
  at once while the simulation ran on 24 other cores: 876 s before R7, 857 s after it, 632 s
  after R6; peak 177 MB each.

- [x] **R7** `root_tree` parses every state key to ask if it is an insertion _(lead, 2026-12-28)_  
  `_is_insertion` (`evehap/core/branch_evidence.py`) runs the full parse on each key; testing
  for the `.` first cut `root_tree` from 0.62 to 0.20 s in a prototype (2026-12-28), rooting
  and clusters equal. About a quarter of the fixed cost; R2 is still needed.
  _Done (evehapUpdate, 2026-12-29):_ `058afdc`. `_is_insertion` parses a key only if it
  starts with the insertion's dot; `tests/test_core/test_is_insertion.py` holds it to
  `polys.state_of` on hand-written keys and on every state of the rcrs and rsrs trees.
  `root_tree` on the rCRS tree: 0.75 s to 0.34 s, on the RSRS tree 0.66 s to 0.32 s (laptop,
  best of 5), and the `Rooting` is equal with the old test and the new on rcrs, rsrs and
  rcrs17. Proof on popmix-fast, `60676a6` against `058afdc`: the same sets as R6, 15,344
  calls, 0 differ; the simulation at `241dd05` holds this change too.

- [x] **R8** Profile reading a multi-sample VCF _(lead, 2026-12-28)_  
  With filtered records included, reading the 1000 Genomes VCF costs about as much as
  classifying it (44 against 49 ms a sample, 127 samples, laptop CPU, 2026-12-28):
  `_read_records` (`evehap/adapters/vcf.py`) loops over every record for every sample. Profile
  it on the VM after R4 and take what Python allows, 0 calls differing.
  _Done (evehapUpdate, 2026-12-29):_ `36f979a`. The profile (the whole file, laptop): of 242
  profiled seconds, 161 went to `_Alts.note`, which worked out what an ALT means
  (`_alt_key`: trimming, placing a deletion, placing an insertion) once for every sample
  that does not carry it, 10.7 million times for the file's ALTs, and 21 to rebuilding the
  same `SiteCall` for each sample of a record. Both follow from the record alone, so each is
  now worked out once a record (`_alt_note`, `_genotype_call`;
  `tests/test_adapters/test_vcf_once_a_record.py` counts them). Reading the file: 114.7 s to
  31.4 s on the laptop. What is left is about 3 microseconds for each of the 9.9 million
  record-by-sample steps, spread over pysam's field reads and four calls a step; taking
  more means reading a record's genotypes as one array, which is R9's to weigh. Proof on
  popmix-fast, `fedd1cd` against `36f979a`, every field from `sample_id` to `tied_nodes`: the
  1000 Genomes phase 3 VCF and FASTA under rcrs, rsrs and rcrs17, 15,204 calls; 100 AADR, 20
  HGDP and 20 NYGC BAMs, 140 calls (3 AADR no-calls on both sides); 0 differ. The truth
  simulation at `36f979a`: 80,000 calls, 0 differ from the committed `calls.tsv.gz`. Time,
  the VCF in one process pinned to one core on an idle machine, two runs each: 366 and 359 s
  to 162 and 163 s; peak 311 MB to 205 MB.

- [x] **R9** Measure again, beside Haplogrep 3 _(lead, 2026-12-28)_  
  After R2 and R4 to R8: on the VM, the VCF, the golden FASTA, the 2,534-record FASTA, one deep
  BAM and 100 BAMs one process each, with start-up, reading, classifying and peak memory for
  each, and Haplogrep 3 on the inputs it reads. This decides which pieces, if any, move to Rust
  (`docs/design/rust-core.md`, step C; reading a BAM in one pass is the expected first).
  _Decided (owner, 2026-12-28):_ a piece's Python may be removed once Rust has replaced it. This
  changes R1's "Python stays the reference implementation".
  _Decided (owner, 2026-12-29):_ a packaging-only release candidate may go to TestPyPI before
  any Rust piece is ready (the tag push itself is still asked for when it is ready).
  _Decided (owner, 2026-12-28):_ R1's "at least 3 times faster end to end" is replaced by the
  2.0.0 margin: a Rust piece ships where it is needed to bring that kind of input within the
  margin of the fastest other tool (`GOAL.md`), measured after R2 and R4 to R8, with 0 calls
  that differ. The margin's figure is fixed in the method log before the benchmark is locked.
  _Decided (owner, 2026-12-29):_ R9 runs before R2, after R4 to R8 and R10; it also times a
  one-sample run, where start-up is most of the time, and so decides whether R2 is built.
  _Done (evehapUpdate, 2026-12-29), a short version to choose the next work:_ eveHap at
  `fbb3ceb` and Haplogrep 3.3.2 on idle popmix-fast, one core each; results, inputs and
  caveats in `validation/results/benchmark/r9/`. One sample: 1.5 s each. The VCF's 2,534
  samples: 144 s against 30 s. The golden FASTA: 25.3 s against 6.6 s. 2,534 FASTA records:
  505 s against 74 s. eveHap's peak memory is 124 to 193 MB, Haplogrep 3's 160 to 531 MB.
  By phase: start-up 1.8 s (tables 1.3); VCF reading 71 s and scoring 82 s; a deep BAM 32.1 s
  of which reading 30.4; golden FASTA reading 18.6 s and scoring 6.6 s. The VCF split over 4
  and 20 processes takes 40 s and 10 s, 20 BAMs one process each 686, 193 and 50 s on 1, 4
  and 20 workers, 100 BAMs 20 at once 179 s; 0 calls differ from the 1-worker run anywhere.
  Not done here: the trees differ (PhyloTree 17 against Haplogrep's `phylotree-fu-rcrs@1.3`),
  the two tools' calls were not compared, no other tool was run on BAM, and the margin is
  not fixed; those belong to the locked benchmark. What it decides: start-up is level with
  Haplogrep 3's, so R2 would bring nothing nearer the margin; workers (R3) bring the VCF's
  wall clock under Haplogrep 3's but not its CPU time. On one core reading alone and
  classifying alone each take longer than Haplogrep 3's whole run, for the VCF and for the
  2,534-record FASTA, so both halves are Rust candidates: the scorer, then FASTA reading,
  then VCF reading; BAM reading only after another tool is timed from reads
  (`docs/design/rust-core.md`, draft 3, 2026-12-30, which replaces the order given here
  before).

- [x] **R10** Build the tree's tables with one replay a node _(lead, from R2's design review, 2026-12-29)_  
  Start-up replays every node's path twice, once for its expected states and once for the
  states that spell its sequence (`_replay` runs 12,764 times for the rCRS tree's 6,381
  nodes), copies the 16,569-base reference once a node to place insertions that most nodes
  do not have, and `_base_at` (`evehap/core/branch_evidence.py`) indexes all of a node's
  states to read one position. Replay once, copy the reference only for a node with an
  insertion, and read the position directly. The reviewers' prototype: the rCRS build 1.17 s
  to 0.59 s on a laptop, a digest of the states, clusters, rooting and scorer tables
  identical on rcrs, rsrs, rcrs17 and mitoLeaf. Prove with the standing comparison, 0 differ.
  _Done (evehapUpdate, 2026-12-29):_ `fbb3ceb`. `replay_states` (`evehap/core/expected.py`)
  gives a node's expected states and the states that spell its sequence from one replay;
  the scorer keeps the second set only for a node where the two differ, so memory does not
  rise; `_base_at` stops at the first state at the position (no node has two, tested on
  every node). `tests/test_core/test_build_once.py` counts the replays and reference copies
  and holds every node's states to `replay_path` and `replay_sequence`, which are unchanged,
  on rcrs and rsrs. Proof on popmix-fast, `36f979a` against `fbb3ceb`, every field from
  `sample_id` to `tied_nodes`: the same sets as R8, 15,344 calls, 0 differ; the truth
  simulation at `fbb3ceb`, 80,000 calls, 0 differ from the committed `calls.tsv.gz`. Time,
  one process pinned to one core on an idle machine: a one-sample HSD run 3.27 s to 1.82 s
  (5 runs each, all within 0.03 s), peak 143 MB both; one deep NYGC BAM 33.3 s to 31.9 s (2
  runs each), peak 165 MB both.

- [x] **R11** Package a Rust extension, with no behaviour change _(lead, 2026-12-30)_  
  Step 1 of `docs/design/rust-core.md` (draft 3): a Cargo workspace beside the Python package,
  one PyO3 extension module `evehap._core` that exports its version and nothing else, maturin
  as the build backend, one `abi3-py311` wheel a platform (manylinux x86_64 and aarch64 on
  GitHub's runners, macOS arm64 in `release.yml`'s `macos` job) and an sdist that builds with
  a Rust toolchain. Nothing on eveHap's calling path uses the module. Prove that no call
  moves, and that the wheel ships the same files as before but for the module and metadata.  
  **Decision (owner, 2026-12-30):** "yes, start the packaging-only change".  
  **Decision (owner, 2026-12-30):** the 2.0.0 margin is judged on "one core". Each tool's
  all-core figures are reported beside it (`GOAL.md`, analysis F). So `--workers` (R3) does
  not close the margin, and each Rust piece is measured on one core.  
  **Decision (owner, 2026-12-30):** published Mac wheels are built on "my runner": the
  existing `macos` job of `release.yml`, on her self-hosted ARM64 runner (K10). No other job
  may run on a Mac or on that runner; `tests/test_workflows.py` keeps forbidding it.  
  _Decided earlier (owner, 2026-12-29, under R9):_ a packaging-only release candidate may go
  to TestPyPI before any Rust piece; the tag push is still asked for when it is ready.  
  _Open, not decided here:_ a wheel for Intel Macs. Today's pure-Python wheel installs on
  one. A macOS x86_64 wheel, or one universal2 wheel in place of the arm64 one, would be
  cross-built on the arm64 runner and could not be tested natively there; without it an
  Intel Mac builds from the sdist and needs a Rust toolchain. Neither is built.  
  _Done (rust-packaging, 2026-12-30):_ built and checked on a Mac; nothing pushed, so no
  workflow has run (see "Not proven" below). `Cargo.toml` (workspace), `Cargo.lock`,
  `rust-toolchain.toml` (1.99, as popmix; `rust-version` 1.91 is the floor, and CI's `rust`
  job tests with it), `crates/evehap-python` (PyO3 0.30.1, `abi3-py311`), which builds
  `evehap._core` with one function, `version()`. maturin (`>=1.13,<2.0`; 1.13.1 and 1.17.3
  both built it) is the build backend. No module under `evehap/` imports `_core`
  (`tests/test_rust_extension.py`).  
  **No call moved.** Data: the golden set, `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz`
  (129 public 1000 Genomes records). `evehap classify` from the installed wheel of this
  branch and from the wheel built at 993c552, each in its own venv, on trees rcrs, rsrs and
  rcrs17, TSV compared row by row on the 32 fields that are not provenance: **387 rows, 0
  differ** (129 a tree; the files are also byte-identical with provenance). The fast tier
  and `tests/test_golden_haplogrep3.py` pass.  
  **The wheel's files.** 118 members before, 119 after. Gone: `dist-info/top_level.txt`
  (setuptools writes it; nothing reads it). New: `evehap/_core.abi3.so` and
  `dist-info/sboms/evehap-python.cyclonedx.json` (maturin's list of the crates built in).
  The 111 tracked files under `evehap/` are byte-identical. Of dist-info, `METADATA`,
  `WHEEL`, `RECORD` and `entry_points.txt` differ in bytes: `METADATA` gains the Rust
  classifier and a content-type parameter and loses `Dynamic: license-file`, with the same
  requirements and README; `WHEEL` names maturin and the tag `cp311-abi3-<platform>`.
  The sdist loses `MANIFEST.in`, `setup.cfg` and `evehap.egg-info/`, and gains `Cargo.toml`,
  `Cargo.lock` and the crate; a wheel built from it has the same members.  
  **Differs from the note** (`docs/design/rust-core.md`), each the smallest thing that worked:
  - One crate, not two: `evehap-core` has nothing to hold yet.
  - maturin cannot read the version from `evehap/__init__.py`; it takes `Cargo.toml`'s
    (`X.Y.Z-rc.N`, which it writes as `X.Y.ZrcN`). `__init__.py` stays the source;
    `Cargo.toml` and `Cargo.lock` are two more files that carry the version (`AGENTS.md`),
    held to it by `tests/test_agent_instructions.py` and `tests/test_crate_manifests.py`.
  - maturin has no package-data list: it ships every file under `evehap/` that git does not
    ignore. `[tool.setuptools.package-data]` and `MANIFEST.in` are gone, and the tests that
    read them now ask whether a file would be left out (`tests/packaging_rules.py`), while
    `.github/scripts/check_dist.py` holds each built wheel to the checkout.
  - No PyO3 `extension-module` feature: 0.30 deprecates it.
  - `release.yml` builds the Linux wheels with `PyO3/maturin-action` (pinned by commit),
    which pins maturin by version, not by hash; the Mac build takes it by hash
    (`.github/build-constraints.txt`). Inside the action's manylinux container, as its
    `src/index.ts` reads at the pinned commit, Rust comes from a rustup already in the
    image or else from `curl https://sh.rustup.rs | sh`, and maturin from its GitHub
    release archive for the version given, unpacked with no hash checked. That is the
    piped installer and the unhashed download the Mac job refuses; it is left so for the
    Linux wheels because those runners are GitHub-hosted and ephemeral, where the Mac is
    a standing machine.
  - The Mac wheel is built once, on the job's Python 3.11 leg, and that leg installs it on
    every supported Python for `tests/installed`.
  - An editable install now puts the whole checkout on its venv's path (maturin writes a
    `.pth` to the repository root). One test relied on the old behaviour and changed:
    `tests/test_withdrawn_data.py::test_selection_outside_a_checkout_says_it_needs_the_repository`
    now runs its script with `-S` as well as `-I`.
  - `tests/test_workflows.py`'s R11 tests are in `tests/test_release_wheels.py`.  
  **Left to do before a release that carries Rust code** (none decided here; the first is
  done, see the review fix below):
  - _Done (rust-packaging, 2026-12-30), and it applied already:_ the third-party licence
    file. It was put off to "a release that carries Rust code", but the packaging-only
    wheel is that release: its compiled module already holds pyo3, pyo3-ffi, libc,
    once_cell and the Rust standard library, whose MIT and Apache-2.0 licences ask that
    their notices go with a binary, and the wheel had only maturin's list of crate names.
  - The SBOM in the wheel records the folder the wheel was built in, so on the Mac it will
    name the runner's work folder. It holds no secret; say if it should be left out.
  - `packaging/bioconda/meta.yaml` is rewritten for a compiled package but has never been
    built with conda-build, and is not submitted.
  - After a TestPyPI release, `check-testpypi` installs on Linux x86_64 and aarch64 only;
    the Mac wheel is installed back from TestPyPI by hand.  
  **The Mac build, and what it leaves exposed.** The published macOS wheel is a binary built
  on a machine that keeps its state between jobs. `release.yml`'s `macos` job therefore:
  installs uv and rustup each from its own release archive, refused unless its sha256 is
  the one pinned, never `curl | sh`, never an action and never what is on the machine's
  path; keeps uv, cargo, the compiler, uv's cache and uv's Pythons under the job's temp
  folder; runs every command that installs uv or the toolchain or builds the wheel under
  `env -i` with only variables the workflow sets
  (`.github/scripts/clean_env.sh`: an allowlist, with an empty home, so no user
  configuration and no variable of the runner's reaches rustup, cargo, maturin or uv);
  stops if a folder above the checkout holds a cargo configuration; takes maturin by hash
  and honours `Cargo.lock` (`--locked`); builds and uploads the wheel before any dev
  dependency is installed or any test code runs; and runs `check_dist.py`, which holds
  every member of the wheel but two to the checkout, `pyproject.toml` or `Cargo.lock`, holds
  the Mac wheel's `METADATA` and entry points to the Linux wheel's, and logs each sha256.  
  _Not held to anything:_ the compiled module itself (two builds are not byte-identical,
  and it is rebuilt nowhere else) and the SBOM's timestamps and paths. The compiler's files
  are checked by rustup against its channel's list, not against a hash pinned here.  
  _Residual risk, accepted by the owner in choosing her runner (2026-12-30, "my runner"):_
  the job shares a user, a disk and a kernel with whatever ran on that Mac before. Anything
  that can write to the runner's folders or run as its user can change the binary that is
  published, and this job cannot tell. An ephemeral VM for each job, or a separate user for
  the runner, would narrow that; both are out of scope here. The alternative of building the
  release wheel on a GitHub-hosted Mac was declined on 2026-12-30.  
  _What guards the runner is who can start `release.yml` or push a `v*` tag,_ since either
  runs the checkout's code on it. As read from GitHub on 2026-12-30 (read-only): one
  account can push (the owner's); the repository is public, and a pull request from a
  fork needs approval before any workflow runs, for every outside contributor; the `pypi`
  environment needs the owner's review and takes only `v*` tags; the `testpypi`
  environment has no protection rule; there is no tag ruleset and no branch protection on
  `main`; actions are not restricted to an allowed list, and pinning by commit is the
  workflows' own rule (`tests/test_workflows.py`), not a repository setting. So today the
  guard is that only the owner can push. A second account with push rights could run code
  on her Mac by pushing a tag; a ruleset on `v*` tags and a protection rule on `testpypi`
  would hold that, and are hers to set.  
  **Not proven: needs a push, which is the owner's to allow.** No job of `ci.yml` or
  `release.yml` has run with these changes. Unproven: the manylinux builds under
  `maturin-action` on x86_64 and aarch64, and that it uses the pinned compiler and maturin;
  `rustup toolchain install` on GitHub's Linux runners; `tests/installed` against the
  aarch64 wheel; the `macos` job on the runner itself (`runner.temp` in a step's `env`, the
  temp folder, the artifact upload); `check_dist.py --release` on a real set of three
  wheels and an sdist, with the cross-wheel comparison; the publish jobs; `check-testpypi`
  on both architectures. Run here instead: the `macos` job's own step scripts, from a clone,
  with hostile compiler variables set in the calling environment (rustup 6 s, build 18 s,
  `tests/installed` 15 passed on each of Python 3.11 to 3.14); `actionlint` and
  `shellcheck` clean but for the `popgen-mac` label, as before.  
  _Review fix (rust-packaging, 2026-12-30), uv is job-local and pinned:_ the job took uv
  from `astral-sh/setup-uv` with no version, which resolves to the latest and may hand back
  a copy from the runner's tool cache unchecked. It now fetches uv as it fetches rustup
  (`.github/scripts/install_uv.sh`): the release archive `uv-aarch64-apple-darwin.tar.gz`
  of the version `.github/tool-versions.txt` pins (0.14.0), refused unless its sha256 is
  the one `release.yml` states, unpacked to `$RUNNER_TEMP/uv`, which is the uv of the
  toolchain and build steps (`clean_env.sh`'s `UV_BIN`) and of the test steps after them.
  The sha256 is the one the release publishes beside the archive
  (`https://github.com/astral-sh/uv/releases/download/0.14.0/uv-aarch64-apple-darwin.tar.gz.sha256`);
  GitHub's own digest of the asset and the downloaded file agree with it. `setup-uv` is gone
  from the workflow. Tests changed in `tests/test_release_wheels.py`: the two that required
  setup-uv's `uv-path` output now require `UV_BIN` to be `${{ runner.temp }}/uv/uv` and
  no `setup-uv` step, and the uv step joins the steps that must run through `clean_env.sh`.
  The job's own steps run again from a clone, with hostile compiler and index variables
  set by the caller: uv 1 s, rustup 5 s, the build and `check_dist.py` 20 s, uv 0.14.0.  
  _Review fix (rust-packaging, 2026-12-30), third-party licences:_ `THIRDPARTY-LICENSES`
  is tracked and is pyproject's third licence file, so every wheel
  (`dist-info/licenses/THIRDPARTY-LICENSES`) and the sdist carry it. It holds, whole, the
  licence files of each crate the module links (`LICENSE-MIT` and `LICENSE-APACHE` of pyo3
  0.30.1, pyo3-ffi 0.30.1, libc 0.2.192, once_cell 1.21.4 and portable-atomic 1.15.0), then
  the Rust standard library's notices. `cargo-bundle-licenses` and `cargo-about` are not
  installed here and none was installed: `scripts/thirdparty_licenses.py` writes the file.
  It asks `cargo metadata` which crates are linked (normal dependencies from the module
  down, on any platform, without procedural macros) and copies the licence files from each
  crate's source as cargo unpacked it. `cargo tree -e normal` for the three wheel platforms
  shows four crates; portable-atomic is a dependency of pyo3 only where the platform lacks
  64-bit atomics, and is kept because a source build elsewhere may link it. The standard
  library's part is the pinned toolchain's own `share/doc/rust/COPYRIGHT-library.html`
  (rustc 1.99.1, aarch64-apple-darwin), written out as text: 1.4 MB, about 120 kB in a
  wheel. `tests/test_thirdparty_licenses.py` holds the crates the file names to
  `Cargo.lock`'s versions and to the linked set from `cargo metadata`, and runs the
  script's `--check`; `check_dist.py` requires every licence file in an sdist as well as in
  a wheel, with the checkout's bytes; the Bioconda recipe lists the file beside the
  `THIRDPARTY.yml` it makes. Changed test: `tests/test_packaging.py`'s licence test fixed
  `license-files` to two entries and now fixes it to three. _Not checked:_ that the Linux
  toolchains' `COPYRIGHT-library.html` is the same text as the Mac's; `--check` compares
  that part only on the host and version the file was written with.  
  _Review fix (rust-packaging, 2026-12-30), Bioconda recipe:_ `{{ stdlib('c') }}` beside the
  compilers (bioconda-utils' lint `compiler_needs_stdlib_c`, read in its
  `lint/check_build_help.py`) and `extra: additional-platforms` with `linux-aarch64` and
  `osx-arm64` (bioconda-docs, `developer/aarch64.rst`; `recipes/samtools/meta.yaml` has
  both). Still not built with conda-build, not linted with bioconda-utils and not submitted.  
  _Review fix (rust-packaging, 2026-12-30), install notes:_ the README's Install and
  "Building from source" sections say which platforms have a wheel (Linux x86-64 and
  aarch64 with glibc, macOS arm64) and what pip does elsewhere (an Intel Mac, Windows, musl
  Linux such as Alpine): it builds from source with the cargo on the path, Rust 1.91 or
  newer, and with no cargo maturin downloads Rust. The CHANGELOG said a source install
  "needs a Rust toolchain"; it does not fail without one. Read in maturin 1.17.3's
  `maturin/__init__.py`: with no `cargo` on the path and `MATURIN_NO_INSTALL_RUST` unset,
  `get_requires_for_build_wheel` adds `puccinialin`, and the build calls its
  `setup_rust()`. Read in puccinialin 0.1.15's `_setup_rust.py` (the wheel from PyPI):
  it downloads `rustup-init` from `static.rust-lang.org/rustup/dist/<target>/`, with no
  checksum, into `platformdirs.user_cache_dir("puccinialin")` and installs the minimal
  profile there. The CHANGELOG now names musl Linux among the platforms without a wheel.
  Tests in `tests/test_release_wheels.py` hold the README to the platforms `release.yml`
  builds and to `Cargo.toml`'s `rust-version`. _Not tried:_ a source install on a machine
  with no cargo, or on any of the three platforms without a wheel; an sdist has no
  `rust-toolchain.toml`, so such a build uses the newest stable Rust, not 1.99.  
  _Review fix (rust-packaging, 2026-12-30), the sdist is held to the checkout:_
  `check_dist.py` held only the package files of an sdist to the checkout and accepted any
  other member. It now refuses every member but the tracked package files, the tracked
  files under `crates/`, both `Cargo.toml` files, `Cargo.lock`, `pyproject.toml`, the
  licence files, `README.md` and `PKG-INFO`; compares each but `PKG-INFO` byte for byte
  with the checkout (maturin does not rewrite the manifests: all were identical); holds
  `PKG-INFO` to `pyproject.toml` as a wheel's `METADATA` is (maturin writes the same
  bytes to both); and refuses a member that is a link or outside `evehap-VERSION/`. Tests
  with sdists made by hand: an added `.cargo/config.toml`, `build.rs`, crate source,
  `rust-toolchain.toml`, `setup.py` or test file, a changed `lib.rs`, `Cargo.lock`,
  either `Cargo.toml`, `pyproject.toml` or README, a missing or changed `PKG-INFO`, a
  symbolic link and another top folder are each refused. The real sdist of this branch
  passes (120 members: 111 package files, 6 build files, 2 licence files outside the
  package, `PKG-INFO`); one built before the README changed was refused, as it should be.  
  _Review (2026-12-30):_ adversarial review, then a challenge of that review. Tally: 5
  hold, 3 corrected, 0 wrong, 1 not required, 0 added. The review fixes above are what
  came of it. Small corrections made with them: two comments named
  `tests/test_workflows.py` for tests that are in `tests/test_release_wheels.py`
  (`install_rustup.sh`, `build-constraints.txt`); `docs/design/rust-core.md` said no Rust
  had been written, and listed "Errors" under what R11 did, which it did not do.

- [x] **R12** The node scorer in Rust _(lead, 2026-12-30)_  
  Step 2 of `docs/design/rust-core.md` (draft 3), "The scorer piece", which is the spec: the
  loop over every node of `KulczynskiScorer._node_scores` (`_table_score` and the evaluated
  count for each node) moves to `evehap._core`; ranking moves with it or stays, by
  measurement. The per-sample preparation, the reference evidence of the node that expects
  nothing, the choice between the two scorers (A35), the reference fallback (A36), the
  back-off and private insertions (G16) stay in Python. Every node's score equal by the bits
  of its f64, every evaluated count, the rank order and each tie group equal ("What equal
  means"), and no call moves.  
  **Decision (owner, 2026-12-30, coord ruling R-175):** "Let it finish; can we start on the
  rust work now, while we wait?"  
  _Decided earlier (owner, 2026-12-30, under R11):_ the 2.0.0 margin is judged on "one core"
  (R-97), so the piece is measured on one core.  
  _Decided earlier (owner, 2026-12-28, under R9):_ "you can remove old python once replaced
  with rust". The design reads it as: after the piece's proof and its review, in a commit of
  its own. The Python scorer is therefore still here.  
  _Done (rust-scorer, 2026-12-30):_ `eb5af2e`, built and proved on a Mac; nothing pushed, so
  no workflow has run, and it has not been reviewed.  
  **What moved.** `crates/evehap-python/src/scorer.rs` (no Python in it, no `unsafe`): for
  each node the two sums of `_table_score` in `_scored_states`' order, one `+=` at a time,
  the evaluated count by the event-first flags (A34), the division, the 0.5 factor and the
  clamp as Python's `max(0.0, min(1.0, x))` gives them for every f64; then `score_all`'s
  ranking (the sort, `tie_groups`, then evaluated count, path length and name). The binding
  in `lib.rs` is `Scorer`, built once a process from `_tables()`, and `rank`.
  `evehap/core/native_scorer.py` is the one module that imports the extension
  (`tests/test_rust_extension.py`).  
  **Ranking went to Rust, by measurement** (laptop, one golden record on the rCRS tree, best
  of 5): the Python ranking alone took 2.0 ms a sample; the whole Rust call, scoring 6,380
  nodes, ranking them and building the list `score_all` returns, takes 1.4 ms.
  `score_all` went from 19.3 ms to 6.1 ms a sample; what is left of it is Python: the
  per-sample preparation (2.8 ms) and `_reference_evidence` (1.6 ms).  
  **The boundary.** In, once a process: the tables and `TIE_TOLERANCE` (4.6 ms to build for
  the rCRS tree). In, once a sample: `_carried`'s list, each informative state's weight in
  the sample, the sample's whole weight and, on a tree with a node that expects nothing,
  `_reference_evidence`'s answer. Out: the ranked `(name, score)` list, every node's score
  and evaluated count, and each ranked node's index and tie group. Nothing is called for a
  node (a test replaces `_table_score` with one that fails). Lengths, places and types are
  checked: a wrong one is a `ValueError` or `TypeError` with the entry named, never a panic.
  The GIL is held throughout; the design asks for no release.  
  **Workers.** `KulczynskiScorer.__getstate__` leaves the compiled object out, so a pickled
  classifier holds none and each process builds its own on first use; tests pickle a
  classifier whose two scorers have scored and compare the copy's scores and row.
  _Found on the way, not changed:_ a classifier that has classified a sample cannot be
  pickled, at `faa13f6` either (`Rooting.parents` is a mappingproxy). `evehap.workers`
  pickles it before its first sample, so nothing is affected; the test therefore scores
  with `score_all` rather than `classify` before pickling.  
  **Two implementations.** The Python scorer stays, selectable: `EVEHAP_SCORER=python`
  (`default_engine`, `evehap/core/scorer.py`; the default is `rust`). It is
  `_all_node_scores`, `_table_score` and `rank_scored` there. `evehap/core/scorer_engines.py`
  compares the two on every profile a run scores; `ci.yml` runs the fast tier a second time
  with the Python scorer on Python 3.12; `tests/installed` holds each wheel to the
  comparison on its own platform (the design's risk 6). Removing the Python scorer is a
  later commit of its own, after review.  
  **Equal, node by node** (`scripts/compare_scorer_engines.py`; score bits, evaluated count,
  rank and tie group; laptop, macOS arm64):

  | Input | Tree | Samples | Scorings x nodes | Node scores | Differ |
  |---|---|---|---|---|---|
  | Golden set (`tests/fixtures/golden/`) | rcrs | 129 | 129 x 6,380 | 823,020 | 0 |
  | Golden set | rsrs | 129 | 129 x 5,435 | 701,115 | 0 |
  | Golden set | rcrs17 | 129 | 129 x 5,435 | 701,115 | 0 |
  | Golden set | mitoLeaf, both scorers | 129 | 258 x 6,409 | 1,653,522 | 0 |
  | Fast simulation slice (17 cells, 51 no-calls) | rcrs, rsrs | 680 | 680 | 4,017,100 | 0 |
  | 1000 Genomes phase 3, 2,534 sequences | rcrs | 2,534 | 2,534 x 6,380 | 16,166,920 | 0 |
  | The same | rsrs | 2,534 | 2,534 x 5,435 | 13,772,290 | 0 |

  37,835,082 node scores, 0 differ. The mitoLeaf tree is the pinned one
  (`EVEHAP_DATA_DIR`); its unweighted scorer was compared on every sample though a FASTA
  never chooses it. The 2,534 sequences are the validation set's phase 3 FASTA joined into
  one file (sha256 `6df01302...`), not in the repository.  
  **No call moved.** `evehap classify` from the wheel of `faa13f6` and from the wheel of
  `eb5af2e`, each in its own venv, every TSV column but `evehap_version` (38) and every JSON
  field but `provenance` (42): the golden set on rcrs, rsrs and rcrs17 (387 rows), the 2,534
  phase 3 sequences on rcrs, and a 150-sample 1000 Genomes VCF with `--include-filtered` on
  rcrs: **3,071 calls, 0 differ**, 0 no-calls, 0 rows in error; the ten files are
  byte-identical.  
  **Time, one process, laptop** (Apple arm64, macOS, Python 3.12, other jobs running the
  whole time, load average about 20 on 16 cores: indicative only; the VM's figures are
  under "Run on the VM" below).
  Wall seconds, three runs each, base and final alternating; median (lowest to highest):

  | Input | `faa13f6` | `eb5af2e` | Saved | Peak memory |
  |---|---|---|---|---|
  | Golden FASTA, 129 records | 14.02 (14.02 to 14.04) | 11.91 (11.88 to 12.07) | 2.1 s, 15% | 190 to 202 MB |
  | VCF, 150 samples, `--include-filtered` | 5.51 (5.41 to 5.56) | 3.74 (3.64 to 5.01) | 1.8 s, 32% | 230 to 240 MB |
  | FASTA, 2,534 records | 281.8 (279.4 to 295.9) | 245.5 (239.7 to 245.9) | 36.3 s, 13% | 186 to 196 MB |

  By phase, one more run each with timers on the scorer's methods (seconds; "reading and
  the rest" is the whole run less `Classifier.classify`):

  | Input | | Whole | Reading and the rest | Per-sample preparation | Reference evidence | Node scores and ranking | `informative_sites` |
  |---|---|---|---|---|---|---|---|
  | Golden FASTA, 129 | before | 14.8 | 10.0 | 0.5 | 0.2 | 2.5 | 0.1 |
  |  | after | 12.3 | 9.9 | 0.4 | 0.2 | 0.4 | 0.1 |
  | VCF, 150 samples | before | 5.4 | 2.0 | 0.1 | 0.3 | 2.2 | 0.2 |
  |  | after | 3.7 | 2.0 | 0.1 | 0.3 | 0.5 | 0.1 |
  | FASTA, 2,534 | before | 287.1 | 206.5 | 9.5 | 4.2 | 45.8 | 2.6 |
  |  | after | 249.2 | 210.1 | 9.6 | 4.2 | 5.7 | 2.0 |

  So node scoring and ranking went from 45.8 s to 5.7 s of the large FASTA (18 ms to 2.2 ms
  a record), and `classify` as a whole from 80.5 s to 39.1 s. The design's budget put node
  scoring at about 72 s of 505 s on the VM, from a profiler's share; the VM run replaces
  both. Peak memory rose by about 10 MB a process: the tables are now held in Python and
  in Rust.  
  _To repeat on the VM_ (Linux, one core, idle), from archives of the two commits:

  ```bash
  # here
  for c in faa13f6 eb5af2e; do git archive --prefix=evehap-$c/ $c | gzip > evehap-$c.tar.gz; done
  # on the VM: each commit in its own venv; the install compiles the extension, so the VM
  # needs rustup (https://rustup.rs), which fetches the compiler rust-toolchain.toml pins
  for c in faa13f6 eb5af2e; do
    tar -xzf evehap-$c.tar.gz && python3.12 -m venv venv-$c
    (cd evehap-$c && rustup toolchain install && \
      ../venv-$c/bin/pip install -c .github/tool-versions.txt .)
  done
  venv-eb5af2e/bin/python -I -c "import evehap._core as c; print(c.version(), c.Scorer)"
  # from a directory that is neither checkout; three times each, base and final in turn
  for rep in 1 2 3; do for c in faa13f6 eb5af2e; do
    taskset -c 4 /usr/bin/time -v venv-$c/bin/evehap classify INPUT -q --tree-type rcrs \
      -o out.$c.tsv 2> time.$c.$rep.txt
  done; done
  cmp out.faa13f6.tsv out.eb5af2e.tsv
  ```

  `INPUT` is, in turn, R9's VCF (with `--include-filtered`), the golden FASTA and the
  2,534-record FASTA (`validation/results/benchmark/r9/README.md`). The engines are compared
  there with `PYTHONPATH=. python scripts/compare_scorer_engines.py --tree-type rcrs INPUT`
  from the `eb5af2e` checkout, and the simulation with
  `EVEHAP_SCORER=python PYTHONPATH=. python -m tests.truth.simulation --workers 20` beside a
  run without the variable.  
  **Checks** (Mac, after the last code change): the fast tier on two workers, 6,278
  passed and 16 skipped, and the same again with `EVEHAP_SCORER=python`; the whole suite but
  integration and simulation on two workers, 7,359 passed and 18 skipped, in 23 minutes;
  ruff, black and mypy clean with the pinned versions; `cargo fmt --all --check`,
  `cargo clippy --workspace --all-targets --locked -- -D warnings` and
  `cargo test --workspace --locked` (30 tests) clean; `python -m build` and
  `check_dist.py` on the sdist and the wheel built from it pass; `tests/installed` against
  that wheel, 19 passed and 1 failed, the one that needs the venv's path to be its resolved
  path, which `/tmp` on a Mac is not; `evehap classify --workers 2` on the 150-sample VCF,
  150 rows identical to one worker's; the CLI with `EVEHAP_SCORER=python` on the golden set,
  129 rows identical. `release.yml` and `packaging/bioconda/` were read and need no change:
  the wheel jobs build whatever the crate holds and run `tests/installed`, and the recipe
  imports `evehap._core`. Only this entry, the changelog and the design note changed after
  those runs.  
  **Differs from the note,** each for the reason given:
  - No `crates/evehap-core`. The note says that crate "comes with the first piece that has
    Rust code to hold". The scorer is a module of the one crate instead, `scorer.rs`, with
    no Python in it, so it moves to a crate of its own by moving the file. A second
    workspace crate has no source in `Cargo.lock`, so the wheel's SBOM would name a crate
    that `check_dist.py` refuses, and `tests/test_crate_manifests.py` holds the workspace to
    one crate; both are R11's reviewed release checks and are not R12's to loosen.
    `Cargo.lock`, `THIRDPARTY-LICENSES`, `release.yml` and the Bioconda recipe are unchanged.
  - The switch is an environment variable read when a scorer is made, not an option: the
    note says "an internal switch".
  - CI runs the fast tier on both engines on one Python version (3.12), not on all four.  
  **The wheel.** Three more package files (`_core.pyi`, `core/native_scorer.py`,
  `core/scorer_engines.py`): 114 tracked package files and 7 build files, which
  `check_dist.py` holds to the checkout for the sdist and the wheel built from it.  
  _After the review (rust-scorer, 2026-12-30), three follow-ups; no scorer code and no
  Rust changed, so the extension is as `eb5af2e` built it:_
  - **The comparison holds the list `score_all` returns.** `compare`
    (`evehap/core/scorer_engines.py`) read the Rust engine's node scores and ranks
    (`node_scores`, `placed`) and never the list it hands `score_all`
    (`NativeScores.ranked`, built in `lib.rs`): that list reversed, emptied or with its best
    two swapped reported 0 differences. It is now held to the Python ranking place by
    place, by name and by the bits of each score, its entries are counted (`Tally.ranked`)
    and differences are counted by kind (`Tally.kinds`). The tests alter only that list
    (best two swapped, emptied, one score moved by one ulp) and failed before the change
    with 0 differences found. `tests/installed` and `scripts/compare_scorer_engines.py` call
    the same `compare`. The golden set again, engine against engine: rcrs 823,020 node
    scores and 821,944 ranked entries, rsrs 701,115 and 700,137, rcrs17 701,115 and
    700,039, **0 differ**; 129 samples each, 0 no-calls.
  - **The simulation node by node, in shards.** `comparing` tallies its own process, and
    the script offered the 680-sample slice only. `--simulation --shard I/N --out DIR` runs
    one shard of the full tier's 1,600 batches (every N-th, so each shard has a share of
    every cell) in one process and writes its tally; `--merge DIR` sums them and refuses a
    missing shard, a sample count that is not the grid's, a difference, a sample not
    classified, a shard that compared nothing, and shards that did not compare both
    engines or did not run alike (`tests/truth/simulation/engine_shards.py`,
    `tests/test_truth/test_engine_shards.py`). Each record names the engines compared,
    the engine the calls were made with, `$EVEHAP_SCORER` and the versions of eveHap and
    `evehap._core`, taken from the run. Shard 1 of 200 on the laptop: 400 samples (23
    no-calls, 0 errors), 400 profiles, 2,363,000 node scores and 2,159,882 ranked entries,
    0 differ, 48 s; the merge of that one shard fails, as it must, naming the 199 missing.
  - **A missing compiled module.** Without `evehap/_core*.so`, `import evehap` said
    "cannot import name '_core' from partially initialized module 'evehap' (most likely due
    to a circular import)". `evehap/core/native_scorer.py`, still the one module that
    imports it, raises an ImportError naming `evehap._core` and saying to reinstall,
    whatever `EVEHAP_SCORER` says; tested in a process where the module cannot be found,
    the built file untouched. `EVEHAP_SCORER` set to nothing is the default engine.  
  **Run on the VM** (popmix-fast, 2026-12-30 and 31; `docs/design/rust-core.md`, "Measured,
  on the VM").
  - One core, on rcrs, wheels of `faa13f6` and `eb5af2e`, median of three: the 2,534-sample
    VCF 167.72 s to 111.10 s, the 2,534-record FASTA 539.35 s to 473.09 s, the deep BAM
    32.14 s and 32.22 s; 5,069 calls, 0 differ. Peak memory rose by about 4.5 MB on the VCF.
    Haplogrep 3 that day: 30.7 s and 73.8 s. R9's figures were on rcrs17, so its 143.8 s
    and 505 s are not this base.
  - The simulation row for row, base `faa13f6` against `3d48053`, 20 workers each:
    **80,000 calls, 0 differ**; the two `calls.tsv.gz` are byte-identical (sha256
    `4e5e58c9...`) and `table.txt` differs only in its header (commit, time, command,
    minutes: 46.5 and 44.8).
  - The simulation node by node at `3d48053`, 200 shards of 200, Python against Rust:
    80,000 samples (0 not ok, 2,716 no-calls), 83,802 scorings, **495,066,930 node scores
    and 462,711,093 ranked entries, 0 differ**.
  - Linux: `tests/installed` 20 passed; `tests/test_scorer_engines.py` 43 passed on each
    engine; `cargo test` 30 passed (Python 3.12 only).
  - Not run: rcrs17 timing, the JSON output on the VM, the BAM sets.

  **The simulation's proof, as run on the VM.** Two runs, both needed
  (`docs/design/rust-core.md`, "Proof"): calls row for row, base `faa13f6` against the
  final commit; and node by node between the engines at the final commit. The committed
  `tests/truth/simulation/results/calls.tsv.gz` was made at `364d33e` (1.3.2) and is not
  the base.

  ```bash
  # here
  final=$(git rev-parse --short rust-scorer)
  for c in faa13f6 $final; do git archive --prefix=evehap-$c/ $c | gzip > evehap-$c.tar.gz; done
  # on the VM (44 cores), final=... as above: each commit in its own venv, installed in
  # place so the tree holds the extension the tests import (faa13f6 builds one too, R11)
  for c in faa13f6 $final; do
    tar -xzf evehap-$c.tar.gz && python3.12 -m venv venv-$c
    (cd evehap-$c && rustup toolchain install && \
      ../venv-$c/bin/pip install -c .github/tool-versions.txt -e ".[dev]")
  done
  unset EVEHAP_SCORER
  # 1. node by node: 200 shards, 40 at a time, one process each
  out=$PWD/engine-shards-$final && mkdir -p $out
  (cd evehap-$final && seq 1 200 | xargs -P 40 -I{} sh -c \
    "PYTHONPATH=. ../venv-$final/bin/python scripts/compare_scorer_engines.py \
      --simulation --shard {}/200 --out $out > $out/log-{}.txt 2>&1")
  (cd evehap-$final && PYTHONPATH=. ../venv-$final/bin/python \
    scripts/compare_scorer_engines.py --merge $out); echo "merge exit $?"
  # 2. row for row: the simulation at each commit, then the calls compared
  for c in faa13f6 $final; do
    (cd evehap-$c && PYTHONPATH=. ../venv-$c/bin/python -m tests.truth.simulation \
      --workers 40 --commit $c --out ../sim-$c)
  done
  cmp sim-faa13f6/calls.tsv.gz sim-$final/calls.tsv.gz && echo "80,000 rows, 0 differ"
  ```

  The merge prints one line (shards, samples, node scores, ranked entries, differences by
  kind, the engines) and exits 0 only for all 200 shards, 80,000 samples and 0
  differences; a shard that failed leaves no record and its `log-I.txt` says why.
  `calls.tsv.gz` is written sorted with no timestamp, so equal calls are equal bytes; if
  `cmp` differs, `zdiff` lists the rows.  
  **Not done, not proven.**
  - The VM timing: one core on idle popmix-fast, base against `eb5af2e`, with R9's inputs
    (the 2,534-sample VCF was not at hand here), and the budget of
    `docs/design/rust-core.md` redrawn from it.
  - The truth simulation (80,000 calls), which the note asks for once per ported piece, on
    the VM: row for row against `faa13f6` and node by node between the engines, with the
    commands above; and the standing comparison's BAM sets.
  - Linux: nothing here ran on Linux. The bit-equal tests in `tests/installed` run on each
    wheel's platform only when `release.yml` or `ci.yml` runs.
  - Review: one reviewer and one challenger, then the removal of the Python scorer.
  - `EVEHAP_SCORER` set to anything but `rust`, `python` or nothing stops the run with the
    message under "unexpected error", which calls it a bug in eveHap. Left so after the
    review: the scorer is made while the tree loads, after the options are checked, so a
    usage error for it needs a check in `check_options`, an `OptionError` and its
    error-site entries, for a switch that is not an option of the command.
  - `tests/durations.json` is not refreshed; the four whole-golden-set tests are marked
    `slow` by hand.

- [x] **R13** FASTA reading faster, in Python _(lead, 2026-12-31; redrawn the same day by its design review)_  
  Step 4 of `docs/design/rust-core.md`, "The FASTA piece". After R12 the 2,534-record FASTA
  takes 473.1 s on one core of the VM against a target of 81.2 s, and reading is 393.3 s of it.
  Phase A measured reading and designed a Rust reader. The design's review and its challenge
  (2026-12-31; 1 hold, 3 corrected, 0 wrong, 0 not required, 0 added) found the Python-only
  option mis-estimated and the better first step, so R13 is that option: the reader made faster
  in Python, with no call and no profile changed. The Rust reader is R14.  
  _Done (rust-fasta, 2026-12-31):_ `edfd478`, built and proved on a Mac, then reviewed,
  the review challenged, and proved and timed on the VM (below). Pushed as a draft pull
  request the same day.  
  **What changed.** The reader made an `AlleleObservation` for each of a record's 16,569
  positions, then asked each for its alleles to find the deletions and the codes. The fast
  reader (`evehap/adapters/fasta_profile.py`):
  1. shares the reference's own observations between records, so a record makes an observation
     only where it differs (3 for a record with 3 substitutions, was 16,568);
  2. reads only the columns that differ, by the rule the old reader has for every column;
  3. places deletions and looks for mixed sites only in a record that has one, since only a
     column that differs can hold either;
  4. finds the chain's anchors without a list for every stretch: a stretch that occurs once in
     the reference is known by its reference index, so the record's stretches recur only if two
     have one index (`fasta_alignment._lone_anchors`);
  5. does not search for the chain where the anchors' reference indices already rise: all of
     them are then the one longest chain (`fasta_alignment._chain`).  
  Beyond the five the review named, measured first and equal by construction, each alone on 12
  of the records: placement cuts each stretch of the record out and looks it up once
  (`_found_anchors`, both strands 3.05 ms to 2.51 ms a record), measures each different start
  once, not each anchor (`_with_near_starts`, 1.96 ms to 0.86 ms), and the count of differences
  that decides whether to align upper-cases an ASCII record once, not a character at a time
  (0.64 ms to 0.15 ms). The five themselves: the chain's anchors 6.54 ms to 2.02 ms, the chain
  1.95 ms to 0.31 ms, and the walk with the placing of deletions and the profile 22.80 ms to
  0.71 ms. Rotated and cut genomes and fragments take the same walk as complete genomes (the
  prototype left them on the old code); a part of the reference's observations is copied in the
  alignment's order, and where the record has a base at the placeholder 3107 the order is
  rebuilt.  
  **Shared observations cannot be changed.** An `AlleleObservation` is a frozen dataclass and
  its alleles a read-only mapping, as before. Its `major_allele` is worked out when the shared
  one is made, so nothing is written to it later. The dictionary that holds them never leaves
  `fasta_profile`: each profile takes its own copy (`_reference_part`), so adding to or dropping
  from one profile's observations reaches no other. Tests: setting a field raises, setting an
  allele raises, a profile emptied by its caller leaves the next record's profile equal to the
  reference reader's.  
  **The reader it replaces is kept,** unchanged, as the reference behind the internal switch
  `EVEHAP_FASTA=reference` (`evehap/adapters/fasta_switch.py`, as `EVEHAP_SCORER`): chosen over
  comparing two checkouts because profiles are then compared in one process, object for object
  and in order, by a test that CI runs, and CI's second fast-tier run takes the old reader. It
  is to be removed in a commit of its own after the review (`docs/design/rust-core.md`, "Two
  implementations"). Of `fasta.py`'s functions at `0010449`, 18 are byte-identical and 7 changed
  only where they name the reader or hand over to the fast one; the 10 helpers both readers use
  moved byte-identical to `fasta_columns.py`. The reference path was also held to the `0010449`
  checkout itself (below).  
  **A record with a letter outside ASCII** is read as before. The prototype paired columns
  without the check that the two sequences in upper case are of one length, so a record with a
  sharp s (upper case `SS`), which stopped with an error, was read one position on and a J1c2
  came out `H2a 0.501 low`. The check is kept (`zip(..., strict=True)`), and a record read
  position by position is still upper-cased a character at a time. Seen on the way and left as
  it is: a sharp s in a record that is aligned is not always refused today; where the pieces'
  lengths happen to pair off it is read as two `S` codes. Both readers do the same.  
  **Proof: profiles and calls.** Equal means every attribute of the `AlleleProfile`, values and
  their types, with the order of every dictionary and list, the major allele of every
  observation, and a refusal by exception type and message (`evehap/adapters/fasta_engines.py`;
  an attribute it does not know stops it; 16 attributes, each shown to be caught when altered,
  `tests/test_fasta_engines.py`). `scripts/compare_fasta_engines.py` reads every record with
  both readers and classifies the file with each:
  - golden set, 129 records, on rcrs, rsrs, rcrs17 and the pinned mitoLeaf tree
    (`EVEHAP_DATA_DIR=/tmp/r3job/net/data`): 516 profiles, 0 differ; 516 calls, 0 differ;
  - the 2,534 phase 3 records (sha256 `6df01302...`, not in the repository) on rcrs, rsrs and
    rcrs17: 7,602 profiles, 0 differ; 7,602 calls, 0 differ;
  - generated records (`tests/fasta_records.py`, a generator with a fixed seed, no person's
    sequence): 718 in 69 kinds, 12 of each of 59 kinds made from tree nodes and the rCRS and 10
    alignments written by hand: 644 profiles equal, 74 refusals equal (a sharp s, and records
    that are not mtDNA), 0 differ;
  - the fast simulation slice: 680 samples, its 40 FASTA records, 0 differ;
  - against the base itself: a digest of every record's whole profile or refusal from a checkout
    of `0010449`, from the reference reader and from the fast reader, on the golden set, the
    2,534 records and the 708 generated records that are files: 3,371 records, 0 differ, base
    against either;
  - the command's output, base `0010449` against `edfd478`, every TSV column but
    `evehap_version` and every JSON field but `provenance` (`--top-n 5`): the 2,534 records on
    rcrs, 2,534 calls, 0 differ; the golden set on rcrs, rsrs and rcrs17, 387 calls, 0 differ.  
  Records are counted by the line of the reader they reach, not by how they were made (Python
  3.12's `sys.monitoring`): the fast reader has 149 lines (all of `fasta_profile`, the new
  functions of `fasta_alignment` and `fasta_placement`, and `_add_insertions`, which both
  readers use), and the 718 generated records leave none unreached; `--lines` prints the count
  for each. Of the insertion's five outcomes: added 73 records, joined 2, anchor marked
  unobserved 13, unknown 47, and dropped in an end margin 1. No generated record makes the
  aligner give two insertions apart in one repeat, so "joined" is reached by the alignments
  written by hand, as two pieces can give it.  
  **A39 is unchanged:** the rCRS with a C inserted after 309 and one after 315 is read as
  `309.1CT 310C` by both readers (a test holds it, and 12 generated records).  
  **Time** (one process, timers and no profiler, the real command writing TSV and JSON, the
  2,534 records on rcrs, median of three runs taken in turn, on a laptop other jobs kept busy,
  so indicative): whole 240.6 s to 82.3 s; reading 194.9 s to 41.2 s; parsing 2.3 s and 2.4 s;
  `classify` 39.0 s and 38.0 s; garbage collection 81.6 s of CPU to 4.7 s; peak memory 215 MB to
  227 MB. Of the 16.3 ms a record left, about 6.9 are Biopython's alignment and 5.3 the three
  scans of the record's 16,550 stretches. The golden set's 129 records: whole 11.9 s to 4.9 s,
  reading 8.9 s to 2.0 s. By kind of record the gain is for complete genomes: a tree node 53.0
  to 17.4 ms, rotated 69.4 to 31.1, a 5 kb fragment 127.7 to 111.0, the control region 184.3 to
  179.8, HVS-I 75.1 to 73.3 (`docs/design/rust-core.md` has the table).  
  **Left on the old code, with the reason.** A fragment's time is Biopython's table with the
  reference's ends free (115 of 124 ms a fragment), and a record with no anchors (`U` for `T`, a
  genome masked base by base, 1.5 s and more) is one table of the whole: nothing round them in
  Python reaches that. The junction of a rotated or cut genome (`fasta_junction`, 10 ms of 34)
  makes a tuple for every base and sorts them; it is 115 lines of its own logic and was not
  rewritten. The cuts (1.4 ms) and the reverse strand's scan (1.0 ms, which a bound on the
  reference's own reverse-complement stretches could skip) were measured and left. `gc.freeze()`
  is not used.  
  **Checks** (Mac, at `edfd478`, 2 workers): the fast tier 6,392 passed, 16 skipped; the fast
  tier with `EVEHAP_SCORER=python EVEHAP_FASTA=reference` 6,392 passed, 16 skipped; the whole
  suite but integration and simulation 7,481 passed, 18 skipped, in 21 minutes; ruff and black
  clean; mypy 4 errors in 3 test files (`tests/test_workflows.py`,
  `tests/test_release_wheels.py`, `tests/test_core/test_derived_weights.py`), the same 4 at
  `0010449` in this environment and none in a file this task touched. Tests first, with one
  lapse: `fasta_profile.py` was drafted before its tests; the tests were then run with the
  reader's wiring taken out and 7 failed for the reasons expected (the sharing, the observations
  made, the chain not searched, the lines reached, CI's second run), and passed with it
  restored. Three existing tests were changed, none in what it expects of a call:
  `tests/test_adapters/test_fasta_alignment_cost.py` (a stand-in for `cuts`, which gained an
  argument), `tests/test_readme_thresholds.py` (two constants moved to `fasta_columns`) and
  `tests/test_error_sites.py` (the new modules' error sites listed).  
  **Run on the VM** (popmix-fast, 2026-12-31, base `0010449` against `893fef8`, each
  installed in place in its own venv; 12:58 to 15:48 UTC).
  - One core (`taskset -c 4`), the 2,534 records on rcrs, wall seconds, median (lowest to
    highest) of three, alternating: 474.19 (473.03 to 474.54) to 162.47 (162.27 to 163.09);
    peak memory 180 MB to 175 MB. With `EVEHAP_FASTA=reference`, one run: 471.29 s. The
    three pairs of output files and the reference reader's are byte-identical.
  - The simulation row for row: base, final, and final with the reference reader:
    **80,000 calls, 0 differ** each way; the three `calls.tsv.gz` are byte-identical
    (sha256 `4e5e58c9...`, also R12's).
  - Whole profiles, the two readers at `893fef8`, the 2,534 records on rcrs, rsrs and
    rcrs17: 2,534 profiles and 2,534 calls on each, **0 differ**; the 718 generated
    records (644 profiles, 74 refusals), 0 differ, no line of the fast reader unreached;
    the fast simulation slice's 40 FASTA records, 0 differ.
  - After it the 2,534 records are 2.0 times the target (81.2 s), from 5.8.

  **Review** (2026-12-31): one adversarial review of the build and its challenge: 0 hold,
  0 corrected, 0 wrong, 1 not required, 0 added. The reviewer's 5,000 adversarial records
  and 5,000 random alignments, and the challenger's 1,368 hard records in 36 kinds, 0
  differ. The one finding (the fast tier did not notice a lost `deletion_placements`) was
  not required; its test was added all the same (`f668c16`).

  **The commands, as run on the VM:** one core, base against final, and the simulation.

  ```bash
  # here
  final=$(git rev-parse --short rust-fasta)
  for c in 0010449 $final; do git archive --prefix=evehap-$c/ $c | gzip > evehap-$c.tar.gz; done
  # on the VM: each commit in its own venv, installed in place (the install compiles the
  # extension; rustup fetches the compiler rust-toolchain.toml pins)
  for c in 0010449 $final; do
    tar -xzf evehap-$c.tar.gz && python3.12 -m venv venv-$c
    (cd evehap-$c && rustup toolchain install && \
      ../venv-$c/bin/pip install -c .github/tool-versions.txt -e ".[dev]")
  done
  unset EVEHAP_FASTA EVEHAP_SCORER
  # 1. one core, three times each, base and final in turn; INPUT is the 2,534-record
  #    FASTA, then the golden FASTA (validation/results/benchmark/r9/README.md)
  for rep in 1 2 3; do for c in 0010449 $final; do
    taskset -c 4 /usr/bin/time -v venv-$c/bin/evehap classify INPUT -q --tree-type rcrs \
      -o out.$c.tsv 2> time.$c.$rep.txt
  done; done
  cmp out.0010449.tsv out.$final.tsv && echo "0 differ"
  # 2. whole profiles, the two readers, and the calls with each
  (cd evehap-$final && for t in rcrs rsrs rcrs17; do PYTHONPATH=. ../venv-$final/bin/python \
    scripts/compare_fasta_engines.py --tree-type $t INPUT; done)
  (cd evehap-$final && PYTHONPATH=. ../venv-$final/bin/python \
    scripts/compare_fasta_engines.py --generated 12 --slow --lines --fast-simulation)
  # 3. the simulation, row for row, base against final, and once with the reference reader
  for c in 0010449 $final; do
    (cd evehap-$c && PYTHONPATH=. ../venv-$c/bin/python -m tests.truth.simulation \
      --workers 40 --commit $c --out ../sim-$c)
  done
  (cd evehap-$final && EVEHAP_FASTA=reference PYTHONPATH=. ../venv-$final/bin/python \
    -m tests.truth.simulation --workers 40 --commit $final --out ../sim-$final-reference)
  cmp sim-0010449/calls.tsv.gz sim-$final/calls.tsv.gz && echo "80,000 rows, 0 differ"
  cmp sim-$final/calls.tsv.gz sim-$final-reference/calls.tsv.gz && echo "80,000 rows, 0 differ"
  ```

  **Not done, not proven.**
  - The budget of `docs/design/rust-core.md` is not yet redrawn by phase from a VM run
    with timers; the whole-run figures are above.
  - Linux: the proof above ran on Linux; the test suite did not, beyond CI.
  - The integration tests (`tests/test_integration`, `-m integration`), which need `../data`.
  - Review: one reviewer and one challenger, then the removal of the reference reader.
  - Real GenBank genomes and real fragments: the generated records are made from tree nodes.
    Real rotated records, and records with a real insertion beside a cut, were not looked for.
  - `EVEHAP_FASTA` set to anything but `fast`, `reference` or nothing stops the run with the
    message under "unexpected error", as `EVEHAP_SCORER` does (R12).
  - The lines a record reaches are counted on Python 3.12 or later; on 3.11 that one test is
    skipped.
  - `tests/durations.json` is not refreshed; the two tests of the whole golden set and of three
    records of every kind are marked `slow` by hand.

  _Phase A, as it was recorded before the review; its step shares and its figure for the
  Python-only option are corrected in `docs/design/rust-core.md`, "After the review: Python
  first" (about a third of the CPU was the garbage collector walking the loaded tree, and
  `placements_across_codes` is about 7.9 ms a record alone, not 23.9):_  
  _Phase A, measured and designed (rust-fasta, 2026-12-31); nothing built, no behaviour
  changed:_  
  **Measured** (one process, timers and no profiler, an Apple arm64 laptop that other jobs
  kept busy, so indicative; the 2,534 phase 3 records, sha256 `6df01302...`, rcrs, at
  `8ebf461`, Biopython 1.89): whole 256.2 s, reading 211.7 s, `classify` 40.0 s. 2,534
  records: 702 are read position by position with no aligner, 1,832 are aligned in 29,180
  pieces, of which 25,687 are taken as they are (R6) and 3,493 go to Biopython; none is
  cut, rotated, turned, a fragment or refused, and none has an insertion. Seconds of
  reading: parsing 2.4; placement 20.0 (14.2 of it the anchors on both strands); the
  chain's anchors 33.1 and the chain 5.5; whether to align, the cuts and the test of each
  piece 4.2; Biopython 16.9 (16.3 in its C code); the walk 44.2; reading position by
  position 16.2; placing deletions 64.0 (60.5 of it `placements_across_codes`, the first
  to ask each of a record's 16,569 new observations for `major_allele`); the rest of the
  profile 5.3. So 7.7% of reading is inside the aligner and 92% is Python run for every
  base.  
  **Three throwaway measurements,** none in the repository: a profile made from shared
  reference observations takes 0.30 ms a record against 10.9 ms and is equal on 40 of 40
  golden records; the anchors, chain, cuts and a pass over every column take 5.6 s in Rust
  for the 2,534 records, the cuts of the 1,832 aligned records equal to Python's, 0 differ;
  a line-for-line Rust port of Biopython's `GOTOH_GLOBAL_ALIGN` and its first path gives
  the 3,493 pieces' alignments and scores with 0 differing, in 16.9 s, as long as
  Biopython takes.  
  **Options** (reading left, laptop): all of it in Rust with the aligner ported, 25.7 s;
  Rust but for the pieces' alignment, which stays Biopython, 25.7 s; Python only, about
  85 s, not built. **Recommended: the second,** as the note's order of work says: 186 s of
  211.7 s saved here (88%), by estimate about 346 s of 393 s on the VM and the whole about
  125 s, 1.5 times the target from 5.8. No crate is added. The target is not reachable by
  FASTA reading alone: start-up and classifying are 76.9 s of the 81.2 s. It needs the
  score table of a piece cut down too (a band, which needs the aligner to be ours and a
  proof) and the rest of classifying (64.2 s).  
  **The design** gives the boundary (a record in, a plan out, Biopython's blocks in, a
  reading out; the profile made in Python), the switch `EVEHAP_FASTA`, what equal means
  (every attribute of the profile, with its order; refusals by type and message; the plan),
  the proof sets (the real ones hold no insertion, rotation or fragment, so records are
  generated from every node of four trees), what stays in Python, the six commits in
  test-first order and the estimate, 240 to 420 agent-minutes.  
  **A39** is carried over unchanged, `309.1CT 310C`, and held so by the proof; the design
  says where its fix would go.  
  **Not done, not proven.** No production code. Nothing was timed on the VM: its figures
  here are the laptop's times 1.86, the two machines' ratio on this input. The Rust
  figures are from a program that places no indel and hands nothing to Python. The port of
  the aligner was not tried on a piece with a free end or an insertion. No crate's version
  or licence was checked online. The band is arithmetic, not a program.

- [ ] **R14** A FASTA record's plan in Rust; the aligner stays Biopython's (**not built; the fallback if R25 and R20 do not reach the target**) _(lead, from R13's design review, 2026-12-31; rewritten the same day after R-255)_  
  **Decision (owner, 2026-12-31, coord ruling R-255):** "C functios from biopython are going to
  be just as good as rust." So nothing that already runs in C is ported for speed. R13's
  throwaway had shown it for the aligner: a line-for-line Rust port of Biopython's
  `GOTOH_GLOBAL_ALIGN` gave the 3,493 pieces' alignments in 16.9 s, as long as Biopython takes.
  The aligner is first given less to do, in Python (R18). Rust takes only what is measured to
  be Python loops and object-making: the plan of a record. R16 has the order and the sums.  
  **What it changes.** For each record, in `evehap._core`: its stretches found on both strands
  (`fasta_placement._found_anchors`, twice), the strand, the agreed start, the rotation or the
  cut of a complete genome (`place`, `_agreeing`, `_cut_genome`), the chain's anchors and the
  chain (`fasta_alignment._lone_anchors`, `_chain`), whether the record needs aligning
  (`FASTAAdapter._needs_alignment`) and the cuts (`cuts`). In, once a record: its text. Out:
  the plan, as a few numbers and one list of cuts, not the 16,550 anchors. Every piece that may
  hold an indel still goes to Biopython, the walk and the profile stay R13's Python, and
  parsing stays Python. This is the design's option (b) without its walk, which R13 has since
  made 0.3 ms a record.  
  **Measured** (R16's profile: laptop, timers, no profiler, the 2,534 records, reading 43.1 s
  of the run's 57.5 s): the steps this takes are 18.3 s, 7.2 ms a record. `_found_anchors` on
  both strands 6.39 s, `_lone_anchors` 4.88 s, `place` itself 3.42 s, `cuts` itself 2.28 s,
  `_chain` 1.00 s, `_needs_alignment` itself 0.32 s. Each is a pass over a record's 16,550
  stretches or its 16,000 anchors, one Python object each.  
  **Expected.** R13's throwaway Rust did the anchors, the chain, the cuts and a pass over every
  column in 5.6 s for these records on the same laptop, so about 12.7 s less here; by the whole
  run's ratio (2.21) about 28 s on the VM, by reading's older ratio (2.0) about 25 s. An
  estimate: the throwaway is not in the repository and was not rebuilt.  
  **Why Rust and not numpy.** Measured for this task: the three scans alone as numpy arrays
  (3-bit codes, a 60-bit key a stretch, `searchsorted` in the reference's sorted keys) take
  3.54 s against 11.13 s, the anchors equal on the first 300 records. That is 7.6 s of the
  18.3 s, and it leaves the agreed start, the chain and the cuts walking lists of 16,000
  tuples. If this task is not built, that is the fallback, as a task of its own.  
  **The aligner: not ported, not banded.** After R18 Biopython's share of reading is 1.3 to
  4.2 s here (17.3 s today). A port with a proved band could remove at most that, and needs
  Biopython's tie-breaking reproduced path for path. Take it up only if the VM run after R18
  and this task still misses the target.  
  **Risk to calls and proof.** The plan decides where a record is cut and which way it is
  read, so a wrong plan moves calls. Proof as R13's: every attribute of every profile equal
  with its order (`evehap/adapters/fasta_engines.py`, a third reader), refusals equal by type
  and message, on the golden set, the 2,534 records on rcrs, rsrs and rcrs17, the generated
  records with every line of the Rust side's paths reached; then base against branch row by
  row on every field but provenance, "N calls, 0 differ"; and the simulation's
  `calls.tsv.gz` at sha256 `4e5e58c9...`, 80,000 calls, 0 differ.  
  **Not built (lead, 2026-12-31, after the design's review and challenge):** the same plan
  is first made with less work in plain Python, as R25. This design stays as the fallback.
  The review and its challenge: tally 0 hold, 3 corrected, 0 wrong, 2 not required, 2
  added. What they found, as the lead passed it on:
  - **Most of the saving does not need Rust.** Three facts about the rCRS let Python skip
    the turned strand's scan, the chain's second scan and the set of 16,000 tuples (R25
    has them). The reviewer's prototype took the laptop run from about 39.6 s to 27.9 s,
    against this design's 23 to 25 s.
  - **That prototype was not safe as written** (the challenge): it kept the last record's
    anchors in a module-level cache keyed on the object's identity, and a genome cut at
    index 0 is the same object, so the anchors were used against the rotated reference. 11
    of the 16,569 starts of the circular rCRS differ (8285 to 8295); a R9b1b at 0.964 high
    came out `H2a2a1 0.140 low`. Its "619 passed" compared it with itself, since it patched
    both readers.
  - **The count below is corrected:** 3,136 plans, not 3,179. 43 of the 516 generated
    records are answered "judge" and have no plan to compare.
  - **Planted faults that random records miss** (the challenge, in the throwaway): the
    proof sets must hold records aimed at each rule's boundary (R25's condition 6).
  - **On the VM the same night** (`20383b1`): FASTA 83.02 s against 81.2 s, 1.8 s short;
    the whole of this design is no longer needed to reach it.

  **Designed (`fasta-plan`, 2026-12-31):** `docs/design/rust-core.md`, "R14: the record's
  plan in Rust".
  - **The boundary.** `evehap._core.FastaPlanner`, built once a process from the rCRS and
    the reader's constants. `plan(record, force, reverse)` takes the record upper-cased, one
    byte a character, and gives the strand, the rotation, the cut of a complete genome,
    whether to align, the cuts, a byte a piece for R6's test, and a bit for each branch
    taken. Rust raises nothing for a record: every refusal stays in Python with its words.
    The switch `EVEHAP_FASTA` gains `rust` (the default), held to `fast`; no new crate.
  - **Measured again on `20383b1`** (laptop, timers, the 2,534 records; the run 40.05 s,
    reading 28.61 s): the steps the plan takes are 19.1 s, 7.5 ms a record
    (`_found_anchors` 6.31 s, `_lone_anchors` 4.65 s, `cuts` 2.99 s, `_agreeing` 2.72 s,
    `_chain` 0.98 s, the rest 1.5 s). A throwaway of 190 lines of Rust outside the
    repository makes the same plans in 1.9 to 3.9 s: 3,136 plans (the 2,534, the golden 129,
    473 of 516 generated records of 43 kinds; the other 43 are "judge") against the `fast`
    reader's, 0 differ.
  - **Expected:** the laptop run from 40.0 s to 23 to 25 s; on the VM 33 to 38 s less by
    the ratio 2.21, against about 9 s less for R20 alone.
  - **A39 need not come first** now that the walk and the profile stay in Python: the plan
    says only where the pieces end, and a cut lies in 140 bases equal to the reference.
  - **Estimate:** 150 minutes to hand-back, range 110 to 240.

  **Depends on:** R18 (done: the spacing of the cuts is settled before the rule is written
  twice). _As ordered by the review and challenge of 2026-12-31, before this design:_ then
  A39 so the C-tract's spelling is changed in one reader; the design above answers why that
  order is no longer needed. Before any Rust commit, as recorded then (each is taken up in
  the design):
  - **Write "first seen wins" into the design** for the tie between two starts as common:
    `_agreeing` (`evehap/adapters/fasta_placement.py`) takes `Counter.most_common(1)`, the
    first seen; the throwaway Rust took the maximum over a `HashMap`, whose order is random
    a run. Four test records tie today. R13 pins the rule in
    `tests/test_fasta_engines.py::test_of_two_starts_as_common_the_first_seen_is_the_one_agreed_with`.
  - **The proof classes the review lists,** counted by the code path reached and not by
    the kind of record: gap characters `-` and `.`, in place and in a record of another
    length; `U`; `force_alignment`; a code beside a deletion; letters outside ASCII. R13
    built them (`tests/fasta_records.py`, `evehap/adapters/fasta_engines.py`,
    `scripts/compare_fasta_engines.py --generated N --lines`); R14 extends the comparison
    to a third reader and the line count to the Rust side's paths. The review also asked
    for records under 20 bases, empty, all N and over the cell limit; the challenge found
    the existing refusal tests enough, on both engines. The generator has ten bases and
    all N; add the other two if the fast tier is not run on the Rust reader.
  - **Rewrite build step 1:** the plan is held to the Python reader's own (`place`, `cuts`
    and `_needs_alignment` give it), record for record, before any profile is compared. The
    design's step 1 compared finished profiles, which have lost how a record was cut.
  - **The switch:** `EVEHAP_FASTA` gains `rust`; say which Python reader it is held to and
    what a record with a letter outside ASCII gets (R13 keeps its length check and reads it
    a character at a time; the Rust side must refuse or hand back the same record).
  - **A stretch is compared as text, not as a hash alone:** the reference's stretch at 3107
    holds an `N`, and a record's stretch with any other letter matches none; a 2-bit code
    would lose both. The numpy measurement above kept them with 3-bit codes and a flag.

- [x] **R15** Classifying a sample faster, in Python _(lead, 2026-12-31)_  
  Step 3 of `docs/design/rust-core.md`, "The order of work": what `classify` does for a
  sample outside the node scores, 64.2 s of the FASTA's 473.1 s and 26.6 s of the VCF's
  111.1 s on the VM after R12. Measure it step by step, build what the measurements support
  in Python with no call and no output field changed, and design a Rust piece only if one is
  measured worth its boundary.  
  _Done (classify-speed, 2026-12-31):_ `e9c031d` and `96eccce`, cut from `rust-fasta` at
  `f668c16`; built and proved on a Mac, then timed and proved on the VM and reviewed ("On the VM"
  and "Review", below); nothing pushed, so no workflow has run.  
  **Measured** (`docs/design/rust-core.md`, "The rest of classifying", has the table step
  by step). One process, timers round the functions called once or a few times a sample,
  no profiler, the collector timed by `gc.callbacks`; an Apple arm64 laptop that other jobs
  kept busy (load average 14 to 20), so indicative; rcrs, base `f668c16`. The 2,534 phase 3
  records (sha256 `6df01302...`): whole 80.3 s, `classify` 36.95 s, 14.6 ms a sample, of it
  the Rust call 1.5 ms and the collector 1.2 ms. A 150-sample 1000 Genomes VCF with
  `--include-filtered` (sha256 `fb01188d...`, 3,892 records; the 2,534-sample VCF is not on
  the laptop): `classify` 7.0 ms a sample beside 0.54 s once a run. Two things were most
  of it, both avoidable work and not the algorithm:
  - the sample was asked about each of the tree's 5,068 informative states three times
    (`_carried`, `informative_sites`, `_reference_evidence`: 15,200 calls of
    `called_allele` a sample), with each state's weight looked up by a string made for it
    each time: 2.9 ms of a sequence and 3.3 ms of a VCF sample;
  - a complete sequence's 16,569 observations were read ten times (variant or not three
    times, mixed or not three times, the depth four times), sorted once and copied three
    times: 7.3 ms a sample, and nothing for a VCF sample, whose profile holds only its
    variants.  
  **What changed,** one change a commit:
  1. `e9c031d`, the informative states asked about once (`evehap/core/state_answers.py`).
     What is the tree's alone is worked out once a scorer; a sample is read only where it
     has something to say; the scores, the count of informative sites and the reference
     evidence read that one set of answers. Each sum adds the same numbers in the same
     order as before, one at a time (`functools.reduce(operator.add, ...)`, not `sum()`,
     which compensates for rounding since Python 3.12).
  2. `96eccce`, the observations read once (`evehap/core/profile_facts.py`): the variants,
     the mixed sites and the depths, taken when the profile is as it will be scored and
     handed to the six readers; a reader given another profile's facts refuses them. With
     it: the sample's weight worked from its variants, a profile copied only where the
     placeholder or a cluster changes it, the hotspot polys parsed once a tree and the
     placeholder found once a reference (`functools.lru_cache`), and the list of scores
     read without being copied to find one node's score or the first alternatives.

  No frozen dataclass is unfrozen, nothing is kept on a profile or an observation, and no
  process-wide switch is set. `scorer.py` is 742 lines and `backoff.py` 752, both under
  the 800 that `tests/test_code_size.py` holds.  
  **After** (the same runs, at `96eccce`): the records' `classify` 36.95 s to 14.99 s, 14.6
  ms a sample to 5.9; a VCF sample 7.0 ms to 3.1. The real command writing TSV and JSON,
  one process, base and branch in turn, the median of three:

  | Input, rcrs | Base `f668c16` | `96eccce` | Peak memory (max RSS) |
  |---|---|---|---|
  | 2,534 FASTA records | 80.71 s (79.84 to 81.30) | 58.07 s (58.04 to 58.96) | 213 MB (211 to 225) and 237 MB (216 to 242) |
  | VCF, 150 samples, `--include-filtered` | 3.70 s (3.55 to 3.76) | 2.99 s (2.97 to 3.03) | 244 MB (238 to 254) and 242 MB (241 to 244) |

  The FASTA's peak memory is not settled: a fourth pair, run side by side, gave 192 MB and
  195 MB, and the timed runs under the step timers 194 MB and 204 MB. The Python
  heap's own peak, by `tracemalloc` on the golden set's 129 records, is 108.7 MB at the base
  and 110.1 MB here, 1.4 MB more.  
  **On the VM (2026-12-31).** popmix-fast, one core (`taskset -c 4`), base `f668c16` and
  `215e590` in turn, three times, the median; rcrs, the commands below:

  | Input, rcrs | Base `f668c16` | `215e590` | Peak memory |
  |---|---|---|---|
  | VCF, 2,534 samples, `--include-filtered` | 110.17 s (109.80 to 110.86) | 89.38 s (88.95 to 89.48) | 230 MB and 233 MB |
  | 2,534 FASTA records | 163.80 s (163.76 to 164.06) | 123.51 s (123.40 to 123.53) | 220 MB and 221 MB |

  The TSV of base and branch is the same bytes in each of the 6 pairs (`cmp`): 2,534 calls
  each, 0 differ. The truth simulation at both commits, 20 workers each: `calls.tsv.gz` has
  sha256 `4e5e58c9af7db6c3cedc4538a338255ba3a4364cd95a07372bd98351b80144bb` at both, the
  hash of R12's and R13's too: **80,000 calls, 0 differ.**  
  **The 2.0.0 target is not yet met.** Haplogrep 3 on the same machine plus 10% is 81.2 s
  for the FASTA and 33.8 s for the VCF: the FASTA is now 1.5 times its target and the VCF
  2.6 times.  
  The run was of `215e590`. The two commits after it (the review's follow-ups, below)
  change the comparison tool and tests only, nothing `classify` runs, and were not timed.  
  **Proof: two checkouts, not a switch.** The changes are inside a dozen functions of one
  flow and replace no engine, so an old path behind a switch would be each of them twice.
  The base, `git archive f668c16` installed in its own venv, and the branch each ran the
  command with `--top-n 5`, and every row was compared: all 38 TSV columns but
  `evehap_version` and all 42 JSON fields but `provenance`, with each set's exit status and
  its stderr. **11,131 calls, 0 differ:**

  | Set | Trees | Calls | Differ |
  |---|---|---|---|
  | Golden FASTA, 129 records | rcrs, rsrs, rcrs17, mitoLeaf | 516 | 0 |
  | 2,534 phase 3 records | rcrs, rsrs, rcrs17 | 7,602 | 0 |
  | VCF, 150 samples, `--include-filtered` | rcrs, rsrs | 300 | 0 |
  | Fixtures: 5 BAM and CRAM (with and without `--damage-filter`), the HSD's 4 rows, 2 microarrays | rcrs, rsrs, mitoLeaf | 48 | 0 |
  | The fast simulation slice, 680 samples (340 on both trees, 180 BAMs on mitoLeaf too) | rcrs, rsrs, mitoLeaf | 860 | 0 |
  | 830 samples of the 83 simulation cells the slice leaves out | rcrs, rsrs, mitoLeaf | 1,205 | 0 |
  | 200 generated FASTA records in 50 kinds (`tests/fasta_records.py`) | rcrs, rsrs, mitoLeaf | 600 | 0 |

  Of the 11,131: 1,840 on incomplete input (`coverage_fraction` under 0.999: the BAMs, the HSD's
  ranges, the microarrays and the generated records that are not whole), 1,009 backed off, 152
  no-calls, 429 unweighted at low depth, 175 with mixed sites, 75 with a minor haplogroup called,
  66 error rows (generated records that are refused, the same text on both) and none on the
  reference haplogroup's fallback. The other engines too: the branch with `EVEHAP_SCORER=python
  EVEHAP_FASTA=reference` against the same base outputs on every set but the phase 3 records,
  3,529 calls, 0 differ; and the phase 3 records on rcrs and rcrs17 with `EVEHAP_SCORER=python`,
  5,068 calls, 0 differ. `tests/test_scorer_engines.py` and the simulation slice
  (`tests/test_truth/test_simulation_fast.py`), slow tests included, pass on each scorer engine:
  240 passed on each, with this task's test files.  
  **Tests.** 23 new (`tests/test_core/test_state_answers.py`,
  `tests/test_core/test_profile_facts.py`): the one pass against `_carries_state` for every state
  on both trees, on simulated profiles (complete and variant-only), one with positions marked
  unobserved and one with unknown insertions; the reference evidence and the informative sites
  against the definitions written out; the facts against `get_variants`, `is_heteroplasmic` and
  `mean_depth`, with a hand-worked profile; and how often an observation is asked. **Three
  existing tests were changed, none for a value:** R5's
  `test_score_all_asks_about_each_distinct_state_once` (`tests/test_scoring_once.py`) counted
  5,068 calls of `_carries_state`, the mechanism this replaces, and is now three tests: that
  scoring calls it for no state, that the answers are worked out once a sample, and that
  there are 5,068 answers (that each is `_carries_state`'s is tested in
  `tests/test_core/test_state_answers.py`, among the 23); and two stand-ins for a scorer's method
  take the argument it now takes (`tests/test_core/test_score_ties.py`,
  `tests/test_scorer_engines.py`). The error inventory gains `profile_facts._checked`, an
  invariant. The fast tier on the Mac: 6,496 passed, 16 skipped, on the default engines and again
  with `EVEHAP_SCORER=python EVEHAP_FASTA=reference`. ruff and black clean; mypy reports 4 errors
  in 3 test files (`tests/test_release_wheels.py`, `tests/test_core/test_derived_weights.py`,
  `tests/test_workflows.py`), the same 4 as at the base and none in a file this task touches. No
  Rust changed, so the crate's checks were not run.  
  **Left, and why** (ms a sample for a sequence and for a VCF sample; the note has the
  table):
  - The Rust call, 1.5 and 1.2, with 0.5 of collection inside it. R12's piece. From
    outside, ranking and listing every scoring node looks like a large part of it
    (`evehap._core.rank` alone takes 0.7 ms on 6,372 entries) and `classify` reads only the
    best tie group, one node's score and five alternatives. Not designed: it needs timers
    inside `Scorer.score` first. The whole call bounds the gain at 2.0 ms a sample, 5.1 s
    of the 2,534 records here.
  - Reading a complete sequence's observations once, 1.5, and its answers, 0.6. They read
    16,569 Python objects of which about 40 differ from the reference, and Rust could not
    read them without a call for each. A profile that holds only what differs, as a VCF's
    does, would make both about 0.06 ms; that changes `AlleleProfile` for every reader of
    one and belongs with R14's design.
  - Tried and not kept: the three answers kept on each observation
    (`functools.cached_property`). A pass is then 0.2 ms, not 0.3 to 0.5, but each
    observation that keeps a second value is 320 bytes larger, 5.3 MB for a sample read
    from a BAM.
  - The back-off walk, 0.5, building the result, 0.3, and reading the indel clusters, 0.2:
    the work itself.

  **No Rust piece is proposed,** so there is no design to review: `_reference_evidence`,
  the note's candidate, is 0.16 ms a sample after the first change.  
  **As run on the VM** (popmix-fast; the results are under "On the VM", above):

  ```bash
  # here
  final=$(git rev-parse --short classify-speed)
  for c in f668c16 $final; do git archive --prefix=evehap-$c/ $c | gzip > evehap-$c.tar.gz; done
  # on the VM, final=... as above: each commit in its own venv, installed in place
  for c in f668c16 $final; do
    tar -xzf evehap-$c.tar.gz && python3.12 -m venv venv-$c
    (cd evehap-$c && rustup toolchain install && \
      ../venv-$c/bin/pip install -c .github/tool-versions.txt -e ".[dev]")
  done
  unset EVEHAP_SCORER EVEHAP_FASTA
  # 1. one core (R9's), base and branch in turn, three times; FASTA=the 2,534 phase 3
  #    records, VCF=the 2,534-sample phase 3 chrMT VCF, as R9 and R12 timed them
  for rep in 1 2 3; do for c in f668c16 $final; do
    /usr/bin/time -v taskset -c 4 venv-$c/bin/evehap classify $FASTA --tree-type rcrs -q \
      -o fasta-$c.tsv --json-output fasta-$c.json --top-n 5 2> fasta-$c.$rep.time
    /usr/bin/time -v taskset -c 4 venv-$c/bin/evehap classify $VCF --include-filtered \
      --tree-type rcrs -q -o vcf-$c.tsv --json-output vcf-$c.json --top-n 5 2> vcf-$c.$rep.time
  done; done
  grep -H -e "Elapsed (wall clock)" -e "Maximum resident" *.time
  # the rows: every column but evehap_version (the version is the same here, so cmp serves)
  cmp fasta-f668c16.tsv fasta-$final.tsv && cmp vcf-f668c16.tsv vcf-$final.tsv && \
    echo "5,068 rows, 0 differ"
  # 2. the simulation at each commit, row for row
  for c in f668c16 $final; do
    (cd evehap-$c && PYTHONPATH=. ../venv-$c/bin/python -m tests.truth.simulation \
      --workers 20 --commit $c --out ../sim-$c)
  done
  cmp sim-f668c16/calls.tsv.gz sim-$final/calls.tsv.gz && echo "80,000 rows, 0 differ"
  ```

  `calls.tsv.gz` is written sorted with no timestamp, so equal calls are equal bytes; if
  `cmp` differs, `zdiff` lists the rows. The two TSVs of a timing pair are equal bytes only
  while both commits carry the same version, as they do; the JSON holds `provenance` and is
  compared field by field, not with `cmp`.  
  **Not done, not proven.**
  - No workflow has run; on Linux only the VM's timing and simulation ran, not the tests.
  - The integration tests (they need `../data`) and the slow tier were not run.
  - Peak memory, as said above.
  - `tests/durations.json` is not refreshed.
  - The small changes of `96eccce` (the copies, the caches, the scans of the scores) are
    held by the whole-result proof and by the tests of what each function returns, and but
    for the hotspot polys have no test of their own mechanism.

  **Review (2026-12-31).** One adversarial review of `215e590` and its challenge: go ahead,
  nothing to settle first. The challenge's tally: 1 finding holds, 1 corrected, 0 wrong, 1
  not required, 0 added. Each compared the base `f668c16` with the branch at full precision
  (every node's score bits and evaluated count from both engines, the ranks and tie groups,
  the returned list, the whole result) on inputs of its own: the reviewer 11,594 calls, 0
  differ; the challenger 6,960 calls, 0 differ. Both planted `sum()` for the ordered
  addition and saw it found. Neither ran Linux, the 80,000-sample simulation or the
  integration tests. The follow-ups, none on the path `classify` runs:
  - Corrected: `scorer_engines.comparing` did not look at the answers a run hands
    `score_all`, so an F1b profile given an L0a1 profile's answers was ranked `L0a1 1.0` and
    reported as 0 differing. No call was wrong: the one caller that passes answers,
    `Classifier`, makes them from the same profile a line earlier. Passing the answers to
    both engines would not show it, both being wrong alike. `comparing` now also compares
    the list `score_all` returns with the list the run's engine makes from the profile
    itself, cut to `top_n`, place by place and to the bit (kind `returned`); the case is
    reported as 1 differing on each engine. `tests/test_scorer_engines.py`, slow tests
    included: 63 passed on each scorer engine. The golden set on rcrs through
    `scripts/compare_scorer_engines.py`, on each engine: 129 samples, 823,020 node scores,
    821,944 ranked entries and 821,944 entries of the lists returned, 0 differ.
  - Not required, done: `unweighted()` clearing `_evidence_weights` had no test. With the
    line deleted the fast tier passed, and a twin made from a used scorer gave an F1b
    sample's reference evidence as 0.99320 where one made first gives 0.99222. The
    classifier makes its twin before any sample, so no call depended on it; `comparing`
    makes its twins later. `tests/test_scoring_once.py` now holds it: it fails with the
    line deleted and passes with it.
  - The fast tier on the Mac after both: 6,509 passed, 16 skipped.
  - Holds: the sentence above on the three replacement tests said one of them shows the
    5,068 answers are `_carries_state`'s. That test checks only their number; corrected.

- [ ] **R16** Parity with the 2.0.0 speed targets: the plan _(owner, 2026-12-31, R-255)_  
  **Decision (owner, 2026-12-31, coord ruling R-255):** "2.0.0 must be at parity with targets.
  Add the tasks wer need for that. R14 for example, but also conduct another end-to-end
  profiling review and identify all potential places for speedup. C functios from biopython
  are going to be just as good as rust."  
  Read as: 2.0.0 does not ship outside a target; every speed-up found is listed; and a piece
  that already runs in C (Biopython's aligner, pysam and htslib, numpy) is not ported to
  Rust, since a port gains nothing. There the gain is in doing less. Rust is for Python
  loops and object-making.  
  **The targets** are Haplogrep 3's time on the same machine plus 10%, one core
  (`docs/design/rust-core.md`, "The budget, measured"): 81.2 s for the 2,534 FASTA records and
  33.8 s for the 2,534-sample VCF. The 10% is `GOAL.md`'s working figure, not yet fixed.  
  **The review** (perf-parity, 2026-12-31) is `docs/design/rust-core.md`, "The parity
  profile": every input kind the command reads, by timers with no profiler, at `46aa9ef`
  (R15's branch). It was run on a laptop that other jobs kept busy, so its seconds are the
  laptop's. Each is scaled to the VM by the whole run's ratio there: 123.51 s against 55.93 s
  for the FASTA (2.21) and 89.38 s against 37.03 s for the VCF (2.41). **That is a scaling,
  not a measurement.** The VM's phases have not been timed since R15; the older splits put
  reading at about 2.0 times the laptop's and classifying at about 1.8, so a scaled saving may
  be a tenth too large.  
  **Parity plan** (rcrs, one core, VM seconds; the tasks in the order to do them):

  | Input | Now | Target | Task | Removes (scaled) | After it | Within target |
  |---|---|---|---|---|---|---|
  | VCF, 2,534 samples | 89.38 | 33.8 | R17, cells that say nothing are not visited (done; laptop 41.88 s to 10.83 s; on the VM with R21: 18.95 s, below) | 64 to 68 | 22 to 26 (23 to 26 from the built reader's laptop time) | yes, by 8 to 12 s |
  | | | | R21, the Rust call hands back less (done; laptop 10.55 s to 8.62 s, one run; on the VM with R17: 18.95 s) | 4 to 5 | 17 to 22 | yes |
  | FASTA, 2,534 records | 123.51 | 81.2 | R18, cuts closer together (done; laptop 55.60 s to 42.71 s, one run; on the VM with R19 and R21: 83.02 s, below) | 28 to 30 | 94 to 96 | no |
  | | | | R19, the file parsed once (done: twice where it was three times; laptop 41.66 s to 39.89 s, one run) | 2 to 4 | 90 to 94 | no |
  | | | | R21, the Rust call hands back less (done; laptop 56.42 s to 54.24 s, one run) | 3 to 4 | 86 to 91 | no |
  | | | | R25, the record's plan with less work, in Python (done; laptop 40.25 and 39.35 s to 28.76 and 28.26 s; not yet timed on the VM) | about 23 by the two machines' ratio at `20383b1` (83.02 s to 39.9 s) | about 60 | yes, if the ratio holds |
  | | | | R14, the record's plan in Rust (designed, not built: the fallback; measured again after R18 and R19: 33 to 38) | 25 to 28 | 57 to 66 | yes, by 15 to 24 s |
  | | | | R26, a place for a base at 3107 (done; laptop 28.94, 29.17 and 28.72 s to 28.17, 27.87 and 28.11 s; not yet timed on the VM) | 1 to 3 | | |
  | | | | R20, a profile that says where it differs (designed, held; the variant that is safe measured about 2.0 s on the laptop, not the 4.0 s estimated) | 4 to 5 | | not needed if R25 holds on the VM |
  | One sample (HSD, FASTA) | 1.5 to 1.7 at R9 | 1.6 to 1.75 | none; time it again | | | at R9, by 0.1 s |
  | One deep BAM | 32.2 | none | R24 sets one | | | no target |
  | HSD of many rows | not timed | none | R22 (done; laptop, 2,534 rows: 86.7 to 87.8 s to 12.3 to 12.4 s; VM before it 200.73 s against Haplogrep 3's 23.33 s, not timed after) | | | target 25.7; not known |
  | FASTA fragments | not timed | none | R23 | | | no target |

  **Measured on the VM, 2026-12-31 (lead; `20383b1`, the stack through R19; timing only, no
  simulation; Haplogrep 3 not timed again):**

  | Input | Before (`46aa9ef`, timed again) | `20383b1` | Target | |
  |---|---|---|---|---|
  | VCF, 2,534 samples | 89.56 s | 18.95 s | 33.8 s | met |
  | FASTA, 2,534 records | 123.08 s | 83.02 s | 81.2 s | 1.8 s short |
  | One sample, rcrs17 | | 1.70 s | 1.75 s | met |

  6 pairs of TSVs identical, 2,534 calls each, 0 differ. The rows above this table are the
  estimates made before it, kept as written; the FASTA's "After it" figures were pessimistic
  by about 8 s.
  - **VCF: R17 alone reaches the target.** Its prototype ran the whole command in 9.1 to 10.7
    s here against 37.4 s, the rows the same bytes. Scaled, 22 to 26 s against 33.8 s. With
    reading scaled by its own older ratio (2.5) and the rest by 2.0, 20 to 22 s. The doubt is
    the scaling and what the proof finds, not the size of the gain.
  - **FASTA: the Python and C tasks alone do not safely reach it.** R18, R19, R21 and R20
    together end at 77 to 81 s by the whole run's ratio and 82 to 86 s by the older phase
    ratios, against 81.2 s. With R14 the run ends at 49 to 61 s. So R14 is needed; R20 is then
    margin, and may be left out. If R18's proof finds a profile that changes and it is not
    built, R14 with the rest ends at 78 to 86 s, not safely within: the aligner would then
    need the band R14 leaves out.
  - **One sample** was level with Haplogrep 3 at R9 (1.51 s against 1.46 s for an HSD, 1.66 s
    against 1.59 s for a FASTA record) and has not been timed on the VM since the extension
    module came in. Here a run of one sample takes 0.83 to 0.98 s, of which about 0.8 s is the
    same for every run: the interpreter and imports 0.12 s, the tree 0.12 s, and 0.56 s of
    tables made at the first sample. The margin is 0.1 s, so it is timed again on the VM with
    the others. The owner dropped the cache that would remove the 0.56 s (R2, 2026-12-29).
  - **Reads have no target.** R9 ran no other tool from reads ("no other tool was run on
    BAM"), the design says "BAM has no comparator, so no target can be set for it yet", and
    `GOAL.md` (decision 5) says a tool that cannot read BAM is run by its authors' route and
    both figures reported. The deep BAM's 32.2 s is unchanged by R12 to R15. R24 is the
    pilot that sets a target, then the count.
  - **HSD and fragments** are slow for the same reasons FASTA was (R22, R23). No other tool
    was timed on them, so they are listed with what they would save and are not on the path
    to a target.

  **Done when:** the VM, one core, R15's commands, three runs each: the VCF and the FASTA
  each at or under its target, one sample timed again beside Haplogrep 3, rows compared with
  the base, and the simulation's hash unchanged. The table above is redrawn after each task
  from that run, as "The order of work" asks.  
  **Measured and rejected** (laptop; not tasks):
  - `gc.freeze()` once the tree's tables are made: FASTA 58.3 s against 57.5 s and 59.3 s
    without it, VCF 38.0 s against 37.0 s. Nothing beyond the runs' own spread.
  - `gc.disable()`, as a probe only: FASTA 57.5 s to 53.6 s, VCF 37.0 s to 33.4 s. Not
    proposed: nothing then bounds a long run's memory, and R17 and R21 remove most of what
    sets the collector off.
  - A piece trimmed to where it differs, a margin kept each side, before Biopython: its
    17.28 s to 8.90 s (margin 25) and 13.02 s (margin 200), 0 of 3,493 alignments differ.
    Half of R18's gain, and unproved where a gap could move in a repeat at the margin.
  - VCF, FORMAT DP and AD asked only where a record has them: the two absent keys are 6.7 s
    of reading's 28.4 s. And a `0` cell's bookkeeping done without pysam, each cell still
    visited: reading 28.4 s to 14.3 s. R17 leaves 1.0 to 2.0 s, so neither is built apart.
  - VCF in one pass with each cell still visited: reading 11.5 s, peak 3,389 MB.
  - A Rust or cyvcf2 VCF reader: after R17 htslib's parse is 0.07 s a pass and splitting the
    text 0.16 to 0.22 s, so at most 2 s to gain, for a second parser whose refusals would
    have to match htslib's.
  - The tree's tables cached between runs: 0.56 s a run. R2, dropped by the owner.
  - Imports made lazy: `import evehap.cli` is 0.08 to 0.11 s in all (`-X importtime`: pysam
    0.024 s, `evehap.downloads` 0.014 s).
  - BAM, htslib's own read filter in place of the Python test for each read: 1.18 s to
    1.16 s on 165,690 reads. The count's time is inside pysam, a base at a time (R24).
  - Writing the TSV and the JSON: 0.13 s for 2,534 rows.
  - A tree of its own: rsrs 54.1 s and 36.0 s, mitoLeaf 56.7 s and 37.3 s, rcrs 57.5 s and
    37.0 s (FASTA, VCF). The tree does not move the picture.
  - The scoring loop inside the Rust call, 0.52 to 0.57 ms a sample: scoring a child from
    its parent's sums would add the weights in another order, and no score would keep its
    bits.

- [x] **R17** VCF: a cell that says only "reference" is not visited _(lead, from R16's profile, 2026-12-31)_  
  The largest gap: 89.38 s against 33.8 s. Reading is 28.4 s of the run's 37.0 s here (timers
  round `VCFAdapter._read_records`), and this path has had no speed work since R8.  
  **Measured.** pysam reads the file, once for every 64 samples, 40 times in all; the bare
  passes cost 2.7 s. The rest is Python run for each of the 9,862,328 record-by-sample cells:
  a sample proxy, three `get` calls (DP, GT, AD; the two the file does not have cost 6.7 s),
  and about 17 Python calls a cell (cProfile on 150 samples: 583,800 cells), ending in a set
  and a dictionary updated for every ALT the sample does not carry. 96,328 cells (1.0%, 38 a
  sample) are anything but `0`. Every record's FORMAT is `GT` alone.  
  **What it changes,** in Python, with pysam still the only parser:
  1. For a record whose FORMAT is `GT` alone, whose REF is bases, in a file that is not a
     gVCF and a run with no callable BED, the samples' cells are taken once from the record's
     own text (`str(record)`, htslib's writing of it, split on tabs: pysam gives no array of
     genotypes). A cell that is the plain reference call is not visited. Any other cell goes
     through `_read_state` as today, and so does every cell of any other record.
  2. What a visit to a reference cell did is worked out at the end, once a sample: the count
     of called records, and for each ALT the sample calls, whether another record refuses it
     (A23's rule, `_Alts.disputed`), from an index of the records that carry each ALT.
  3. The records are then read in far fewer passes. `SAMPLES_PER_PASS` (64, B3's bound on
     memory) rises: at 512 the peak is below today's.

  **The prototype** (not in the repository; the whole command, one run each, laptop):

  | Reader | Samples a pass | `_read_records` | Whole | Peak memory |
  |---|---|---|---|---|
  | Today's | 64 | 28.37 s | 37.40 s | 279 MB |
  | Reference cells not visited | 64 | 9.61 s | 17.86 s | 221 MB |
  | | 512 | 1.95 s | 10.70 s | 239 MB |
  | | 1,024 | 1.48 s | 10.17 s | 271 MB |
  | | all | 1.03 s | 9.09 s | 341 MB |

  Each run's TSV is the same bytes as the base's, 2,534 rows, and the JSON of the one-pass
  run is equal on its 42 fields but `provenance`: 2,534 calls, 0 differ; 150 samples on rsrs
  and on mitoLeaf, 0 differ. That is a prototype's check, not the proof.  
  **Expected:** 26.7 to 28.3 s less here; scaled, 64 to 68 s on the VM, the run at 22 to 26 s.  
  **Why Python and not Rust.** What is left of reading is htslib's parse and one split a
  record. A Rust reader could remove at most that 1 to 2 s.  
  **Risk to calls.** The end-of-sample bookkeeping replaces 9.8 million small steps with a
  rule, and A23's disputed ALT is where a wrong rule moves a call: this file's overlapping
  records at 16183 and 16189 are the case. Also at risk: the count of called records in the
  row, a sample that fails part way, the switch to a gVCF part way through a file
  (`_note_earlier`), and `--workers`, whose batches are read by the same code.  
  **Proof.** The reader it replaces stays behind a switch, as R13's does
  (`EVEHAP_VCF=reference`), and every attribute of every profile is compared in one process.
  Generated VCFs, counted by the code path reached: cells `0`, `1`, `.`, `0/0`, `0|0`, `0/1`,
  `./1`; a multi-allelic record and the same split; the disputed ALT (called by one record,
  refused by another, and neither); an insertion disputed; FORMAT with DP or AD; a filtered
  record with and without `--include-filtered`; a gVCF from its first record and from a
  later one; a BED; a record htslib refuses; a sample named twice. Then base against branch
  row by row on every field but provenance: the 2,534 samples on rcrs, rsrs and rcrs17 and
  the fixtures, "N calls, 0 differ"; `--workers` 1, 4 and 20 the same bytes; the simulation's
  `calls.tsv.gz` at sha256 `4e5e58c9...`, 80,000 calls, 0 differ.  
  **Depends on:** nothing. It is first.  
  _Done (vcf-cells, 2026-12-31):_ built as written, in Python, pysam still the only parser.
  `evehap/adapters/vcf_cells.py` takes a record's cells from its text and keeps what the
  visits not made would have done; `VCFAdapter._read_records` visits the rest.
  `SAMPLES_PER_PASS` is 512. The reader it replaces is behind `EVEHAP_VCF=reference`
  (`evehap/adapters/vcf_switch.py`), `evehap/adapters/vcf_engines.py` compares the two on
  everything a pass leaves for a sample, `scripts/compare_vcf_engines.py` runs that on any
  file, and CI's second run of the fast tier sets the switch.
  - **What is not visited:** a cell whose text is `0`, in a record whose FORMAT is `GT` alone
    and whose REF is bases, in a file that is not (yet) a gVCF, in a run with no BED. `0/0`,
    `0|0`, `.` and every other cell are visited as before; so is every cell of a record with
    DP, AD, GQ or a caller's fraction, so no depth or threshold reads a cell that was skipped.
    A VCF made from low-depth reads carries DP or AD and is read cell by cell as before; it is
    still always weighted (A35), with or without those fields: a hand-made one of 3 samples
    at depth 1 to 3, and the same calls with `GT` alone, 6 calls against the base, 0 differ.
  - **Profiles, fast reader against the one it replaces** (every attribute, the count of
    called records, the calls kept by position, the ALTs disputed; one process, laptop): the
    2,534 samples of the 1000 Genomes phase 3 chrMT VCF on rcrs, rsrs, rcrs17 and mitoLeaf,
    with and without `--include-filtered`: 8 runs, 20,272 profiles, 0 differ, and their
    20,272 calls, 0 differ. Every record of that file has a FILTER that is not PASS: without
    `--include-filtered` all 2,534 are no-calls in both readers, so the weight of the proof is
    on the four runs with it. 44 hand-made VCFs (`tests/vcf_cell_cases.py`), 716 samples and
    one file refused: 0 differ; they reach every line of the fast reader but three, which
    two faults put into eveHap by the tests reach (an ALT that cannot be keyed, a sample that
    fails part way).
  - **Calls, base `46aa9ef` against this branch** (the CLI's TSV by `cmp` and its JSON row by
    row on its 42 fields but provenance): the 2,534 samples on the four trees with and
    without `--include-filtered`, 20,272 calls, 0 differ; a 150-sample VCF the same way, 1,200
    calls, 0 differ; the golden FASTA on the four trees, 516 calls, 0 differ; the two BAM
    fixtures and the HSD fixture, 6 calls, 0 differ. `--workers 2` gives the bytes of one
    worker (TSV and JSON, 2,534 rows). The repository has no VCF fixture: the tests write
    theirs.
  - **Time** (laptop, other jobs running, load 16 to 23; `/usr/bin/time -l` round the whole
    command, rcrs, `--include-filtered`, TSV and JSON, base and branch in turn, median of 3):
    41.88 s (40.22 to 42.85) to 10.83 s (10.76 to 10.97). **Peak memory** 309 MB (305 to 312)
    to 242 MB (241 to 242). The reference reader on this branch, at 512 samples a pass, once:
    52.6 s and 933 MB; it is for the proof, and holds every ALT of every record for every
    sample of a pass. **Not yet timed on the VM.** By the whole run's ratio there the run
    would be 23 to 26 s against the target's 33.8 s; that is a scaling.
  - **`--workers`.** A unit is a pass, so it is 512 samples too, and a VCF of 512 samples or
    fewer is read by one process (the help, `docs/cli.md` and the skill say 512). Keeping a
    unit at 64 beside a pass of 512 broke R3's rule that a file failing in a later batch gives
    the rows of one worker (`tests/test_workers.py`), so it was not done. Its tests now make a
    VCF of 1,046 samples and take 60 s of the fast tier here, not 25 s.
  - **A test changed because it was wrong for the new reader:**
    `tests/test_adapters/test_vcf_once_a_record.py` counted the genotypes read at 11, four of
    them the `0` of a record; the fast reader reads 7, the reference reader 11 as before.
  - **Not proved:** nothing on the VM (the timing, `--workers` 4 and 20, and the simulation's
    `calls.tsv.gz` at sha256 `4e5e58c9...`; the simulation's VCFs are single-sample); no
    real gVCF, real multi-sample VCF with FORMAT fields, or BCF beyond the hand-made ones;
    Linux and Python 3.11 to 3.14 (run here on macOS, Python 3.15).
  - **Left for the R16 end verification** (owner, R-262, 2026-12-31: a speed task hands back
    on a quick proof, and one big verification closes R16). Run here before that ruling, and
    more than it asks: everything above. Not run: the timing on the VM, one core, three
    repeats; `--workers` 4 and 20 against the bytes of one worker (2 was run); the truth
    simulation on base and branch, 80,000 calls, by its sha256; the fast tier on Linux and on
    Python 3.11 to 3.14; a real gVCF, a real multi-sample VCF with FORMAT fields and a real
    BCF through `scripts/compare_vcf_engines.py`. The job written for the VM
    (base `46aa9ef` against `0c4e127`) was not run and is not in the repository.

- [x] **R18** FASTA: cut a record's alignment closer together _(lead, from R16's profile, 2026-12-31)_  
  Biopython is 17.3 s of the 43.1 s of reading here, in 3,493 pieces of the 1,832 records that
  are aligned. It is C and stays (R-255). The pieces are large because the cuts are at least
  `SPLIT_SPACING` = 1,000 record bases apart (`evehap/adapters/fasta_alignment.py`): a piece's
  median is 1,063 reference bases, a table of 1.13 million cells, 4.54 thousand million cells
  in all at 263 million a second. 1,979 of the pieces hold one deleted base, and 1,253 hold
  no gap at all: they have 8 or more mismatches in their 1,000 bases, one more than R6 lets
  pass without the aligner.  
  **What it changes.** `SPLIT_SPACING` falls, to 250 or 500 by the proof's choice. The rule
  for where a cut may lie is not touched: the middle of `CUT_RUN` = 121 anchors in a row on
  one diagonal (F1). A shorter piece is a smaller table, and more pieces fall under R6.  
  **Measured** (each record's profile made by the reader in one process, laptop, timers; a
  digest of every attribute of each profile, as `fasta_engines.describe` gives them):

  | `SPLIT_SPACING` | Reading | Pieces to Biopython | Biopython | Profiles that differ |
  |---|---|---|---|---|
  | 1,000 (today) | 41.52 s | 3,493 | 17.28 s | |
  | 500 | 28.86 s | 2,813 | 4.20 s | 0 of 2,534 |
  | 250 | 28.02 s | 2,722 | 1.84 s | 0 of 2,534 |
  | 150 | 30.15 s | 2,677 | 1.28 s | 0 of 2,534 |

  **Expected:** 12.7 to 13.5 s less here; scaled, 28 to 30 s on the VM.  
  **Python, and the C aligner does less.** No Rust: the time is in Biopython's table.  
  **Risk to calls: real.** F1 says of its own rule that "a cut is not proved to lie on an
  optimal alignment of the whole"; it was held by trial. The same rule used four times as
  often has four times the chances. The 2,534 records hold no insertion and no rotation, so
  0 of 2,534 is not the proof.  
  **Proof.** F1's trials again at the new spacing: the windows with two events within 25
  bases of a cut, the 3,000 others and the 300 with 1.5 to 5 kb duplications, each piecewise
  alignment against the whole one. Whole profiles, old spacing against new, on the golden
  set, the 2,534 records on three trees and the generated records
  (`scripts/compare_fasta_engines.py`). Base against branch row by row, "N calls, 0 differ",
  and the simulation's hash `4e5e58c9...`. If a profile differs, it is listed and the owner
  decides: the change then moves calls and is not a speed task.  
  **Depends on:** nothing. R14 follows it.
  - _Done (`fasta-cuts`, 2026-12-31):_ `SPLIT_SPACING` is 500. Both 500 and 250 passed
    every trial and every profile comparison below; 500 is taken because it has nearly all
    of the gain (reading alone, one process: 70.4 s to 57.6 s at 500, 70.5 s to 56.8 s at
    250) with half the cuts, so half the places where F1's rule is relied on. The rule for
    where a cut may lie is untouched.
  - **The proof found B22.** At first 23 of 672 generated records read otherwise at 500 than
    at 1,000, all of them records with a sharp s: a letter whose upper case is two letters
    put every later cut a base off, at any spacing. The work stopped there; B22 fixed that
    reading (lead's decision), and this task was then finished on top of it.
  - **F1's trials at the new spacing,** each piecewise alignment against the whole one, at
    500 and at 250 alike (run before B22, which changed nothing in `cuts` but how a record
    is upper-cased; none of these windows holds a letter outside ASCII):

    | Trials | 500 | 250 |
    |---|---|---|
    | Two events within 25 bases of the first cut, seed 20261209, 300 windows | 0 differ | 0 differ |
    | The same, seed 99, 3,000 windows | 0 differ | 0 differ |
    | New: two events beside any of the window's cuts (five of them at 500, two at 1,000), seed 7, 3,000 windows | 0 differ | 0 differ |
    | The 8 duplications beside a cut, whole profiles | 0 differ | 0 differ |
    | 1.5 to 5 kb duplications and dense blocks, seed 1, 300 windows of 12 kb | 0 differ | 0 differ |

    The tests hold them at 500 (`tests/test_adapters/test_fasta_alignment_cost.py`): the
    two seeded sets as before, the new set (300 windows in the fast tier, 3,000 marked
    slow), the first 60 large duplications (slow), and the number of cuts of a genome one
    base short (32 where there were 15; seen failing at 1,000).
  - **Whole profiles, 1,000 against 500,** in one process, every attribute
    (`fasta_engines.describe`), on rcrs: the 2,534 sequences 2,534 equal; the golden set
    129 equal; the generated records (12 of each of 56 kinds, the sharp-s kinds among them)
    660 equal and 12 refused alike; 0 differ. Pieces handed to the aligner: 3,493 to 2,813
    on the 2,534.
  - **Quick proof (R-262), laptop.** Base `13e906f` against this branch, TSV by `cmp` and
    JSON on 42 fields but provenance: the 2,534 sequences on rcrs and the golden FASTA on
    rcrs, rsrs and rcrs17: 2,921 calls, 0 differ. One run each, the 2,534 sequences:
    55.60 s to 42.71 s; peak memory 226 MB to 212 MB. The alignment's tests and B22's, the
    slow ones included: 1,235 passed, 3 skipped. The fast tier once, 2 workers: 6,977
    passed, 16 skipped; the alignment's and the readers' test files with
    `EVEHAP_FASTA=reference`: 81 passed, 2 skipped.
  - **Left for the R16 end verification:** the timing on the VM; the simulation and its
    hash; whole profiles on rsrs and mitoLeaf for the 2,534; the generated records' slow
    kinds at both spacings; Linux and Python 3.11 to 3.14.

- [x] **R19** FASTA: read the file once, not three times _(lead, from R16's profile, 2026-12-31)_  
  `fasta_reading._records` runs three times over a file: `file_notes` for the records'
  lengths, `extract_profiles` for their ids, then the reading. Timers: 2.67 s for the three
  passes of the 2,534 records, 0.89 s each (`_undecoded` runs six times a record). One pass
  before the reading that takes ids and lengths together saves 0.9 s; a pass that reads the
  headers and counts bases without building or checking a sequence saves up to 1.7 s. Scaled:
  2 to 4 s on the VM. Python. Do not hold the file's records in memory to save the pass: B3
  bounds memory by one record.  
  **Risk:** which refusal a broken file gets first, and its text (a bad gzip, a byte that is
  not UTF-8, too many records, an id on two headers). **Proof:** the refusal tests as they
  are, the generated records, and base against branch row by row with stderr compared.  
  **Depends on:** nothing.
  - _Done (`fasta-once`, 2026-12-31):_ the file is gone through twice, not three times,
    and the first pass builds nothing. `fasta_reading.scan` gives each record's id and
    length from the headers and a count of each line's characters that are not white
    space: no sequence is joined and no byte is looked at for being text.
    `FASTAAdapter._scanned` keeps it for the last file scanned (as long as its inode, size
    and time are what they were), so `file_notes` and `extract_profiles` share one scan;
    the reading pass is as it was. Memory is still bounded by one record (B3): what is kept
    is the ids and lengths, which `extract_profiles` and `file_notes` each held before.
    Not done: reading the file exactly once. The ids of every record are needed before the
    first is read (an id on two headers fails both, a `--sample-id` that is not in the file
    fails before any row), so one pass would have to hold the records or change which
    refusal comes first.
  - **The refusals.** `scan` and `_records` go through the same opening, the same gzip
    refusals and the same count of records (`fasta_reading._each`; the error-site
    inventory names it where it named `_records`). Tests first
    (`tests/test_adapters/test_fasta_passes.py`; the two that count the passes failed at
    3): on 18 odd files plain and gzipped (no header, lines before the first header, an
    indented header, a byte that is not text in a sequence and in an id, a byte order mark,
    blanks inside lines, a record too long to hold, a header longer than a chunk) the scan's
    ids and lengths are `_records`'s; 4 kinds of damaged gzip and a file of too many records
    are refused in the same words.
  - **Quick proof (R-262), laptop.** The command on 42 odd and broken files, base `6600baa`
    against this branch, with no option, `-q`, `--sample-id a`, `--sample-id nobody` and
    `--format fasta`: 210 runs, exit code, stdout, stderr and table compared, 0 differ.
    TSV by `cmp` and JSON on 42 fields but provenance: the 2,534 sequences on rcrs and the
    golden FASTA on rcrs, rsrs and rcrs17: 2,921 calls, 0 differ. One run each, the 2,534
    sequences: 41.66 s to 39.89 s. Peak memory 216 MB and 257 MB in these two runs. One
    run does not tell these apart: the same code gave 269 MB and 228 MB as R21's base in
    its two runs, and 230 MB and 274 MB as R21's branch and B22's base. It is to be
    measured at the end. On the 2,534 sequences, in one process, a full pass takes 0.84 s
    and the scan 0.03 s, with the same ids and lengths. The fast tier once, 2 workers:
    7,029 passed, 16 skipped; the reading and reader test files with
    `EVEHAP_FASTA=reference`: 137 passed.
  - **Left for the R16 end verification:** the timing and the peak memory on the VM,
    medians of three; the simulation and its hash; Linux and Python 3.11 to 3.14.

- [x] **R25** FASTA: the record's plan with less work, in Python _(lead, 2026-12-31, from the review and challenge of R14's design)_  
  The plan R14 would move to Rust (the strand, the start, the chain, the cuts) is made by
  the `fast` reader in six passes over a record's 16,550 stretches or 16,000 anchors: 19.1 s
  of the laptop's 40.0 s run (`docs/design/rust-core.md`, "R14: the record's plan in Rust").
  Three facts let Python make the same plan with fewer passes. The anchor is 20 bases.
  - **(a) The turned strand.** No 20-base stretch of the rCRS has its reverse complement
    among the rCRS's stretches, and each window of a record pairs with exactly one window
    of the turned record, so the anchors as given and turned never sum to more than the
    windows. If at least half of a record's windows are anchors as given, the turned strand
    can at best tie, and a tie reads as given: the turned scan is skipped.
  - **(b) The chain's anchors.** All 16,569 stretches are unique on the circle, so the
    chain's anchors are the placement's anchors less those that run over the reference's
    end: `_lone_anchors` is a repeat of the scan, except for a genome that was cut.
  - **(c) The cuts.** The chain rises strictly in the record and in the reference, so 121
    anchors in a row on one diagonal is the anchor 60 before and the anchor 60 after being
    60 bases away on both: two comparisons for 121 set lookups, and no set of 16,000 tuples.

  **Conditions (lead), all required:**
  1. No module state keyed on an object's identity: the anchors are passed from `place` to
     `cuts`. A cut genome's anchors are not its uncut ones (the prototype's fault at starts
     8285 to 8295).
  2. The `reference` reader is untouched, and the new `fast` is held to it.
  3. Two tests on the bundled rCRS pin the facts; if either fails for the reference in use,
     the general path runs. The full turned scan stays below the half bound; the general
     chain stays for direct calls to `cuts` and `align`.
  4. Plans, old `fast` against new, from two checkouts, field by field: the 2,534, the
     golden 129, the generated records, random edge records, every genome start from 8280
     to 8300, all 16,569 rotations of the rCRS, records at exactly half anchors and one
     under and over on each strand, a forward piece joined to a turned one, a genome
     written twice, B22's letters.
  5. Whole profiles, new `fast` against `reference`, on the same sets.
  6. Each planted fault caught by a test in the repository or explained as equivalent: the
     guard removed (a cut genome's anchors reused), the bound a quarter, copies not looked
     for, last seen wins, a tie turns the strand, the chain not strict, copies slack 49,
     indel slack `<`, threshold `>=`.
  7. `_FAST_CODE` in `evehap/adapters/fasta_engines.py` counts the new code.
  8. The quick verification of R-262 otherwise.

  **Depends on:** R19. R14 is the fallback.  
  _Done (`fasta-less`, 2026-12-31):_ the `fast` reader makes the same plan with fewer passes
  (`docs/design/rust-core.md`, "R25: the same plan with less work, in Python"). No call, no
  field, no plan and no profile changes, on the sets below. The 2,534 records on a busy
  laptop, one process, two alternated runs each: 40.25 and 39.35 s before, 28.76 and 28.26 s
  after.
  - **What changed.** `fasta_placement.placed` returns the placement and the anchors found;
    `_strand` does not look at the turned strand where half the windows are anchors as
    given; `_agreeing_by_start` counts by the difference of indices;
    `fasta_alignment._placed_anchors` makes the chain's anchors from the placement's;
    `_cuts_by_ends` finds a run by its two ends. `place`, `cuts`, `align` and
    `anchor_chain` keep their behaviour for callers that pass no anchors.
    `stretches_sound` decides for the reference in use.
  - **The conditions.** (1) The anchors are an argument from `_profile` to
    `_needs_alignment` and `align`; there is no module state. A cut genome gets none, twice
    over: `placed` returns none, and `_cut_genome_profile` passes none. (2) `git diff` of
    the reference reader's functions (`_anchors` in both modules, `_longest_chain`, the
    reference branch of `_agreeing`, the lookup of `cuts`, now `_cuts_by_lookup`) is empty
    but for the move of the lookup loop into its own function; `placed` and `_strand` are
    shared and give the reference reader no shortcut (`sound` is False for it). The
    reference reader at `0d11927` against the reference reader here, plan and profile, on
    every set of the table below but the 16,569 starts and the plan-only records: 5,616
    records, 0 differ. (3) Three
    tests pin the facts on the bundled rCRS; two made-up references that break one fact
    each get no anchors handed on. (7) `_FAST_CODE` holds `placed`, `_strand`,
    `_agreeing_by_start`, `_placed_anchors` and `_cuts_by_ends`; the generated records reach
    every line.
  - **Plans and whole profiles, two checkouts** (`0d11927` and this branch; the plan taken
    from inside a real reading: each placement, and each list of cuts with the texts cut).
    Old `fast` against new `fast`, and the untouched `reference` against new `fast`, plan
    and every attribute of the profile or the refusal:

    | Set | Records | Differ, old fast | Differ, reference |
    |---|---|---|---|
    | The 2,534 1000 Genomes sequences (all, not a sample) | 2,534 | 0 | 0 |
    | The golden FASTA | 129 | 0 | 0 |
    | Generated records, 12 of each of 56 kinds (B22's letters among them; 12 refused) | 672 | 0 | 0 |
    | The rCRS written from each start, 8280 to 8300 | 21 | 0 | 0 |
    | The rCRS written from every start | 16,569 | 0 | 0 |
    | 20 of the 2,534 (every 127th) written from 8285, 8290, 9000, 2 and 16569, and turned | 120 | 0 | 0 |
    | Records aimed at the rules' edges, as given and forced: halves on each strand (29 to 8,000 bases; a base under, at and over; five joints; either order; turned), genomes written twice and three times, tandem duplications of 9 to 1,200, the middle masked, 50 and 51 bases short or deleted, 99 to 102 substitutions, B22's letters and others strewn in | 1,840 | 0 | 0 |
    | Random edge records (the reviewer's generator, seed 1) | 300 | 0 | 0 |
    | The same generator, seeds 2, 3 and 4: the plan only, no piece aligned | 6,000 | 0 | 0 |

    22,185 plans and profiles and 6,000 more plans, each compared twice, 0 differ.
  - **Planted faults** (32, each run against six test files, 960 tests). Caught, with a
    test that catches it in `tests/test_adapters/test_fasta_plan.py`:

    | Fault | Caught by |
    |---|---|
    | The guard removed: a cut genome's anchors handed on | `test_a_cut_genome_hands_no_anchors_on` only; no reading fails, because `_cut_genome_profile` passes none either |
    | The bound a quarter | `test_a_record_with_a_third_of_its_anchors_as_given_is_turned`, and 24 more |
    | The bound one window under half | `test_a_record_one_window_under_half_as_given_may_be_the_turned_strand_s` (the 500-base reference) |
    | Copies not looked for | `test_a_duplication_of_one_stretch_leaves_neither_copy_in_the_chain`, and 10 more |
    | Last seen wins | `test_of_two_starts_as_common_the_one_seen_first_wins_when_it_is_the_later_in_value`, and 9 more |
    | A tie turns the strand | `test_as_many_anchors_on_each_strand_reads_as_given` |
    | Chain not strict, in the search, in `_chain`, in `_placed_anchors` | `test_a_stretch_twice_a_genome_apart_is_one_anchor_of_the_chain`, `test_anchors_that_stay_at_one_reference_index_do_not_rise`, `test_two_anchors_at_one_reference_index_are_not_taken_as_rising` |
    | Copies slack 49; two copies, not three | `test_a_copy_is_a_genome_s_copy_within_the_slack` |
    | Indel slack `<`; starts not brought onto the circle | `test_anchors_whose_starts_are_the_slack_apart_agree`, `test_a_start_is_counted_round_the_circle` and others |
    | Threshold `>=` | `test_a_record_of_the_reference_s_length_is_aligned_past_a_hundred_differences` |
    | Any reference taken as sound; either fact not checked | `test_a_reference_that_is_not_sound_gets_no_shortcut`, `test_another_reference_may_not_be_sound` |
    | The reference's end a base off (three ways), or not looked at | `test_a_stretch_over_the_reference_s_end_is_no_anchor_of_the_chain` and others |
    | The rotation ignored, or not handed to the alignment | `test_the_chain_against_a_rotated_reference_is_the_reference_reader_s`; readings across the origin |
    | A run by one end only; 59 a side; the spacing a base off either way; the end's spacing `<=`; the last place a base off | `test_a_run_found_by_its_ends_is_the_run_found_anchor_by_anchor`, `test_a_cut_needs_sixty_anchors_on_each_side` and others |

    **Two are not caught, and are equivalent.** The bound strict (`>` for `>=`): at exactly
    half the turned strand is looked at and can at best tie, which reads as given. The
    `MIN_ANCHORS` condition dropped from the bound: a record with fewer than 10 anchors
    that are half its windows has at most 18 windows, so 37 bases, fewer than
    `MIN_CHECKED_BASES` (50), and is read as given without being judged. The condition is
    kept: it stops holding if those constants change.
  - **Found on the way.** The first three survivors were real gaps in the tests, not in
    the code, and have tests now (two anchors at one reference index next to each other;
    the bound's exact place). One expectation I wrote by hand was wrong (a start 50 before
    the common one agrees, as one 50 after does) and was corrected before the change was
    judged by it. The prototype's fault cannot be planted in a reading here: there is no
    cache to go stale.
  - **Quick proof (R-262), laptop.** The command, base `0d11927` against this branch, TSV
    and JSON, every field but provenance: the 2,534 on rcrs, and the golden FASTA on rcrs,
    rsrs and rcrs17: 2,921 calls, 0 differ; the four TSVs byte for byte. Fast tier once:
    7,621 passed, 16 skipped. Eight FASTA test files with `EVEHAP_FASTA=reference`: 439
    passed, 2 skipped. `ruff`, `black`: clean; `mypy`: the 4 errors every base has. The 210
    broken-file runs of R19 were not run again: no refusal, message or file reading is
    touched.
  - **Peak memory, not explained.** Four runs each of the 2,534: 216, 216, 229 and 219 MB
    before; 268, 238, 215 and 263 MB after. R19 saw 257 MB once on what is the base here.
    The anchors kept for a record are about 2 MB. To be settled on the VM.
  - **Left for the R16 end verification:** the simulation (80,000 samples) and its hash; the
    whole suite with the slow tests (the new file's slow test, 171 starts, was run here:
    passed); the validation sets; the timing and peak memory on the VM; fragments and
    other references than the rCRS were not timed; a review of this change in a fresh
    context.

- [x] **R20** A complete sequence's profile is read where it differs (**built as the derived variant: nothing is kept on the profile**) _(lead, from R16's profile and R15's "Left", 2026-12-31)_  
  `classify` reads all 16,569 observations of a complete sequence to find the 40 that
  differ: `profile_facts` 3.00 s and `state_answers` 1.24 s of the 13.5 s of classifying the
  2,534 records (1.18 and 0.49 ms a sample, timers). A VCF sample's profile holds only what
  differs, and the same two steps cost it 0.03 s and 0.09 s. R13's reader already knows
  which observations are the reference's own shared ones. If the profile kept the positions
  that are not, both steps would read those alone: about 4.0 s less here, scaled 7 to 9 s on
  the VM. An estimate from the VCF's figures, not a prototype.  
  **Python, and a design first.** It changes what an `AlleleProfile` is for every reader of
  one: who keeps the list true when an observation is added, dropped or copied
  (`copy_with`, `exclude_hotspots`, `read_in_tree_notation`), and what a profile from a BAM,
  which shares nothing, says. R15 tried keeping answers on each observation and left it (5.3
  MB a sample from a BAM); this keeps one set on the profile. Rust cannot help: the cost is
  16,569 Python objects, and reading them from Rust is a call for each.  
  **Risk to calls:** a list that goes stale is a variant not scored. **Proof:** the facts and
  the answers of the new path against the full passes on every profile of the proof sets
  (R15's 11,131 calls and their seven sets), then row by row and the simulation's hash.  
  **Depends on:** R22 gains from it too. Not needed for a target if R14 is built (R16).  
  **Held (lead, 2027-01-01 UTC), after the design, its review and the review's challenge
  (tally 2 hold, 2 corrected, 0 wrong).** Only the part that stands alone is built, as R26.
  What the design measured, on the laptop, the 2,534 records:
  - **As written here, a list kept on the profile:** 4.2 s off the command (40.99 s to
    36.71 s). **Rejected:** 5 of 6 faults planted in the list's upkeep passed every check
    (rows, facts and answers), and `profile.observations` is a plain dictionary a caller
    may write to without the list knowing.
  - **A derived variant, nothing stored:** the differing positions worked out again for
    each profile as it is scored, by comparing each observation with the shared one by
    identity. About 2.0 s (2.0 to 2.6 s round by round; 40.99 s to 39.00 s by medians). It
    cannot go stale.
  - **If it is ever built:** start from `StateTable.assumed` and `assumed_shows`, with no
    cache on the scorer; a test that they equal the full pass over the shared dictionary;
    the rCRS with one N at 16223 as the smallest test of an absent position; the tests
    unset `EVEHAP_FASTA`.
  _Decided (owner, 2027-01-01):_ "lets do r20". Built as the derived variant above, with
  the review's and the challenge's corrections.  
  _Done (`differs-only`, 2027-01-01):_ a profile that is mostly its reader's shared
  observations of the rCRS (a complete FASTA record of the fast reader, and since R22 an
  HSD row of most of the range) has its facts and its answers read from the positions
  where it is not. No call, field, score or message changes on the sets below.
  - **What was built.** `evehap/core/shared_observations.py`: `differences(profile)` gives
    `own`, the positions whose observation is not the shared object at that key (compared
    by identity, `is`, in the profile's order), and `absent`, the shared positions the
    profile has no observation for; or None, and the profile is read in full as before.
    It is worked out from the dictionary each time `profile_facts` reads a profile. The
    facts carry it (`ProfileFacts.apart`) and `Classifier` hands it to
    `KulczynskiScorer.sample_answers`, so the facts and the answers come from one reading
    of one dictionary (`apart_of` refuses the facts of another profile and gives None if
    the profile has been given another dictionary since; `state_answers` itself uses the
    positions only if they were found in the dictionary the profile has now). `state_answers` then starts
    from copies of `StateTable.assumed` and `assumed_shows` and writes `absent` (no
    answer) and `own` (read as before); insertion states are read as before.
  - **Nothing is kept.** No attribute on `AlleleProfile`, nothing on the scorer or the
    classifier, no cache, no `id()` key. The one thing held is each reader's shared
    dictionary itself, by source format (`register`, called where `fasta_profile._shared`
    and `hsd._reference_observations` make it: two lines in each reader). `register`
    refuses anything but the rCRS read plainly: its own base at every position that has
    one, no depth, no second allele. So a shared observation is no variant, no mixed
    site and has no depth, by a check and not by trust.
  - **When the short answers are taken.** Only with `StateTable.rcrs_read`, a new field
    worked out once with the table: the scorer's reference is the rCRS and no base or
    deletion state is at a position where the rCRS has no base (3107). A tree given by
    the user that has a state at 3107, a scorer with no reference or another one, and a
    profile read as the reference where it lists nothing (`uses_reference`) take the
    full pass. `assumed` holds no True on any bundled tree or the mitoLeaf fixture (no
    informative state is the rCRS's own base; the design said some were).
  - **Read in full, unchanged:** a format with nothing registered (BAM, VCF, microarray);
    a profile holding under half the shared dictionary (a fragment, an HSD row of the
    control region or with no range), before any walk; a profile that shares under half
    of what it holds (the `reference` FASTA reader's, one made by hand), after the walk.
  - **Rejected, and why.** The list kept on the profile (R20 as first written): 4.2 s in
    the design's prototype, but five of six faults planted in its upkeep passed every
    check, rows, facts and answers, and `profile.observations` is a plain dictionary a
    caller may write to. A cache of the shared answers on the scorer (the design): the
    table already holds them, and a read-only view kept there broke pickling (review). A
    one-entry cache to hand the walk from the facts to the answers (the prototype): the
    facts carry it instead.
  - **Two tests' doubles changed, no expectation:** the counting doubles of
    `KulczynskiScorer.state_answers` in `test_state_answers.py` and `test_scoring_once.py`
    took one argument; they now pass on the second. `register`'s refusal is a new error
    site, inventoried as an invariant (`tests/test_error_sites.py`).
  - **Facts and answers, inside the real command.** Every short reading compared with the
    full one for the same profile, and `own` and `absent` with a plain loop
    (`/tmp/r20-build/verify.py`, `matrix.sh`), on rcrs, rsrs, rcrs17 and mitoLeaf (the
    pinned tree):

    | Input | Readings, four trees | Read short | Facts differ | Answers differ |
    |---|---|---|---|---|
    | The 2,534 FASTA records | 10,136 | 10,136 | 0 | 0 |
    | The 2,534 as HSD rows (`kg2534.hsd`) | 10,136 | 10,136 | 0 | 0 |
    | Golden FASTA, 129 | 516 | 516 | 0 | 0 |
    | Generated records, 672 (12 refused) | 2,652 | 2,132 | 0 | 0 |
    | Fragments: control region, HVS-I, 1001-6000, 100 each | 1,200 | 0 | | |
    | HSD fixture, 4 rows | 16 | 12 | 0 | 0 |
    | All | 24,656 | **22,932 facts, 22,932 answers** | **0 differ** | **0 differ** |

    The walk against the loop: 22,932, 0 differ (841,028 own positions, 98,764 absent).
  - **Calls, base `38b6d7c` against the branch** (`/tmp/r20-build/cli_cmp.py`): stdout
    (TSV) and the JSON on its 42 fields but provenance, stderr and the exit code. The
    2,534 FASTA and the 2,534 HSD on rcrs and rsrs, the golden FASTA on rcrs, rsrs and
    rcrs17, the generated records, 100 HVS-I fragments, the HSD fixture, a VCF of the
    golden set's substitutions (129 samples), the two BAM fixtures and the microarray
    fixture: **11,431 calls, 0 differ**; stdout byte for byte, stderr and the exit code
    the same in all 14 runs.
  - **Planted faults: 20, all caught** (each against `test_differing_positions.py`,
    `test_differing_paths.py`, `test_profile_facts.py` and `test_state_answers.py`, 492
    tests; `/tmp/r20-build/faults.py`). The first failing assertion of each:

    | Fault | Failed | First failure |
    |---|---|---|
    | Compared by base, not identity | 32 | `test_the_positions_that_differ_are_those_a_loop_finds`: `[73, 263, 750...8, 4769, 8860] == [73, 263, 750...69, 7028, ...]` |
    | The last absent position lost | 11 | `test_the_positions_not_there_are_those_a_loop_finds`; `test_the_rcrs_with_one_n_lacks_that_position` |
    | An absent position in the middle lost | 11 | the same two, and `test_a_dropped_run_is_not_there` |
    | Another tree's `assumed` (the first table's kept) | 58 | `test_each_state_is_carried_as_it_is_state_by_state[rsrs-...]` |
    | A differing observation treated as shared | 151 | `test_the_positions_that_differ_are_those_a_loop_finds`: `[73, 263, 750, 1438, 4769] == [73, 263, 750...8, 4769, 8860]` |
    | Insertion states not read on the short path | 80 | `test_each_state_is_carried_as_it_is_state_by_state`; `test_an_insertion_is_carried` |
    | A key the shared dictionary lacks not listed (3107) | 2 | `test_a_base_at_the_placeholder_differs`: `assert 3107 in (73, 263, 750, 1438, 4769, 8860)` |
    | Shares nothing, the half rule dropped | 3 | `test_a_profile_that_shares_little_is_read_in_full`: `Apart(own=(1, 2, 3, ...)) is None`. **Equivalent in results:** only the tests of which path is taken fail |
    | Shares nothing, read as if all shared | 14 | the same test: `Apart(own=(), absent=()) is None`; then the variants and the answers |
    | A format with nothing registered given another's | 1 | the same test, `[a format with no shared observations]` |
    | `assumed_shows` altered at 16223, the pinning tests deselected | 41 | `test_each_state_shows_the_reference_as_it_does_state_by_state` |
    | `assumed` altered at 2706, the pinning tests deselected | 72 | `test_each_state_is_carried_as_it_is_state_by_state` |
    | `own` in position order, not the profile's | 14 | `test_a_key_added_again_is_listed_where_the_profile_has_it` |
    | A variant read from the observation's position, not its key | 8 | `test_a_variant_is_at_the_key_it_is_held_under` |
    | Short answers for a profile read as the reference | 3 | `test_a_profile_read_as_the_reference_is_carried_state_by_state`: `[None, None, ...] == [False, False, ...]` |
    | Short answers whatever the table's reference | 1 | `test_a_table_that_is_not_the_rcrs_read_is_answered_in_full[a state at 3107]` |
    | A fragment walked | 3 | `test_a_profile_of_under_half_the_reference_is_not_walked` |
    | Positions found in another dictionary used | 3 | `test_positions_found_in_a_dictionary_since_replaced_are_not_used`: `Apart(own=(73, 263, 750, 1438, 4769, 8860), absent=()) is None` |
    | "Nothing is absent" taken when the profile holds as many observations as the shared dictionary (`len(observations) >= len(theirs)`) | 1 | `test_a_record_with_a_base_at_the_placeholder_and_one_n_lacks_the_n_s_position`: `assert () == (16223,)`. Found by the review's challenge; no earlier test caught it. Through the Python API, with a mixed site kept at 3107 and one N, it made 262 of 262 rows wrong (3 haplogroups moved); this one was run against the two new files, 397 tests |
    | `register` accepts anything | 7 | `test_observations_that_are_not_the_rcrs_read_plainly_are_refused`: `DID NOT RAISE` |

  - **Tests.** 397 new in the two files: the hand-made profiles, on a FASTA record and an
    HSD row (an equal observation that is another object, the reference's base with a
    depth, a mixed site whose major allele is the reference's, a shared object under the
    wrong key, an observation of another position, a base replaced in place, a key added
    again last, a run dropped, the rCRS with one N at 16223, a base at 3107, an
    insertion, a profile read as the reference, two trees in turn); `assumed` and
    `assumed_shows` equal to the full pass over each reader's shared dictionary on rcrs,
    rsrs, rcrs17 and the mitoLeaf fixture; each kind of profile that is read in full; a
    scorer that has scored pickles byte for byte as one that has not, and holds no
    observation; both engines make one call. A classifier that has classified does not
    pickle, before or after (its rooting is a read-only mapping): the test is of one
    pickled first, as `--workers` sends it. The two files unset `EVEHAP_FASTA` and pass
    with it set to `reference`, and with `EVEHAP_SCORER=python`.
    The fast tier, once, 2 workers, on the Mac: 8,694 passed, 16 skipped. The scorer's
    and the classifier's test files with `EVEHAP_SCORER=python`: 545 passed. ruff and
    black clean; mypy as the base (4 errors in 3 test files, none new).
  - **Time, laptop, busy (load average 13 to 18), three alternated rounds, the whole
    command on the 2,534, rcrs, `--top-n 5 -q`, TSV and JSON:**

    | | Base `38b6d7c` | Branch | Saved, round by round | Peak memory, base | Branch |
    |---|---|---|---|---|---|
    | FASTA | 30.19, 29.23, 28.77 s | 26.63, 26.09, 25.88 s | 3.56, 3.14, 2.89 s | 201 to 218 MB | 203 to 217 MB |
    | HSD | 11.94, 12.15, 11.77 s | 10.13, 9.69, 9.65 s | 1.81, 2.46, 2.12 s | 191 to 200 MB | 194 to 236 MB |

    Timed at `e55250d`, before `state_answers` gained its one check of the dictionary.
    Medians 29.23 s to 26.09 s and 11.94 s to 9.69 s. The FASTA saving is more than the
    design's 2.0 s: the answers start from the table and the walk's result is not copied.
    Two of the three HSD runs of the branch peaked at 235 and 236 MB; nothing is kept
    from one profile to the next, and the runs of one code have differed this much
    before (R19: 216 to 274 MB), but it is not explained here.
  - **After the review and its challenge (accept; tally 0 hold, 1 corrected, 0 wrong, 2 not
    required), rebased onto `hsd-workers` (`54c1e64`, R27 and R28), 2027-01-01.** The
    challenge's test was added first (the last planted fault above). No conflict. On the
    rebased head: the four worker test files and R20's, 761 passed; the fast tier, 2
    workers, 8,804 passed, 16 skipped; ruff and black clean. The 2,534 as FASTA and as
    HSD, `--workers` 1 and 4, against the outputs taken before the rebase: 10,136 rows,
    0 differ, TSV byte for byte and JSON on every field but provenance (and the same for
    `hsd-workers` alone). Laptop, load 16 to 31, three alternated rounds, `hsd-workers`
    alone then this branch:

    | | `hsd-workers` | This branch | Peak memory |
    |---|---|---|---|
    | FASTA, 1 worker | 30.11, 28.81, 29.46 s | 26.00, 25.54, 26.00 s | 202 to 214 / 205 to 257 MB |
    | FASTA, 4 workers | 8.76, 9.07, 8.63 s | 7.97, 8.39, 7.92 s | 200 to 204 / 201 to 208 MB |
    | HSD, 1 worker | 12.11, 11.69, 11.84 s | 9.81, 9.78, 9.76 s | 191 to 211 / 235 to 236 MB |
    | HSD, 4 workers | 4.48, 5.00, 4.48 s | 4.40, 3.78, 3.79 s | 182 to 183 / 185 MB |

    The HSD peak with one worker is higher on this branch in 5 runs of 6 (235 or 236 MB
    against 191 to 211). It is not more live Python objects: traced by `tracemalloc`
    the peak is 121.0 MB on `hsd-workers` and 122.1 MB here
    (`/tmp/r20-build/mem.py`). What the allocator does with it is not explained.
  - **Left for the R16 end verification:** the timing and peak memory on the VM (the HSD
    peak above among them); the simulation (80,000 samples) and its hash; the slow tests
    and the whole suite; the validation sets; Linux and Python 3.11 to 3.14 (here Python
    3.15, macOS); base against branch row by row on mitoLeaf (here only the short
    readings against the full ones); a review of this change in a fresh context.

- [x] **R26** FASTA: a record with a base at 3107 is not rebuilt _(lead, 2027-01-01 UTC, from R20's design and its review)_  
  The rCRS has a placeholder N at 3107 and so no observation there. A record with a base
  there (828 of the 2,534) had it added last to its dictionary of observations, and the
  whole dictionary of 16,569 was then made again to put it in column order
  (`fasta_profile._in_column_order`): 1.22 ms a record against 0.06 ms (R20's review).  
  **Conditions (lead, from the challenge):** (1) the template only for a record known to
  have a base at 3107, and no empty place ever left in a profile; (2) `_in_column_order`
  kept for parts and rotations; the `reference` reader untouched; (3) the template built
  once, never written to, a copy a record; (4) profiles, content and key order, old against
  new and `fast` against `reference`; planted faults; the quick verification.  
  _Done (`fasta-slot`, 2026-12-31):_ such a record starts from a copy of a dictionary that
  has every position in order and None at 3107, and its base goes into that place. No
  call, no field, no profile and no order of observations changes on the sets below.
  - **Where the template lives.** `_Shared.slotted`, beside the shared observations it is
    made from, in `fasta_profile._shared(source)`: built once for each source format, kept
    for the process by that function's `lru_cache` (4 entries), never handed out. The key is
    the source's name, not an object's identity. `_whole_reference` returns a copy or None.
  - **When it is used.** Only if the record spans the whole reference from position 1
    (not rotated, not a part) and its changed columns give an observation at every
    position the template has empty; that is checked before the copy is taken, so the
    place is always filled. An N at 3107 is no changed column, and a gap or an unknown
    character there gives no observation: those records, parts and rotations go the old
    way, `_in_column_order` included.
  - **Profiles, two checkouts** (`37ae865` and this branch): every attribute, the order of
    the observations' keys, the covered positions, and whether any place is empty. Old
    `fast` against new `fast`, and `reference` against new `fast`:

    | Set | Records | With 3107 | Differ, old | Differ, reference | Empty places |
    |---|---|---|---|---|---|
    | The 2,534 | 2,534 | 828 | 0 | 0 | 0 |
    | Golden | 129 | 42 | 0 | 0 | 0 |
    | Golden, T put at index 3106, as given and forced | 258 | 84 | 0 | 0 | 0 |
    | Every 8th of the 2,534 with a base at index 3106, forced | 317 | 110 | 0 | 0 | 0 |
    | Generated, 12 of each of 56 kinds (12 refused) | 672 | 36 | 0 | 0 | 0 |
    | Aimed, as given and forced: nine characters at 3107 (a base, lower case, N, a code, a gap, `?`, sharp s, e acute), each with indels just before and after, masked and gapped neighbours, 3107 the only character, rotated and cut genomes, fragments that end at 3106 or 3107 or start at 3107 or 3108 | 472 | 90 | 0 | 0 | 0 |

    The reader does not depend on the tree, so these are not repeated on rsrs; the command
    is (below).
    4,382 records, each compared twice, 0 differ; no profile holds an empty place.
  - **Planted faults** (9, each run against four test files, 807 tests). Caught, with a
    test of `tests/test_adapters/test_fasta_slot.py` that catches it:

    | Fault | Tests failing | Among them |
    |---|---|---|
    | The template for every record | 135 | `test_a_covered_position_is_one_with_an_observation` |
    | The template shared, not copied | 63 | `test_a_record_after_one_with_a_base_at_3107_has_its_own`, `test_two_records_observations_are_two_dictionaries` |
    | The place one column late; one column early | 51 each | `test_a_base_at_3107_is_between_3106_and_3108`, `test_the_template_has_every_position_in_order` |
    | The order not remade for a part or a rotation | 33 | `test_a_fragment_with_a_base_at_3107_is_still_rebuilt` |
    | The template for a rotated genome | 24 | `test_a_rotated_genome_with_a_base_at_3107_is_still_rebuilt` |
    | The template for a record short at its end; at its start | 4; 8 | `test_a_record_reads_as_by_the_reference_reader_in_the_same_order` |

    **One is not caught, and is equivalent:** a changed column at 3107 that shows nothing
    (a gap, an unknown character) counted as filling the place. `_put` drops the position
    of such a column, and with it the empty place; the aimed records with a gap and a `?`
    at 3107 read alike either way. The check is kept, so that no empty place depends on
    what `_put` does with it.
  - **Quick proof (R-262), laptop.** The command, base `37ae865` against this branch, TSV
    and JSON, every field but provenance: the 2,534 on rcrs and on rsrs, the golden FASTA
    on rcrs, rsrs and rcrs17: 5,455 calls, 0 differ; the five TSVs byte for byte. The 2,534
    on rcrs, three alternated rounds: 28.94, 29.17 and 28.72 s before; 28.17, 27.87 and
    28.11 s after (0.6 to 1.3 s). Fast tier once: 8,112 passed, 16 skipped. Eight FASTA
    test files with `EVEHAP_FASTA=reference`: 439 passed, 2 skipped. `ruff`, `black`:
    clean; `mypy`: the 4 errors every base has. `_FAST_CODE` takes every function of
    `fasta_profile`, so the two new ones are counted, and the generated records reach
    every line.
  - **Peak memory** in those rounds: 222, 220 and 222 MB before (R25, which gave 215 to
    268 MB in its own four runs); 270, 226 and 226 MB after. The spread is the runs', not
    a change's; still to be settled on the VM.
  - **Left for the R16 end verification:** the simulation and its hash; the whole suite
    with the slow tests; the validation sets; the timing on the VM; a review of this
    change in a fresh context.

- [x] **R27** `--workers` for a FASTA and for several files _(lead, 2027-01-01 UTC, owner's R-273)_  
  Haplogrep 3 uses every core it is given; eveHap's `--workers` (R3) covered one
  multi-sample VCF. R14, R20 and further one-core FASTA work are stopped (R-273), and this
  is done in their place. Design, its review and the challenge (3 findings hold, 2
  corrected, 0 wrong, 0 not required, 1 added): `docs/design/workers.md`, "R27".  
  _Done (`fasta-workers`, 2027-01-01):_ with `--workers N` above 1 a FASTA's records go to
  the workers 32 or fewer to a unit (closed at about 1 MB of sequence), a VCF's samples a
  batch a unit as before, and every other file whole; one pool serves the run. The TSV, the
  JSON, stderr and the exit code are those of one worker. The default is still 1.
  - **What reads what.** The parent reads a FASTA as one process does and sends records as
    text (`FASTAAdapter.chosen_records`); a worker places, aligns and classifies
    (`workers.fasta_unit`). A BAM, CRAM, HSD or array file, a FASTA of one record and a
    file that cannot be read are a unit each, read by the worker with the code of a
    one-worker run (`workers.file_unit`), its stderr taken at the file descriptor so that
    htslib's own lines come in the file's turn. With the damage filter every file is a
    unit; it no longer forces one process. A run of one unit starts no pool.
    `evehap/worker_run.py` is the parent's side.
  - **A worker that stops.** The file in hand ends with a failed row, its earlier rows
    kept; the files after it are read by a new pool (exit code 1). Seen with a real
    SIGKILL on 2 workers: the 2,534-record FASTA stopped at 448 rows and a failed row, and
    the golden FASTA after it gave its 129; with a BAM before and after, both BAMs called.
    Before R27, first commit (`fix: ... (R3)`): `pool.submit` raises `BrokenProcessPool`
    itself once a pool is broken, and R3 guarded only `.result()`, so a worker that stopped
    as a batch was handed over gave "unexpected error ... a bug in eveHap" in place of the
    designed row.
  - **A damaged gzip FASTA** gives one failed row and no call on any number of workers
    (`file_notes` reads the whole file first); the design's first text was wrong and is
    corrected. "An error after earlier rows" is tested by a fault put in the second pass.
  - **`--debug`:** the frames of a traceback for an error raised in the parent differ from
    a one-worker run's, as R3's do; the tests compare stderr without frames. On the sets
    below `--debug` stderr was the same bytes, frames included.
  - **Quick proof (R-262), laptop, 1 worker against 2 and 4** (3 where said): exit code,
    TSV, JSON, stderr and stdout, whole files, byte for byte.

    | Set | Rows | Exit | Differ |
    |---|---|---|---|
    | The 2,534-record FASTA, rcrs; and with `-q` (1 against 4) | 2,534 | 0 | 0 |
    | Golden FASTA (gzip, 129), on rcrs, rsrs, rcrs17 and mitoleaf; and `--top-n 3 --debug` | 129 | 0 | 0 |
    | R19's 42 odd and broken FASTA files (gzip, damaged gzip, bytes that are not text, no header, duplicates) in one run: as given, `-q`, `--sample-id a`, `--sample-id nobody`, `--format fasta`; `--debug` (1 against 3) | 57, 57, 45, 42, 57 | 1 | 0 |
    | Each of the 42 alone (1 against 3) | 42 runs | | 0 |
    | 14 files mixed: BAM, CRAM, HSD, a 1,046-sample VCF (three units) twice, the golden FASTA, an array export, a BAM repeated, a directory, a text file, a damaged gzip, a three-record FASTA; and with `-q` | 2,237 | 1 | 0 |
    | The same with a file that does not exist: refused before any is read | 0 | 2 | 0 |
    | 12 BAMs with `--damage-filter`; without | 12 | 0 | 0 |
    | 200 of the 2,534 with `EVEHAP_SCORER=python`; with `EVEHAP_FASTA=reference`; and each on 4 workers against the default engines on 1 | 200 | 0 | 0 |

    19,132 rows compared with one worker's (a row counted once for each worker count), 0
    differ; stderr the same bytes in every run.
  - **Planted faults** (31, each against `tests/test_workers.py`,
    `tests/test_workers_fasta.py` and `tests/test_workers_files.py`, stopped at the first
    failure):

    | Fault | A test that fails |
    |---|---|
    | Rows out of order: the newest unit given first; units given as they finish | `test_the_tsv_is_the_one_worker_runs`, `test_units_run_here_give_the_one_worker_rows` |
    | A worker's warning lost: a FASTA worker's lines; a whole file's lines; a split file's opening lines | `test_stderr_is_the_one_worker_runs`, `test_mixed_files_are_the_one_worker_runs` |
    | A warning said twice: a sample's lines; a whole file's lines; a file's note once a unit | `test_stderr_is_the_one_worker_runs`, `test_mixed_files_are_the_one_worker_runs`, `test_quiet_stderr_is_the_one_worker_runs` |
    | A batch dropped: the last; a full one | `test_the_tsv_is_the_one_worker_runs`, `test_a_unit_is_closed_at_its_bases_too` |
    | A batch read twice; a batch not emptied | `test_the_tsv_is_the_one_worker_runs` |
    | The cap ignored | `test_a_unit_is_closed_at_its_bases_too` |
    | The submit guard removed | `test_a_pool_that_breaks_as_a_unit_is_handed_over_keeps_the_rows_before_it` |
    | No new pool after a break; a new pool, the waiting units not handed to it | `test_a_pool_that_breaks_fails_the_fasta_in_hand_and_no_other`, `test_a_pool_that_breaks_fails_the_file_in_hand_and_no_other` |
    | A broken pool does not end its file; a file that ended keeps its waiting units; is still read | `test_a_dead_worker_keeps_the_rows_before_it`, `test_a_dead_worker_keeps_the_rows_of_the_units_before` |
    | The records before a parent error lost; the error swallowed | `test_a_file_failing_in_its_second_pass_keeps_the_rows_before` |
    | The finished samples not counted | `test_a_dead_worker_is_said_with_the_count_finished` |
    | A pool for a run of one unit; a FASTA of one record split | `test_one_record_chosen_starts_no_pool` |
    | The damage filter ignored by a split file | `test_with_the_damage_filter_every_file_is_a_unit` (added for it) |
    | A unit a worker, not four | `test_a_unit_holds_a_sixteenth_of_the_file_a_four_worker_and_at_most_32` |
    | No bound on the units handed over ahead | `test_units_are_handed_over_two_a_worker_ahead_at_most` (added for it) |
    | htslib's own stderr not taken | `test_what_htslib_says_itself_comes_in_its_file_s_turn` (rewritten for it: a CRAM without an index) |
    | A unit's exception raised in the parent | `test_a_unit_that_raises_fails_its_file_as_a_bug` |

    **Two are not caught, and are equivalent:** a FASTA worker's notes lost (no FASTA
    sample carries a note; a VCF's are R3's, and tested), and a worker making its FASTA
    adapter again for every unit (the same rows, more time).
  - **Laptop timing**, the 2,534 on rcrs, one run each beside the proof (busy laptop):
    28.4 and 28.3 s on 1 worker, 15.7 s on 2, 9.7 and 9.4 s on 4. Golden 129: 2.3, 1.9
    and 1.7 s. 12 BAM fixtures of 0.1 s each: 1.1, 1.2 and 1.4 s (the pool's start is what
    a small run pays). Memory, from the design's prototype, not measured again: about 205
    MB a worker and 90 MB for the parent.
  - **Fixed after review (lead, 2027-01-01): a single FASTA was read whole to decide how
    to read it.** `run_rows` made the list of a lone file's steps to see whether it was
    one unit, so the parent held every record of a split FASTA at once (the lookahead
    bound and the 1 MB cap defeated) and then read the file again. It now takes the first
    step alone (a whole file is its only step) and goes on with the same steps. Tests,
    seen failing first: 40 records, 5 a unit: 45 records read when the first unit was
    handed over and 80 in all, now 5 and 40; the file opened by the parent as often as by
    one process; a single one-unit file starts no pool. Single-file proof again, 1 against
    2 and 4: the 2,534 (and `-q`), golden on four trees, a one-record FASTA, a BAM, a
    CRAM, an HSD, one `--sample-id`: 8,779 rows, 0 differ. Timing, one run each: 30.5 and
    29.6 s on 1 worker, 15.3 s on 2, 8.8 and 8.8 s on 4 (4 workers was 9.7 and 9.4 s; 1
    worker is the laptop's spread). The three worker test files and two repository
    checks: 198 passed; the fast tier not run again. A one-record FASTA on several
    workers is still scanned once more than by one process (the parent scans it to find
    it is one unit, then reads it as one process does).
  - **Tests.** Fast tier once, 2 workers: 8,174 passed, 16 skipped, 2 failed, both checks
    of the repository on the new module: three constants not named in
    `tests/test_readme_thresholds.py`, and two records of the scheduler that were
    dataclasses not frozen. The constants are named and the records made immutable
    (NamedTuples, replaced, not written to); those two files, the three worker test files
    and four others were run again (254 passed), not the tier, and the proof above and the
    planted faults were run again on that code. `ruff`, `black`: clean; `mypy`: the 4
    errors every base has. The new tests with a real pool (about 25) have no recorded
    time, so they run in the fast tier, as `tests/test_workers.py` does: about 90 s on 2
    workers; `tests/durations.json` is not refreshed (it wants a 4-core machine).
  - **Should `--workers` default to every core?** _Decided (owner, 2027-01-01):_ "we can
    default --workers to 1". No code change: the build's default was 1. The facts that
    were put to her, with the recommendation to keep 1:
    - The output is identical either way.
    - About 205 MB a worker: about 9 GB on 44 cores (an estimate, not measured).
    - `os.cpu_count()` ignores a container's and a scheduler's limits; Python 3.11 and
      3.12 have no `os.process_cpu_count`, and macOS no `sched_getaffinity`. A default of
      every core would start 44 processes in a job given 4.
    - The Nextflow pipeline gives a multi-sample input 4 GB.
    - Haplogrep 3 with every core uses little of them: CPU over wall 1.09 on the bulk
      FASTA, 1.2 on the VCF, 1.8 on 129 records, 4.4 on one FASTA. On the VM (44 cores,
      median of 3) its bulk FASTA took 73.98 s on one core and 72.22 s on all, its VCF
      29.95 s and 27.57 s, with 530 to about 1,080 MB. eveHap at `c219d0d`: the VCF 18.76
      s on 1 worker, 8.77 on 4, 6.08 on 20, 6.09 on 44, same bytes; the FASTA in one
      process 57.47 s.
  - **Left for the R16 end verification:** 1, 4, 20 and 44 workers on three trees on the
    VM, the FASTA and the VCF, same bytes; the all-core timing beside Haplogrep 3's; memory
    summed over the processes (the 205 MB a worker is a laptop figure); the BAM and CRAM
    sets of many files on workers; a worker killed for memory by the kernel, not by a
    signal sent by hand; Linux and Python 3.11 to 3.14; the whole suite with the slow
    tests; a review of this change in a fresh context.

- [x] **R28** `--workers` for the rows of an HSD file _(lead, 2027-01-01 UTC, owner's R-292: "yes to --notation and HSD row batches"; the row batches only)_  
  With R27 an HSD file was one unit. On the VM at `353f0a6` (44 cores, 2,534 rows, rcrs)
  one file took 25.38 s on 1 worker and 25.58 s on 4; the same rows cut by hand into 44
  files, 9.34 s on 4 and 5.89 s on 20; Haplogrep 3 on all cores, 23.66 s.  
  _Done (`hsd-workers`, 2027-01-01):_ with `--workers N` above 1 the rows of an HSD file go
  to the workers 32 or fewer to a unit, as a FASTA's records do. The TSV, the JSON,
  stdout, stderr and the exit code are those of one worker. The default is still 1.
  Design: `docs/design/workers.md`, "R28".
  - **What reads what.** The parent reads the file as one process does
    (`HSDAdapter.chosen_rows`, which `extract_profiles` is now written on): a pass for the
    ids (an id on two rows fails both; `--sample-id` must be found) and a pass for the
    rows, a line at a time as the units are handed out. A row is sent as its id, its
    columns' text and its error; a worker reads the polymorphisms and classifies
    (`workers.hsd_unit`). No worker opens a file that is split, and the file is opened
    twice, as by one process (tested: the rows are not read to decide, the 353f0a6
    lesson). Blank lines, comments and the header are the parent's. A row's note (the
    polymorphisms it skipped) comes back with its answer and is said in its place.
  - **How units are formed now.** A FASTA of two or more records and an HSD of two or more
    rows: 32 or fewer to a unit, four units a worker or more, closed at 1 MB of text. A
    VCF of more than one batch: a batch a unit. Anything else is one unit: a BAM, a CRAM,
    an array export, a file of one record or row, a file that cannot be read, and every
    file of a run with the damage filter. A one-unit file is read in the parent when it is
    the only input, else whole by a worker with the code of a one-worker run (so a one-row
    HSD among several files is opened by a worker). Several HSD files share the one pool,
    their units in the order of the command line.
  - **Quick proof (R-262), laptop, 1 worker against 2 and 4** (3 or 4 alone where said):
    exit code, TSV, JSON, stderr and stdout, whole files, byte for byte.

    | Set | Rows | Exit | Differ |
    |---|---|---|---|
    | `/tmp/hsd-speed/kg2534.hsd` (2,534 rows) on rcrs and on rsrs; `-q`, mitoleaf with `--debug`, and the file without 3107 (1 against 4) | 2,534 | 0 | 0 |
    | The same with `--sample-id HG00096`; with `--sample-id nobody` | 1; a failed row | 0; 1 | 0 |
    | The HSD fixture (4 rows) and R22's 13 odd and broken files, each alone: all rows refused, binary, comments only, Windows line ends, a directory, duplicates with skipped polymorphisms, empty, a header alone, no tab, bytes that are not text | 14 files | 0 or 1 | 0 |
    | The 13 odd files alone with `--format hsd` (1 against 3) | 13 files | | 0 |
    | Those 14 files, the 2,534 and the fixture again in one run: as given, `-q`, `--debug`, `--format hsd` | 2,565 | 1 | 0 |
    | A BAM, the 2,534 HSD, the golden FASTA, the HSD fixture and a CRAM in one run | 2,669 | 0 | 0 |
    | 300 rows with `EVEHAP_SCORER=python`; and on 4 workers against the Rust scorer on 1 | 300 | 0 | 0 |

    44,277 rows compared with one worker's in 64 runs (a row counted once for each worker
    count), 0 differ.
  - **A worker killed** (a real SIGKILL, 2 workers, three HSD files): the 2,534 stopped at
    544 rows and the failed row "a worker process stopped; the samples after the first
    544 were not classified"; the fixture after it gave its 4 rows and the third file all
    2,534. Exit 1.
  - **Planted faults** (28, each against `tests/test_workers_hsd.py`; 28 caught, none
    equivalent): rows out of order (the newest unit first; a unit's rows reversed); a batch
    dropped (the last; a full one), read twice, not emptied; a warning lost (a worker's
    lines; the note of the skipped polymorphisms, in the answer and in the worker; the
    opening line); a warning doubled (a sample's lines; a note; the opening line said by
    the worker too); a duplicated id's error not sent; `--sample-id` not applied; the rows
    read whole before the first unit; the file read once more to count; a worker opening
    the file; the cap ignored; a row's text not measured; no new pool after a break; a
    broken pool not ending its file; the finished rows not counted; the rows before a
    parent error lost; the error swallowed; a one-row HSD split; the damage filter
    ignored; an HSD not split.
  - **Tests changed, and why:** two tests of `tests/test_workers_files.py` used the 4-row
    HSD fixture as "a file that is one unit"; it is now four units, and they use the array
    export. One hand count in the new file was wrong (an id alone on its line is a failed
    row too: 4, not 3) and was corrected before the build.
  - **Laptop timing**, the 2,534 rows, one run each: 12.1 and 11.0 s on 1 worker, 7.1 and
    6.7 s on 2, 4.9 and 4.7 s on 4.
  - **Why 44 workers are slower than 20** (VM: FASTA 8.18 s on 20, 10.57 s on 44).
    Measured on the laptop; not the parent's reading or giving: its CPU is 0.6 s of an HSD
    run and 1.5 s of a FASTA run on 4 or 8 workers. Two costs grow with the workers:
    - **A worker's start-up is about 1 s of CPU** (imports, the classifier's tables):
      workers' CPU for the HSD was 12.7 s in one process, 16.6 s on 4, 20.4 s on 8; for
      the FASTA 29.5, 32.8, 38.5 s. The VM's cores are about half as fast, so 44 workers
      spend about 90 s of CPU starting, on a FASTA that is 58 s of work and an HSD that is
      25 s, and 44 virtual cores are 22 real ones.
    - **The parent starts workers one after another**, 0.10 to 0.25 s each: `submit`
      writes the classifier (1.4 MB) down the new worker's pipe and waits until that
      worker's interpreter has started and reads it. The first 8 submits took 1.0 to 2.0
      s; 16 took 1.4 s on a file of 64 rows. On 44 workers that is several seconds in
      which the first workers have already done most of the work.
    - **Proposed, not built:** hand the classifier over in a temporary file that each
      worker reads when it starts, so that starting a worker is not waited for. A scratch
      prototype (`/tmp/hsd-workers/cost.py`): the first 8 submits 1.0 to 1.2 s before,
      0.02 s after; the HSD on 8 workers 4.41 s to 3.84 s, the FASTA 7.63 s to 6.47 s; on
      4 workers 4.93 to 4.83 s and 9.59 to 8.87 s; one run each. It does not take away
      the second cost: a cap on useful workers (or a line on stderr) would, and wants the
      VM's figures on 8, 12, 16, 20, 32 and 44 workers first.
  - **Tests.** Fast tier on the Mac, 2 pytest workers: 8,403 passed, 16 skipped, 2 failed,
    both the inventory of error sites (`tests/test_error_sites.py`): the "file not found"
    of `HSDAdapter.extract_profiles` moved with its code to `chosen_rows`. The inventory
    names it there now; that file and the worker, HSD and repository-check files were run
    again, not the tier. `ruff`, `black`: clean; `mypy`: the 4 errors every base has.
  - **Left for the R16 end verification (VM):** the 2,534-row HSD on 1, 4, 20 and 44
    workers on three trees, same bytes, beside Haplogrep 3's 23.66 s; the bulk HSD with
    the ISFG notation; memory summed over the processes; Linux and Python 3.11 to 3.14;
    the simulation's HSD cells are single rows and do not reach this; the whole suite with
    the slow tests; a review of this change in a fresh context.

- [x] **R29** A worker is handed the classifier in a file, not down its pipe _(lead, 2027-01-01 UTC, owner's R-295: "yes, build the start-up fix"; proposed in R28)_  
  On the VM at `21e6e63` (44 cores, 2,534 samples, rcrs) 44 workers were slower than 20: a
  FASTA 16.20 s on 4, 7.83 s on 20, 10.19 s on 44; an HSD 7.41, 5.57, 6.58 s. The goal:
  more workers never make a run slower, or failing that the help says what is useful.  
  _Done (`workers-start`, 2027-01-01):_ the parent writes the classifier once to a private
  file and each worker reads it when it starts (`evehap/worker_handover.py`), so starting
  a worker is no longer waited for. The help now says what is useful. No output changes.
  Design and the alternatives: `docs/design/workers.md`, "R29".
  - **The route taken: the file,** as the owner's yes. Not taken, and why: the pool's
    `initializer`/`initargs` is the hand-over that was slow (under `spawn` the arguments
    are written to the worker's pipe when it is started, at `submit`, and a pipe holds 64
    KiB of the 1.4 MB); building the classifier in each worker from the tree's path was
    not taken because it is a recipe (tree, weights, checksums, root, method, `top_n`)
    that must be kept in step with the parent, and a tree changed mid-run breaks the
    workers; its cost is about 0.1 s of CPU a worker, against 0.01 to 0.05 s to unpickle,
    not the "about 1 s" this entry first gave; shared memory has a name in a shared
    namespace and a tracker to satisfy; an inherited descriptor does not survive `spawn`.
    (That last is false, found in R30's review: multiprocessing passes on any descriptor
    pickled with `multiprocessing.reduction.DupFd` while a worker is being started. The
    hand-over is by descriptor since R30, below, and the file has no name.)
  - **The file is unpickled, so:** `mkstemp` (mode 0600, a name not to be guessed) inside
    a `mkdtemp` directory (0700) of the pool's own; the worker is sent the SHA-256 and
    loads nothing without it; removed when the pool ends (done, a worker killed, the
    pool broken, Ctrl-C, an exception in the parent); a pool made after a break writes
    its own after the broken one's is gone. **Not removed if the parent is ended by a
    signal other than Ctrl-C (SIGTERM, SIGHUP, SIGKILL):** `evehap-workers-*` and its file
    stay in the temporary directory, about 1.4 MB, mode 0600, tree data only, no sample
    data. (This entry first said SIGKILL alone; the challenge sent SIGTERM and SIGHUP.)
    The temporary directory is Python's, which ends at the current directory when no
    other can be written to.
  - **No file can be written** (no temporary directory, a full disk): chosen, the present
    hand-over down the pipe, silently, since stderr must not depend on it. Tested for
    `mkdtemp` failing, `mkstemp` failing and a write failing part-way (nothing left).
  - **Start method:** `spawn` on Linux and macOS alike (`workers.START_METHOD`). The
    hand-over is tested under `fork` too (the command run with it, on the Mac).
  - **Quick proof, laptop: base `21e6e63` and the branch, each on 1, 2 and 4 workers**
    (3 where said): exit code, TSV, JSON, stderr and stdout, all the same bytes as the
    base's one-worker run.

    | Set | Rows | Differ |
    |---|---|---|
    | The 2,534-record FASTA, rcrs | 2,534 | 0 |
    | `/tmp/hsd-speed/kg2534.hsd`, rcrs; rsrs with `-q` (1 and 4) | 2,534 | 0 |
    | Golden FASTA, mitoleaf with `--debug`; rcrs17 (1 and 4) | 129 | 0 |
    | The 42 odd and broken FASTA files in one run; with `--debug` (1 and 3) | 57 | 0 |
    | The 13 odd and broken HSD files and the fixture in one run; the 13 with `-q` (1 and 3) | 27; 23 | 0 |
    | Each of those 55 files alone: base on 3, branch on 3 and on 1 | 55 files | 0 |
    | 9 files mixed: BAM, CRAM, the 2,534 HSD, golden FASTA, HSD fixture, a directory, a text file, an array, a BAM | 2,673 | 0 |
    | 12 BAMs with the damage filter | 12 | 0 |
    | 64 HSD rows on 16 workers, 20 runs, against one worker (the run ends while workers are still starting) | 64 | 0 |

    48,059 rows compared with the base's one-worker run in 47 runs, 0 differ. (A first run
    of the script showed 14 runs differing on stderr, the branch on 1 worker among them:
    the script had put the two checkouts' paths into the text differently. Corrected and
    run whole again: 0.)
  - **Laptop times, before and after** (16 logical cores, 12 fast; `-q`; two alternated
    runs each, the better; a busy laptop, and one pair on 4 workers was 13.0 and 17.7 s):

    | Workers | FASTA before | after | HSD before | after | First N submits before | after |
    |---|---|---|---|---|---|---|
    | 1 | 26.9 s | 25.9 s | 9.99 s | 9.79 s | | |
    | 2 | 13.84 | 13.58 | 5.73 | 5.64 | 0.20 to 0.49 s | 0.00 s |
    | 4 | 8.40 | 7.63 | 3.80 | 3.98 | 0.40 to 1.19 | 0.01 to 0.02 |
    | 8 | 8.65 | 5.90 | 3.14 | 2.66 | 0.88 to 1.24 | 0.01 to 0.07 |
    | 12 | 6.38 | 6.64 | 3.41 | 2.72 | 1.15 to 2.53 | 0.02 to 0.04 |
    | 16 | 7.06 | 5.77 | 4.48 | 3.40 | 1.28 to 2.88 | 0.03 to 0.06 |

    Scratch: `/tmp/workers-start/sweep.log`.
  - **Does more still make a run slower?** On the laptop the HSD is still slower on 16
    than on 8 or 12 after the change (3.40 s against 2.66 and 2.72 s): 16 is more than the
    12 fast cores. What is left is a worker's own start: 0.9 to 1.2 s of CPU each (the CPU
    of a run on N workers less one process's, over N: FASTA 1.17 s on 8, 1.09 s on 16; HSD
    0.87 and 0.89 s), the same before and after. Whether 44 is still slower than 20 on the
    VM is not known until it is run there.
  - **A cap: proposed, not built.** It would change what `--workers N` does. The options:
    (a) start no more workers than `os.cpu_count()`: wrong on the VM, whose 44 are 22 real
    cores, and the standard library does not give real cores; (b) start no more workers
    than the run has units over some number: the units are known only for the first file;
    (c) say on stderr that N is more than the cores: changes stderr by worker count, which
    the proof forbids. Recommended: none; the help text only (its words are now those
    of "On the VM" below).
  - **Planted faults** (22, each against `tests/test_workers_start.py`; 22 caught): the
    file not removed; removed only when the run ends well; its directory left; a removal
    that fails failing the run; removed before the pool starts; the digest not checked;
    the newest file read, not the one sent (first not caught: a test with two pools open
    at once was added); the digest of something else; a stale classifier, the first
    pool's file kept for later pools; a name that can be guessed in the shared directory;
    a file others can read; a directory others can enter; the fallback not taken (no
    directory, no file, a failed write); a part-written file handed over, or left; the
    bytes still sent down the pipe, or sent with the path; a worker taking the hand-over
    for the bytes; one file for two hand-overs.
  - **Tests.** Written first; against a stand-in that handed the bytes over as before, 12
    of 30 failed for want of the file, and the clean-up tests, which pass where there is
    nothing to clean, are shown to bite by the faults above. A real SIGKILL of a worker
    and a real Ctrl-C leave nothing (tested with the command). Fast tier on the Mac, 2
    pytest workers, on the code as committed: 8,837 passed, 16 skipped; no
    `evehap-workers-*` directory left in the temporary directory after it. `ruff`,
    `black`: clean; `mypy`: the 4 errors every base has. One error site added to the
    inventory (`worker_handover.handed_bytes`).
  - **Reviewed and challenged (2027-01-01; 3 findings hold, 1 corrected, 0 wrong, 0 not
    required, 1 added; `/tmp/r29-challenge/report.md`): text only, the file kept, no
    signal handlers.** Changed for it, no code: (1) the clean-up text above, here, in
    the module, the design and the changelog; (2) the help lost "or than the run has
    seconds of work", which was false (400 HSD rows: 2.24 s on 1 worker, 1.33 s on 8);
    (3) the figure for building from the path, above. The challenger built that route
    and timed the 2,534-row HSD, rcrs, median: 8 workers, base 4.02 s, the file 2.61 s,
    the path 2.75 s; 16 workers, 4.46, 3.27, 3.45 s; (4) the current directory, above;
    (5) R30, the older fault found beside this. Signal handlers were not built: with
    SIGHUP ignored, as under `nohup`, a run that finishes today stopped with exit 129 and
    no output. Fast tier after these changes, 2 pytest workers: 8,837 passed, 16 skipped.
    The challenger's 8,836 and 17 is one test,
    `test_the_installed_metadata_version_is_the_package_version`
    (`tests/test_packaging.py`): it skips where the evehap installed is another
    checkout's, and the challenger's copy (`/tmp/r29-challenge/file`) has no environment
    of its own. Run there with this worktree's environment it skips with that reason; 24
    passed and 1 skipped here against 23 and 2 there.
  - **On the VM at `e381520`** (lead, 2027-01-01 UTC; 44 cores, 2,534 samples, rcrs,
    median of 3; memory is PSS summed over the processes):

    | Workers | FASTA | One HSD file | Memory, FASTA |
    |---|---|---|---|
    | 1 | 51.86 s | 19.98 s | 162 MB |
    | 4 | 15.85 s | 7.22 s | 650 MB |
    | 8 | 9.91 s | 5.21 s | 1.2 GB |
    | 20 | 6.58 s | 4.00 s | 2.9 GB |
    | 44 | 7.97 s | 5.74 s | 6.3 GB |

    All 50 outputs the same bytes; no file left behind. **44 is still slower than 20**
    (before, at `21e6e63`: FASTA 7.83 s on 20 and 10.19 s on 44; HSD 5.57 and 6.58 s), so
    the goal's second half applies: the help, `docs/cli.md`, the skill page and the design
    now tell a user not to reach for every core, with what was measured and no formula:
    about a second to start a worker and about 150 MB (6.3 GB over 44), fastest on about
    20 of 44, most of the gain by 4 to 8. Text only; the help, docs and skill tests run
    again.
  - **Left for the R16 end verification (VM):** the FASTA and the HSD on 12, 16 and 32
    workers, to place the best count more closely than "about 20"; the time
    the parent spends starting 44 workers; a temporary directory on a network or a slow
    disk; Linux, where `/tmp` may be a tmpfs counted as memory (1.4 MB); Python 3.11 to
    3.14; the whole suite with the slow tests; a tree file changed during a run.

- [x] **R30** A run whose parent is killed leaves its workers running _(lead, 2027-01-01 UTC, from the challenge of R29's review; older than R29; owner's R-316: "fix R30 for 2.0.0")_  
  As the task was written: with `--workers` above 1, a signal that ends the parent alone
  (SIGTERM, SIGHUP or SIGKILL sent to its process id alone, as `kill PID` does; this
  first named a scheduler, which was not tried)
  leaves the worker processes alive: on the base `21e6e63`, 4 workers, SIGTERM to the
  parent only, 5 processes were still alive after 60 s (543 MB resident at 3 s). A signal
  to the whole process group stops them, and Ctrl-C is handled. Since R29 such a parent
  also leaves its hand-over file (about 1.4 MB, tree data only).
  - **Tried by the challenger** (`/tmp/r29-challenge/watch`, 11 lines in
    `evehap/workers.py`): a daemon thread in each worker waits on
    `multiprocessing.parent_process().sentinel`, removes the hand-over directory and
    ends the worker with `os._exit(1)`. After SIGTERM, SIGHUP and SIGKILL to the parent:
    no process and no file left; Ctrl-C still exits 130 with its output. No signal
    handler is involved, so `nohup` and a caller of the Python API are not touched.
  - **It does not help** when the whole group is killed at once: the workers die with
    the parent and the file stays, so R29's text on what a signal leaves holds either way.
  - **To do, tests first:** a worker ends within a second or two of its parent's death by
    each of the three signals (the command, real processes); the hand-over directory is
    gone; Ctrl-C, a worker killed, a broken pool and a normal end are as now, bytes and
    exit code; under `fork` as under `spawn`; no thread is left in a worker that ends
    normally; a worker in the middle of a unit in C code (htslib, the aligner) still
    ends. Then 1 against 2 and 4 workers on the R27 to R29 sets, and Linux.
  _Done (`workers-orphans`, 2027-01-02):_ each worker watches for its parent's death and
  ends, removing the hand-over file if it is the run's own (`evehap/worker_parent.py`,
  `worker_handover.remove_as_a_worker`). No signal handler. No output changes. Design,
  written before the code: `docs/design/workers.md`, "R30". **After the review the
  hand-over file has no name and no worker removes anything** ("The hand-over by
  descriptor" below, which overrides the bullets before it on the file, who removes it
  and what a group kill leaves); the watch is as first built.
  - **Seen first, on the Mac at `3545be0`** (`/tmp/r30/repro.py`; the 2,534-record FASTA,
    4 workers, the parent alone signalled 1.5 s after its fourth worker started): after
    SIGKILL, SIGTERM and SIGHUP alike the parent died by the signal and 20 s later its 4
    workers and the pool's resource tracker were alive and `evehap-workers-*` and its
    file were there. After the change, the same script: all 5 ended and the directory
    gone 0.09, 0.10 and 0.09 s after the signal, and 0.03, 0.05 and 0.05 s for the
    2,534-row HSD (the times include the look, a `ps` a child).
  - **The mechanism.** A daemon thread in each worker, started first thing in
    `workers._start`, waits on `multiprocessing.parent_process().sentinel` (a pipe only
    the parent holds the other end of; asleep in the kernel, no polling), then waits
    until `os.getppid()` is no longer the parent's id (looked at every 0.05 s: a kernel
    closes a dying process's files before it gives its children away, and a closed pipe
    alone is not proof), then removes the file and ends the process with `os._exit(1)`.
    It is the challenger's prototype with the second proof and the checked removal
    added. No process id is asked after, so one used again cannot mislead.
  - **Who removes the file:** every worker that has proved the parent dead, whichever is
    first, and only what it can check: the directory by `lstat` a directory, the user's,
    mode 0700, named `evehap-workers-*`; the file of the SHA-256 the worker was sent
    (R29's `handed_bytes`); then `rmdir`, which takes nothing that is not empty.
  - **The bound: 10 s** from the parent's death to no child alive and no file, held by
    the tests for each signal; measured 0.03 to 0.10 s.
  - **Judged not risky, so built:** the thread calls nothing in `evehap._core`, htslib
    or an aligner and shares nothing with the worker's main thread; it is started after
    the worker is spawned; workers already run threads (`adapters/htslib_quiet.py`).
  - **Not covered:** the parent and every worker killed at once (a signal to the process
    group, the machine going down): the file stays, as R29 says; a parent killed before
    its first worker started, the same; a stopped parent (SIGSTOP) is alive and its
    workers wait; a worker that is itself stopped or in a call that never returns; a
    CRAM read without a reference can leave its `evehap-no-ref-*` directory, as one
    process killed there does; Windows and `forkserver` are not tested.
  - **The resource tracker says a line.** The pool's tracker (Python's own process) ends
    when the last worker has, as before when a run ended; after a killed parent it
    removes the semaphores the parent left and Python warns of them on the run's stderr
    ("resource_tracker: There appear to be 5 leaked semaphore objects to clean up at
    shutdown"). Before R30 it never ended, so never said it. If that stderr is a full
    pipe that no one reads, the tracker waits there until it is read or closed: found
    by the tests, whose held run has such a pipe (one run in three left the tracker
    alive past 10 s, SIGKILL; the tests now read on once the signal is sent). Not ours
    to silence; in the design under "Not covered".
  - **Tests** (`tests/test_workers_orphans.py`, 48; written first and run against
    stand-ins that did nothing: 22 failed, the command's workers alive and its directory
    there among them, and the 24 that pass where nothing is removed are shown to bite by
    the faults below). The command, real processes, a run held where its first row is
    said (`tests/workers_held.py`): the parent alone sent SIGKILL, SIGTERM, SIGHUP, and
    SIGKILL and SIGTERM to a run under `nohup`, in a session of its own, stdin closed,
    its parent process 1: within 10 s no child alive and nothing in the temporary
    directory; the parent still dies by the signal; the same under `fork`; a run under
    `nohup` sent SIGHUP goes on and writes its 2,000 rows; a run left alone exits 0,
    leaves no process and writes one worker's bytes; Ctrl-C exits 130 and leaves no
    process. 16 of the 48 are marked slow by hand (the detached runs, `fork`, and the
    runs read to their end), so the fast tier has the three signals.
  - **Planted faults** (20, in a copy, each against the fast tests of that file; 20
    caught; `/tmp/r30/faults.txt`): the parent not looked for after the pipe closes; the
    pipe not waited on; a pipe that cannot be waited on taken for death; the worker
    ending without removing, removing without ending, ending with 0; a worker that
    cannot watch ending; no worker watched; the watch started after the file is read; a
    thread started in a process that is no worker; the digest not checked; the whole
    directory removed; the mode, the owner, the name not checked; a link followed; the
    directory left when the file was gone, or after the file is removed; the file left;
    bytes taken for a file. (The twentieth was first not caught: the fault was badly
    made and the test weak; both corrected.)
  - **The racing test, its own commit (`7c79b5c`):**
    `tests/test_workers_start.py::test_ctrl_c_leaves_no_file` failed once on the loaded
    VM, the run over (exit 0) before the signal. Seen again on the Mac by holding the
    test up 8 s. The signal tests now hold their run: it says several pipes full on
    stderr and the test stops reading at the first row, so the parent waits in its
    write until the test reads on. Held up 8 s: exit 130. Alone, `-p no:randomly`: 20
    of 20, and 20 of 20 beside 24 busy loops.
    **Corrected 2027-01-02: the VM's failure was not that race.** The suite there is
    started as `(setsid nohup ... &)`, and a shell without job control starts a
    background job with SIGINT ignored; pytest and the run it starts inherit that,
    Python leaves an ignored SIGINT ignored, and the run ends well with exit 0 however
    early the signal comes (the challenge of R30's review, on Linux). The race is real
    (held up 8 s, exit 0) and the hold closes it, but the hold did not fix what failed
    on the VM, and `7c79b5c`'s message says it did. What fixed it is in "Reviewed and
    challenged" below, (3).
  - **Quick proof, laptop: base `3545be0` and the branch, 1 and 4 workers,** exit code,
    TSV, JSON, stdout and stderr against the base's one-worker run (`/tmp/r30/same.sh`):

    | Set | Rows | Runs compared | Differ |
    |---|---|---|---|
    | The 2,534-record FASTA, rcrs | 2,534 | 3 | 0 |
    | `/tmp/hsd-speed/kg2534.hsd`, rcrs | 2,534 | 3 | 0 |

  - **Laptop times, 4 workers, `-q`, base and branch alternated, 3 runs each** (16
    logical cores, load about 38): FASTA 9.49, 9.49, 8.44 s before and 10.77, 8.75,
    8.33 s after; HSD 4.28, 3.86, 4.98 s before and 3.88, 4.01, 4.28 s after. Nothing to
    be seen. (A first run of the timing script was thrown away: started from another
    checkout's directory, `python -m` ran that checkout's code.)
  - **On the laptop:** the files touched and their neighbours
    (`tests/test_workers_orphans.py`, `tests/test_workers_start.py`, `tests/test_workers.py`,
    `tests/test_workers_hsd.py`, `tests/test_workers_files.py`, `tests/test_error_sites.py`,
    `tests/test_agent_instructions.py`), 2 pytest workers: 299 passed.
    `tests/test_workers_orphans.py` alone, `-p no:randomly`, as committed: 8 of 8 runs
    passed, and 5 of 5 more, 3 of them beside 24 busy loops.
    `ruff`, `black`: clean; `mypy`: the 4 errors every base has. The fast tier and the
    whole suite were not run here.
  - **Reviewed and challenged (2027-01-02; 2 findings hold, 2 corrected, 0 wrong, 1 not
    required, 0 added; `/tmp/r30-review/report.md`, `/tmp/r30-challenge/report.md`).**
    Changed for it here: (1) a directory made in a setgid one is 02700 on Linux and a
    worker left it and its file; only the nine permission bits are compared now, with a
    test at 02700 (failed first: the directory left). (2) The changelog and the module
    named a scheduler's SIGTERM and a lost terminal's SIGHUP as kills of the parent
    alone; a closed terminal and `timeout` reach the whole group, where the workers
    ended already and the file stays. Now "`kill PID`, or anything that signals the
    parent's process id alone", with `timeout` and a closed terminal under what is not
    covered; schedulers are left out, none was tried. (3) The SIGHUP tests failed, or
    passed on a run never killed, when pytest itself ran under `nohup`, which ignores
    SIGHUP for all it starts (seen on the Linux box at `77571c6`:
    `test_the_parent_dies_by_the_signal_as_before[SIGHUP]`, `assert 0 == -1`). The tests
    now start a held run with SIGHUP, SIGINT and SIGTERM at their defaults
    (`workers_held.with_default_signals`), so none is skipped; a test ignores SIGHUP in
    pytest and kills a run with it (failed first: exit 0). The same for SIGINT, which a
    job started as `(setsid nohup ... &)` ignores too: a test ignores it in pytest and
    sends a run Ctrl-C (exit 0 where 130 is expected, without the default signals). On
    Linux (`devnuc`), the two files, pytest started so in the background: at `77571c6` 3
    failed, 78 passed (`test_the_parent_dies_by_the_signal_as_before[SIGHUP]`,
    `test_ctrl_c_still_exits_130`, `test_workers_start.py::test_ctrl_c_leaves_no_file`,
    each exit 0); at this commit 84 passed, and 84 in
    the foreground. (4) The statement that a
    descriptor does not survive `spawn` was false, corrected in R29's entry and in the
    design; the hand-over by descriptor is the commit after this one. Not done: a timer
    in `hold` for a run that says no row (not required).
  - **The hand-over by descriptor (its own commit, after the review; the owner was
    asked, the lead's recommendation yes).** The classifier goes into a temporary file
    with no name (`tempfile.TemporaryFile`) and each worker is given its open
    descriptor as it starts: under `spawn` through `multiprocessing.reduction.DupFd`
    as the start-up data is pickled, the worker reading the bytes as it unpickles;
    under `fork` the worker reads the parent's descriptor itself. The SHA-256 is kept.
    No file can be made, or Windows: the bytes down the pipe, as R29. With no name
    nothing can be left, so the removal by the workers is gone
    (`remove_as_a_worker`, `_is_the_run_s`, the setgid fix of the commit before, and
    their tests); the watching thread stays and only ends the process. Design:
    `docs/design/workers.md`, "R30, after its review".
    - **Kills, the 2,534-record FASTA on 4 workers** (`/tmp/r30/linux/kills.py`;
      Linux is `devnuc`, x86-64, Python 3.12; outputs in `/tmp/r30/linux/`): SIGKILL,
      SIGTERM and SIGHUP to the parent alone and to the whole group, `timeout 4` and
      `timeout --foreground 4`: no process and no file, 8 of 8 on Linux; the six
      signals on the Mac (Python 3.15), 6 of 6. The commit before, on Linux: no
      process in any; the directory and file left after each of the 3 group kills and
      after `timeout 4`.
    - **Same bytes as `3545be0`, Linux, 1, 2 and 4 workers** against the base's
      one-worker run, TSV, JSON, stdout, stderr and exit code (`/tmp/r30/linux/same.sh`):

      | Set | Rows | Runs compared | Differ |
      |---|---|---|---|
      | `kg2534.hsd`, rcrs | 2,534 | 5 | 0 |
      | `kg2534.fasta`, rcrs | 2,534 | 5 | 0 |
      | A made-up VCF of 1,046 samples (the tests' generator) | 1,046 | 5 | 0 |
      | The two fixture BAMs in one run | 2 | 5 | 0 |

      30,580 rows in 20 runs, 0 differ (each set: the base on 2 and 4, the branch on 1,
      2 and 4).
    - **Start-up no worse,** Linux, the parent's time in its first N submits, the HSD,
      the file version and this one alternated, median of 5: 4 workers 0.009 and
      0.014 s; 8 workers 0.030 and 0.032 s; 12 workers 0.049 and 0.044 s. The FASTA:
      0.010 and 0.011 s; 0.035 and 0.037 s; 0.078 and 0.055 s. Whole runs alike (the
      HSD 20.7 and 17.6 s, 18.4 and 18.6 s, 18.4 and 18.4 s): the box was busy with
      other work, load about 11 of 12 cores, so its times show no more than that.
      Again for the record, 2 workers, whole runs, the two interleaved, 3 each (the
      box busier still, this work's own test runs beside them): HSD 24.1, 29.5, 35.3 s
      with the file and 27.9, 28.5, 35.3 s with the descriptor; FASTA 76.3, 61.0,
      52.2 s and 79.4, 62.1, 51.9 s. Each pair moves with the load and not with the
      version.
    - **The signal tests on Linux with pytest in the background** (`(setsid nohup ...
      &)`, SIGINT and SIGHUP ignored), the two files, at this commit's code: 96
      passed; in the foreground, before one test was added, 95 of 95.
    - **Tests.** `tests/test_workers_start.py` reworked for the open file (47 tests: no
      name anywhere while the pool is open, what a spawned worker is sent is small and
      carries the descriptor, the worker's side closes it, other bytes or a short file
      refused, short reads and writes, no file or Windows gives the bytes, no descriptor
      left open after a run, a break, an interrupt). `tests/test_workers_orphans.py`
      (48): the removal tests out; in, the whole group sent each of the three signals:
      no process, no file, and these failed first on the file version with the
      directory left, 3 of 3. The new start tests were written beside the code, not
      before it; the faults below are what shows they bite. On Linux, one process:
      those two files with `tests/test_workers.py`, `_hsd`, `_files`, `_fasta` and
      `tests/test_error_sites.py`, slow ones included: 338 passed. On the Mac, one
      process: the two files, 47 and 48 passed.
    - **Planted faults** (24, in a copy on Linux, each against the fast tests of the
      two files; 24 caught; `/tmp/r30/linux/faults.txt`).
  - **Rebased onto the stack's top, `tree-own-weights` at `a0f7e4e`** (2027-01-02; the
    EMPOP branch, the RSRS weights and H12; no conflict; backup
    `workers-orphans-backup-5fdae7b`). H12 made the classifier carry a ready weights
    table, which goes to the workers in the same bytes as the rest. On Linux (`devnuc`,
    Python 3.12, one process): the six worker test files with
    `tests/test_error_sites.py` and `tests/test_code_size.py`, 355 passed. `a0f7e4e`
    against the head, each run against the base's one-worker run, TSV, JSON, stdout,
    stderr and exit code, on 1 and 4 workers (`/tmp/r30/linux/same2.sh`):

    | Set | Rows | Runs compared | Differ |
    |---|---|---|---|
    | `kg2534.hsd`, rcrs | 2,534 | 3 | 0 |
    | `kg2534.fasta`, rcrs | 2,534 | 3 | 0 |
    | `kg2534.hsd` with `--tree` the bundled rcrs tree, `--root rcrs`, `--weights` the fixture's `own_weights/weights.txt` | 2,534 | 3 | 0 |
    | The `own_weights` fixture: its tree, weights and 5 samples | 5 | 3 | 0 |

    22,821 rows in 12 runs, 0 differ. The weights given do reach the workers: on 4
    workers that third run's haplogroup differs from the default weights' for 60 of
    the 2,534 samples, and is the base's one-worker run's for all.
  - **The focused review of the descriptor hand-over (2027-01-02,
    `/tmp/r30-b-review/report.md`): accept, for 2.0.0.** On the VM at 44 workers under
    `spawn`, `fork` and `forkserver` it found the right bytes over 50 pools, no
    descriptor left open, the fallback identical, nothing left after 8 of 8 kills, the
    output that of `3545be0` and no time cost (HSD 5.37 and 5.34 s, FASTA 7.42 and
    7.45 s). Three changes, one commit, tests first: (1) reading by position is now
    held by a test: the file's offset is where it was after `handed_bytes`. Against a
    seek and then a read it failed 5 runs of 5, where the tests before caught that only
    now and then (the reviewer: the digest in 2 of 12 runs). (2) A Python whose
    `multiprocessing.reduction` has no `DupFd` is treated as Windows is: the bytes go
    down the pipe. Before, every `--workers` run there failed with an AttributeError.
    The test takes `DupFd` away and failed first, handed an `Opened`. The command with
    only eveHap finding it gone (`/tmp/r30/linux/nodupfd.py`), Linux, the 2,534-row HSD
    on 2 workers: exit 0, and TSV, JSON, stdout and stderr those of one worker. With the
    attribute deleted outright the run still fails, and not through eveHap: Python
    (3.12 there) sends a pool's own pipes to a worker through `DupFd`, so the
    AttributeError the review saw was in part the library's own. The bytes sent so have no digest, as before
    R29; the design says why that will do. (3) Stale text: the test that said a worker
    watches before anything else is renamed and says what is true (`_start` sets the
    watch before it takes the classifier; a spawned worker has read the bytes by
    then); "Lifetime" in the design now tells `spawn` from `fork`, where a worker keeps
    the descriptor for its life; an overlong docstring line. On Linux (`devnuc`), one
    process, the six worker files with `tests/test_error_sites.py` and
    `tests/test_code_size.py`: 357 passed.
  - **The whole suite on the VM at `5f6ee44`** (lead, detached, 24 pytest workers):
    13,936 passed, 83 skipped, 108 xfailed, 2 failed; the three signal tests pass
    detached. The two failures were guards the worker test files do not include, both
    on `evehap/worker_parent.py`'s constants, and are answered here: (1)
    `LOOK_EVERY_S` and `ORPHAN_EXIT` are in `NOT_THRESHOLDS`
    (`tests/test_readme_thresholds.py`): how often an orphaned worker looks for its new
    parent, and its exit status; neither decides a call, so neither is a row of
    `docs/thresholds.md`. (2) The scan of the package's exits
    (`tests/test_equivalence_exit_codes.py`) met `os._exit(ORPHAN_EXIT)`. It is not
    added to the table of `evehap classify --help`: that table is what the command
    exits with, each row must have a way to cause it, and the command never exits so
    (the parent is dead by then, and no one reads an orphan's status). The test now
    names it, `NOT_THE_COMMAND_S`, with that reason, holds that the name is still in
    use and that it is used in `worker_parent.py` alone; `docs/cli.md` says under
    `--workers` that such a worker ends with status 1, the worker's and not the
    command's. On Linux (`devnuc`), those two files with `tests/test_code_size.py`,
    `tests/test_error_sites.py`, `tests/test_agent_instructions.py`,
    `tests/test_doc_links.py`, `tests/test_documented_commands.py`, the `test_readme_*`
    and the `test_skill*` files: 652 passed, 2 skipped; `ruff`, `black` and `mypy` with
    CI's pinned versions: clean.
  - **Left for the VM (Linux):** the kill tests there (`tests/test_workers_orphans.py`,
    slow ones included, on 44 workers too; the kill tests have run on Linux, x86-64,
    Python 3.12, above); a job scheduler's kill if one is at hand; a temporary directory
    on a network file system; `tests/test_workers_start.py::test_ctrl_c_leaves_no_file` in the
    whole suite under load, several times; the whole suite with the slow tests; 1
    against 2 and 4 workers on the R27 to R29 sets; times on 4, 20 and 44 workers
    before and after; Python 3.11, 3.13 and 3.14 (run on 3.15 on the Mac and 3.12 on
    Linux); a BAM or
    CRAM run killed while a worker is inside htslib; a review of this change in a fresh
    context.

- [x] **R21** The Rust call hands back only what `classify` reads _(lead, from R16's profile and R15's "Left", 2026-12-31)_  
  R15 asked for timers inside `Scorer.score` before any design. Done here, in a scratch build
  of the crate (`std::time::Instant` round each part; the 2,534 records; ms a call):

  | Part of `Scorer.score` | ms |
  |---|---|
  | The two lists of 5,068 read from Python | 0.04 |
  | Every node scored | 0.57 |
  | The scoring nodes ranked: two stable sorts of 6,372, the second by name | 0.53 |
  | The list of 6,372 `(name, score)` pairs made | 0.25 |
  | The four byte strings | 0.01 |
  | The call | 1.39 |

  From outside the call is 1.40 ms with 0.49 ms of collection set off inside it (timers; 4.77
  s of the FASTA run and 4.28 s of the VCF's). `classify` reads from the ranking the first tie
  group, the called node's score and the first five other nodes; the scores and the order are
  already handed back as bytes.  
  **What it changes,** in Rust, R12's piece: the list of pairs is made only as far as a
  reader goes (the first tie group and `top_n` names at once, the rest on demand), and the
  called node's score is read by its index. Whether the second sort can be left to the nodes
  that are read is for the design: the order must stay `score_all`'s.  
  **Expected:** at most 0.78 ms a sample (the ranking and the list), 2.0 s of either run
  here, and part of the 0.49 ms of collection; taken as 1.5 to 2.0 s, scaled 3 to 5 s on the
  VM for each of the VCF and the FASTA.  
  **Risk to calls:** the tie group and the order within it decide the call and the row's
  alternatives. **Proof:** R12's: `scripts/compare_scorer_engines.py`, every node's score
  bits, evaluated count, rank and tie group, and the list a run is returned, on both engines;
  row by row; the simulation's hash. **Depends on:** nothing; who reads `scores` past the
  first group is listed first (`backoff.place`, `reported.placed_result`, `_tied_names`).  
  _Done (rust-less, 2026-12-31):_ `Scorer.score` hands back four byte strings and makes no
  object for a node; `evehap/core/ranking.py` is a sequence over them that makes a (name,
  score) pair when it is read, the same pairs in the same order.
  - **Who read the list, and what each reads now:** `backoff._tied_names` and
    `backoff.best_score` (every pair, for the highest score and the nodes within the
    tolerance of it) read the first tie group, which is those nodes by the same subtraction;
    `Classifier._placed_result` (a search for the called node) reads its score by its place in
    the tables; `reported` reads the first `top_n` other pairs, as before;
    `backoff._as_reference`, reached only when the walk places no node, still goes through
    every pair. `score_all` returns a list as before; the classifier asks
    `KulczynskiScorer.ranked`, which hands the sequence on, and
    `scorer_engines.comparing` holds that to the Python engine's list as it holds
    `score_all`.
  - **Not done: the ranking itself** (the two sorts, 0.53 ms a sample). It is still made
    whole in Rust: the order must stay `score_all`'s for whoever reads on.
  - **Quick proof (R-262), laptop.** Tests first: the boundary test failed on the build that
    made the list. Both engines on the golden FASTA, rcrs
    (`scripts/compare_scorer_engines.py`): 823,020 node scores and 821,944 ranked entries,
    the list a run was returned included, 0 differ; the 2,534 sequences on rcrs the same
    way: 16,166,920 node scores and 16,140,077 ranked entries, 0 differ. Base `394f92b`
    against this branch, the
    TSV by `cmp` and the JSON on 42 fields but provenance: the 2,534-sample VCF with
    `--include-filtered` and the 2,534 sequences on rcrs, the golden FASTA on rsrs and
    rcrs17, a 150-sample VCF on mitoLeaf: 5,476 calls, 0 differ. One run each: the VCF
    10.55 s to 8.62 s, the FASTA 56.42 s to 54.24 s; peak memory 240 MB to 239 MB and 228 MB
    to 230 MB. The fast tier once, 2 workers, default engines: 6,788 passed, 16 skipped, 1
    failed, a test that watched `score_all` to see which scorer a classifier asks
    (`tests/test_core/test_weights_depth_floor.py`); it now watches `ranked`, and that file
    and the scorer's were run again, not the tier. The scorer's test files with
    `EVEHAP_SCORER=python`: 143 passed. The crate: fmt, clippy, 30 tests.
  - **Left for the R16 end verification:** the fast tier whole on the final commit; the
    timing on the VM; the simulation on both
    engines and its hash; the fast tier with `EVEHAP_SCORER=python` (only the scorer's test
    files were run with it); mitoLeaf and rsrs on the full sets; Linux and Python 3.11 to
    3.14.

- [x] **R22** HSD: share the reference's observations, as R13 did for FASTA _(lead, from R16's profile, 2026-12-31)_  
  Not on the path to a target: no other tool was timed on an HSD of many rows. Found by
  timing one: 1,000 rows (the four synthetic rows of `tests/fixtures/synthetic_samples.hsd`
  250 times over, 750 of them with the range 1-16569) take 26.8 s, 26.8 ms a row, against
  22 ms for a FASTA record. Reading is 14.6 ms a row and `profile_facts`
  5.3 ms; the collector is 6.5 s of the run. The reader makes a new `AlleleObservation` for
  every position of a row's range (`evehap/adapters/hsd.py`), which is what the FASTA reader
  did before R13.  
  **What it changes:** the reference's observations are shared between rows and a row makes
  one only where it differs, by R13's rules (frozen, each profile its own dictionary). Python.  
  **Expected:** reading near the 1.7 ms of a FASTA record read position by position and
  `profile_facts` at a FASTA record's 1.2 ms: about 17 of the 27 ms a row. An estimate.  
  **Risk and proof:** as R13: whole profiles equal with their order, the old reader behind a
  switch; ranges that leave positions out, lower-case and deletion notation (B21) first if
  it is open; row by row; the simulation's hash (its HSD cells).  
  **Depends on:** B21 if it changes the same lines.
  _Done (`hsd-speed`, 2027-01-01):_ the reference's observations are made once a process
  and a range column is read once for the rows that write it the same way; each profile
  takes its own dictionary. No call, no field, no profile and no order of observations
  changes on the sets below, and no token's meaning: B21 is untouched and still open. The
  2,534 rows on a busy laptop (load average 18 to 22), one process, three alternated
  rounds: 86.65, 87.49 and 87.75 s before (34.4 ms a row); 12.31, 12.44 and 12.28 s after
  (4.9 ms a row). Expected was about 17 of 27 ms a row; 29.5 of 34.4 went.
  - **The bulk input.** `/tmp/hsd-speed/kg2534.hsd` (not committed; sha256 `e2122cd4...`):
    the 2,534 phase 3 sequences (`ungapped.fasta`, sha256 `6df01302...`), each read by
    eveHap's FASTA reader at `c219d0d` and its profile written as a row: range `1-16569`,
    95,607 substitutions, 2,078 deleted positions (`249d`, one token a position), one
    ambiguity code, no insertion (the sequences carry none). Checked without a reader: each
    sequence rebuilt from its row and the rCRS alone, 2,534 of 2,534 equal character for
    character. 828 rows say `3107C`: those sequences have a C where the rCRS has its
    placeholder N. A note and a copy without those tokens lie beside the file.
  - **How the file spells the 9-bp deletion** (lead's question). 172 rows write it
    `8281d` to `8289d`, the 3'-most placement and PhyloTree's. Two, HG00097 and NA12750,
    write `8270d` to `8278d`: their sequences have the deletion and C8270T together
    (`...TATAGTACCCCCTCTAGAG...`), and the FASTA reader aligns that as nine positions
    deleted from 8270 with no substitution; the rows say what the reader saw. The
    PhyloTree spelling would be `8270T` and `8281d` to `8289d`, so on these two rows
    another tool is not given the same variants. eveHap calls both T2f1a1 from the HSD as
    from the FASTA; as VCF, which writes 8270T and the deletion apart, T2f1a1 too. Whether
    the FASTA reader should place it so is not R22's question and nothing is changed.
    HG00513 has `8277d 8279C`, a one-base deletion; HG00096 (`8286C 8288C 8289C`) has no
    deletion.
  - **The baseline on the VM** (lead, 2027-01-01; this file, one core, rcrs, median of
    three, `c219d0d`, before this change): eveHap 200.73 s (79 ms a row, 157 MB);
    Haplogrep 3 23.33 s (506 MB; 23.88 s on all cores); 2,534 rows each, no error or
    warning in either log. The target by the rule of the other inputs (Haplogrep 3 plus
    10%) is 25.7 s, about an 8-fold cut. The same samples there: FASTA 57.97 s, VCF
    19.05 s. The laptop's cut is 7.1-fold (87.5 s to 12.3 s); this change is not yet
    timed on the VM, so whether it is inside 25.7 s there is not known.
  - **Where the time went** (timers, no profiler, the collector by `gc.callbacks`; rcrs):

    | ms a row | Before | After |
    |---|---|---|
    | Reading a row into a profile (`_profile`) | 20.70 | 0.47 |
    | of it, an observation for every position of the range | 18.95 | 0.15 |
    | `profile_facts` | 9.28 | 1.02 |
    | The rest of `classify` | 3.50 | 3.11 |
    | The collector, inside the rows above | 10.48 | 0.03 |
    | The whole command, s | 88.17 | 12.03 |

    Reading the range (0.27 ms a row) and the set of positions outside it for a row with
    no deletion (0.37 ms) went too. What is left is `classify`, the same code a FASTA
    record pays. The same samples at this commit, one run each: FASTA 30.33 s (205 MB),
    VCF with `--include-filtered` 8.66 s (219 MB), HSD 12.07 s.
  - **What changed** (`evehap/adapters/hsd.py` only). `_reference_observations`: the rCRS's
    own observation at each position that has one, made once, each with its major allele
    found before it is shared. `_range_reading`: a range column as written, with the
    reference's observations in it in position order, kept for 8 columns by their text,
    not by any object; a column that cannot be read is refused each time. `_observed`: a
    profile's own dictionary, the row's variants, then the range's, then the variants put
    back in the places they had; positions a row leaves unclear are taken out of that
    copy. `_with_deletions` builds nothing for a row with no deletion. The covered
    positions are added one by one as before: a set made from the dictionary at once is a
    different size and iterates in another order for a partial range, which the first
    comparison caught (275 of 846 aimed rows).
  - **No switch.** The task proposed the old reader behind one; it was not built (a new
    surface). Old and new were run from two checkouts, `c219d0d` and this branch.
  - **Whole profiles, two checkouts:** every attribute, the order of the observations'
    keys, the order each set iterates in, the error and the notes of a refused row.

    | Set | Rows | Refused | With a warning | Differ |
    |---|---|---|---|---|
    | The 2,534 | 2,534 | 0 | 0 | 0 |
    | `tests/fixtures/synthetic_samples.hsd` | 4 | 0 | 0 | 0 |
    | Aimed: 123 lists of tokens on six ranges (insertions at one and several anchors, `249d`, `249del`, `249DEL`, spans, a span reversed, deletions beside a code, an N and a variant, codes, lower case, B21's spellings, tokens that cannot be read, 3107, positions outside 1-16569, the origin, none), 45 ranges with and without tokens (parts, several parts, through the origin, single positions, other spellings, none, 12 malformed), 18 lines of other shapes (a repeated id, no haplogroup column, no tab, spaces) | 846 | 36 | 250 | 0 |
    | The same with Windows line ends; with a header; with no final line end | 2,538 | 108 | 750 | 0 |
    | Random rows (seed 22): 0 to 60 tokens of every kind about the repeats, 3107 and the origin, on 45 fixed and many random ranges | 4,000 | 571 | 1,450 | 0 |
    | `extract_profile`, the first sample and up to 40 by id, of each file | 251 | | | 0 |

    10,173 readings, 0 differ.
  - **The command, base against branch:** 47 runs, TSV and JSON: the 2,534 on rcrs and
    rsrs; the fixture and the aimed rows on rcrs, rsrs and rcrs17; the other aimed files
    and the random rows; `--sample-id` (one, a repeated id, none such), `-q`, text output,
    three files in one run; 13 broken inputs each with and without `--format hsd` (empty,
    a header only, a comment only, no tab, not UTF-8 in the first and in the second row,
    binary, a directory, every row refused, repeated ids and skipped tokens, Windows line
    ends, no range, an HSD named `.txt`) and a path that does not exist. 15,916 rows in
    JSON on every field but provenance, 0 differ; stdout byte for byte in 47 of 47; stderr
    and the exit code equal in 47 of 47.
  - **Planted faults** (26, each run against nine test files, 263 tests). 22 are caught,
    each by a test of `tests/test_adapters/test_hsd_shared_reference.py`:

    | Fault | Tests failing | Among them |
    |---|---|---|
    | The variants not put back over the reference | 60 | `test_a_position_a_row_lists_is_its_base` |
    | The reference first, then the variants | 18 | `test_a_row_is_its_variants_as_listed_then_its_range_in_order` |
    | The shared dictionary handed to a row with no variants | 59 | `test_a_profile_changed_after_it_was_read_leaves_the_next_row_as_it_is` |
    | Unclear positions left observed; dropped even where a variant is | 40; 12 | `test_a_position_a_row_leaves_unclear_is_the_next_row_s_reference`, `test_a_position_a_row_lists_is_its_base` |
    | The range's observations in set order; descending | 5; 24 | `test_a_row_is_its_variants_as_listed_then_its_range_in_order` |
    | The first range read serves every row; the range ignored | 81; 20 | `test_rows_of_different_ranges_each_keep_their_own` |
    | A range that cannot be read kept as no range | 1 | `test_a_range_that_cannot_be_read_is_refused_each_time` |
    | The shared observation's source the file's; one position late | 31; 51 | `test_a_position_a_row_does_not_list_is_the_reference` |
    | An observation at the placeholder N | 44 | `test_a_row_is_its_variants_as_listed_then_its_range_in_order` |
    | The major allele not found before sharing | 1 | `test_a_shared_observation_s_major_allele_is_found_before_it_is_shared` |
    | The shared observations made anew each row | 1 | `test_rows_of_two_ranges_share_the_reference_s_observation` |
    | Unreadable tokens, or codes and N, not counted unclear | 14; 29 | `test_a_position_a_row_leaves_unclear_is_the_next_row_s_reference` |
    | Unclear positions left in the range a deletion moves in | 2 | `test_a_deletion_is_not_moved_over_a_position_the_row_leaves_unclear` |
    | A row's deletions dropped | 9 | `test_a_deletion_in_one_row_is_not_in_the_next` |
    | The covered positions made at once; not set; the range's | 2; 45; 17 | `test_a_row_s_covered_positions_are_added_one_by_one_in_its_order` |

    **Four are not caught, and are equivalent.** A deletion-free row's variants returned
    uncopied: nothing else holds that dictionary, and `_beside_calls` makes new ones from
    it. The unclear positions taken after a code beside a call is settled: that step drops
    only an N at a position that has a call, which is a variant and so never taken out.
    The ranges kept without a bound, or one kept: memory and time only.
  - **Quick proof (R-262), laptop (a Mac).** Fast tier, 2 workers: 8,296 passed, 16
    skipped (a first run had one failure, the list of numeric constants in
    `tests/test_readme_thresholds.py`, which did not name `RANGES_KEPT`; it does now).
    `ruff`, `black`: clean; `mypy`: the 4 errors every base has.
  - **Peak memory** in the three rounds: 190, 196 and 192 MB before; 198, 187 and 198 MB
    after.
  - **The same sample as HSD and as FASTA** (asked with the task; nothing fixed). The
    2,534 rows against their 2,534 sequences, every field but provenance and `input`: on
    rcrs 2,534 calls, 0 differ; on rsrs 2,534 calls, 0 differ. The test is weak where it
    matters: the rows were written from the FASTA reader's own profiles, so it shows only
    that a profile survives the notation. The two profiles are not the same object for
    object: the format and the source of a listed position say `HSD`, and a row's variants
    come first in its observations where a sequence's are in position order; no field
    shows either. Kinds of difference the 2,534 cannot show, by reading, all B21's ground
    or beside it and none touched: the set has no insertion, no N and one code; an HSD
    written by another tool may write a deletion at its 5' end (moved here only within
    the row's range), a span, `249-`, a lower-case mixture (`152c`), a letter-first token
    (`c299`, `T152`) or an insertion anchored elsewhere in a repeat; and a tool that does
    not write `3107C` for the 828 sequences with a base there gives eveHap a row without
    it.
  - **Left for the R16 end verification:** the simulation (its HSD cells) and its hash;
    the whole suite with the slow tests; the timing and peak memory on the VM; Haplogrep 3
    timed on the same file; mitoLeaf was not run; a review of this change in a fresh
    context.

- [ ] **R23** FASTA fragments: align a fragment to where its anchors put it _(lead, from R16's profile, 2026-12-31)_  
  Not on the path to a target: no other tool was timed on fragments. R13 left them on the old
  code: a fragment is aligned by Biopython to the whole reference with the reference's ends
  free, a table of the fragment's length times 16,569. 100 of the public records cut to the
  control region (16024-576, 1,122 bases) take 18.8 s, 173 ms a record of it in Biopython;
  cut to HVS-I (360 bases) 7.5 s; to 1001-6000, 8.8 s.  
  **What it changes:** a fragment with anchors is aligned to the stretch of the reference
  from its first anchor to its last, with a margin each side, the rest of the reference as
  the gaps it is today. Python; the C aligner fills a table 10 to 20 times smaller.  
  **Measured** (a margin of 200 bases, 100 records each, reading alone, timers): control
  region 17.78 s to 1.05 s, HVS-I 6.57 s to 0.47 s, 5 kb 7.71 s to 2.42 s; 300 profiles, every
  attribute, 0 differ.  
  **Risk to calls: real.** With the ends free, the best alignment over the whole reference
  may lie outside the stretch (a fragment of a repeat, a fragment with few anchors, one that
  crosses the origin). 0 of 300 is not the proof. **Proof:** the generated fragments of every
  kind (`tests/fasta_records.py`) with whole profiles equal; fragments from every part of
  the genome at several lengths against the whole-reference alignment; the margin fixed by
  that trial; a fragment with no anchor still aligned whole.  
  **Depends on:** nothing. The owner decides whether it ships in 2.0.0.

- [ ] **R24** Reads: a target first, then the count _(lead, from R9, the design's "The BAM piece" and R16's profile, 2026-12-31)_  
  A deep BAM takes 32.2 s on the VM and has no target, because no other tool has been run
  from reads (R9). 2.0.0 "must be at parity with targets" (R-255), so the target comes first.
  1. **The pilot** the design asks for: one other tool's recommended route from reads on the
     deep BAMs R9 used, on the VM, wall time and peak memory, marked a pilot, no accuracy
     scored (`GOAL.md` rule 8 and decision 5). It gives the figure this row of R16 lacks.
  2. **The count, only if the pilot shows a gap.** Measured here on a synthetic BAM (165,690
     reads of 150 bases written by `tests/truth/bam_writer.py`, no person's reads): reading is
     1.47 s of 2.31 s, 8.9 microseconds a read, of which pysam's `count_coverage` is 1.13 s
     and the indel passes 0.19 s. The VM's real deep BAM is 17.9 microseconds a read, the
     same cost at the machines' ratio. The design says the count is slow for "calling a
     Python test for each read". It is not: with htslib's own filter the count takes 1.16 s
     against 1.18 s. The time is pysam's own loop, a base at a time. So the step is the
     design's numpy count (reads grouped by start and CIGAR, 1.4 to 3.0 times as fast on
     synthetic reads), tried on a real deep BAM with counts equal at every position. numpy
     is C (R-255); Rust only if that leaves a gap and the pilot asks for it.

  The synthetic reads hold no soft clip and few indels, so the indel passes' share here (13%)
  is below the real BAM's (38% of the profiled time at R9). **Depends on:** the VM.

- [ ] **R31** Measure noodles as the reader inside `evehap._core`, in place of pysam _(owner, 2027-01-02, R-344; from B26's reviews and B29)_  
  After 2.0.0, not for it. B29 found that what eveHap does with a malformed VCF record
  is whatever the installed htslib does, and B26 that a damaged gzip file is refused
  only where htslib refuses it. The owner (R-344): "if we could add a task and in the
  meantime, just pin the version and move on, that would be great." noodles is a reader
  written in Rust alone, with no htslib. **cyvcf2 and rust-htslib are not a fix for
  lenient parsing:** both read through htslib's parser, as pysam does. Measure, then
  decide from the numbers:
  1. **Damaged and malformed files.** The damaged-file sets of B26's reviews (gzip cut at
     each kind of place, a bad checksum or length, zero bytes after, compressed twice,
     a cut bgzip file compressed again, a cut between members or blocks: B27) and the
     malformed-record files of B29's challenge (a letter, a sign or a space in POS,
     spaces for tabs, a NUL byte first, a blank or junk line, an empty CHROM or POS:
     B31; a header byte that is not UTF-8: B30). Does noodles refuse each, and can
     eveHap decide what a malformed record does, not the library?
  2. **The same rows as pysam** on the validation inputs: CRAM with eveHap's handling of
     the reference, BAM, BCF, and VCF bgzipped and plainly gzipped. Every row compared
     on every field but provenance, the counts stated.
  3. **Speed and memory** on the speed gate's inputs (R16), against pysam.
  4. **The wheel:** its size, and whether it builds on Linux, macOS and Windows.

  **Depends on:** 2.0.0 released; the VM for 2 and 3.

- [x] **L16** CI time _(lead, 2026-12-12)_  
  CI run 48914512489 (1.4-work, green) took about 13 minutes: suite shards 373-760 s, test jobs
  221-458 s, the rest about a minute. Make it faster without testing less.
  _Done (b-ci, 2026-12-12):_ measured from the job logs, each test's time taken from the
  timestamps of its `[gwN] PASSED` line. Install is 8-18 s a job with pip-cache hits, so uv
  or a cached venv would save seconds; not done. pytest-split did balance the shards on
  recorded time (686-705 s each), but (1) the runners differ: the same tests took 1.3x their
  recorded time in shards 2 and 7 and 2.5x in 1, 4, 6 and 8 (the same image), and the shard
  times follow that order; no split fixes it. (2) It dealt the suite out test by test, so all
  8 shards built `test_equivalence_samples.py`'s and `test_simulation_fast.py`'s module
  fixtures and ran the truth-regression batches (`regression_calls`, a session fixture), work
  pytest-split never counted: modelled, 8,175 recorded seconds against 5,644 (within 11% of
  each shard's measured work, over its runner's speed). The K8 plan chose per-test
  distribution; this keeps it except where tests share a fixture. (3) `tests/durations.json`
  lacks 319 of the 6,056 tests (236 in `test_pipeline_commands.py`) and holds 91 that are gone;
  pytest-split counts a missing test at the mean, 0.98 s. Workers within a shard finish within
  10% of each other, so `--dist loadfile` pins none, except the shard with
  `test_fasta_alignment_cost.py`'s one 258 s test (397 s on CI), which bounds any split.
  Changed: `tests/shards.py` replaces pytest-split's split (`--shards N --shard I`): a test
  that uses a fixture wider than a function, defined under `tests/`, goes in one unit with its
  file; other tests are units alone; units go longest first to the shard with the least
  recorded time; a missing test counts as the median. ci.yml and release.yml run 10 shards (18
  jobs at once, within the free 20). pytest-split stays, to write durations.json. Predicted
  with the same model on the shards pytest now selects: 6,352 recorded seconds of work, the
  worst shard but the pinned one 222 (from 312), so about 550 s on the slowest runner seen,
  from 760; CI about 10 minutes, from 13, with the 3.13 and 3.11 fast-tier jobs (430-460 s)
  next. Tests collected: suite 6,056 before, the 10 shards together 6,065 after, each test once
  (9 new, in `tests/test_shards.py`); fast tier 5,031 and 5,040; no test changed tier. Not
  done: the fast tier also pays the truth-regression batches (163-257 s of a job's work), as
  the test each batch is recorded under is `slow` and the next one in the batch pays it; and
  on macOS five download tests take 35 s each. Neither is on the critical path. To do on a
  4-core VM: refresh durations.json with `--clean-durations`.
  _Review fix (b-ci, 2026-12-12):_ the grouping test could not fail (a plain deal put both
  tests together too); it now uses 3 shards, where a deal that ignores keys sends a::2 to the
  third. A unit's seconds are `math.fsum` of its sorted times, so the run order cannot round
  it differently (a test over every order, with values that `sum` rounds two ways on 3.11 and
  on 3.12). A fixture counts as under `tests/` by its `baseid` (`tests` or `tests/...`), not
  its module name, which a pytester case checks for a session, a class and a root fixture;
  fixtures taken by `request.getfixturevalue` are not seen, which costs speed only. The same
  tests are grouped on the real suite; 10 shards, 6,068 tests, each once.

## The 1.1.0 gate

_Decided by the owner, 2026-12-09:_ 1.1.0 fixes the bugs. Its gate is M1 and M2 (this round), every open
task that is a defect, and every bug the M2 fact-check finds:

- wrong or misleading results: E8 (custom-tree roots), H4 (reads and sequences across 16569/1), I11
  (`distance_to`), I15 (a FASTQ file name as the sample name), I14 (diagnose the AADR double-stranded back-offs;
  a bug it finds is fixed, a method limit is documented);
- options and code that do nothing: H5 (`--top-n` and unreachable adapter options), I12 (code the CLI never
  reaches);
- latent defects: I6 (VCF told by its format string), I7 (`copy_with` shares observations);
- misleading output: G14 (every VCF's coverage labelled "variant-only"), and `--reference` taking a non-rCRS
  FASTA without a word (noted under M6);
- `evehap download`: E2's remainder (pinning and checksums);
- gzipped FASTA: H8 (the owner's requirement);
- CircularMapper: H10 (the owner's requirement);
- FASTA cost: F3 and F1 (B5's remainder), each proved to change no call on the 70,400-sample simulation and
  the real FASTA validation sets;
- tests: K2 (tests that cannot fail) and K3 (test the built wheel, which closes B1);
- release: L9 (bioconda 1.0.0, then 1.1.0).

The rest of M (M3-M10), E4-E7, F2, H1-H3, H7, I1-I5, I9, I13, K4-K6 are the backlog: done if they come cheap with a
gate task, otherwise later. The two scoring questions (stable states by position; an unsupported ancestor branch
as unobserved) stay open for the owner.

## M. 1.1.0: practices from popmix

From the owner's post on building popmix (https://xbio.ca/posts/building-popmix-ai-first) and the popmix
repository (~/projects/popmix), 2026-12-09. M1 and M2 are this round; the rest are the 1.1.0 backlog.

- [x] **M1** An agent skill for eveHap, kept true by tests _(owner, 2026-12-09)_  
  As popmix's: the skill is package data (`evehap/skill/`: `SKILL.md`, which command answers which question,
  plus one file per CLI command and `python-api.md`), `skills/evehap` links it, and `evehap install-skill
  [--dest] [--force]` copies it to `~/.claude/skills/evehap`. Tests fail when the skill and the program drift:
  every command has one file and every file one command; every option is in its file with its default; examples
  marked as run execute in the suite; `SKILL.md` states the installed version; `python-api.md` covers
  `evehap.__all__`. Written with the superpowers writing-skills skill. Model: popmix N1-N4, L8,
  `tests/python/test_skill.py`, `test_skill_api.py`.
  _Progress (m1-skill):_ the skill is `evehap/skill/` (SKILL.md, `commands/` for classify, damage,
  download, info, install-skill and version, `python-api.md`), package data in pyproject and linked as
  `skills/evehap` (c6891bc); `evehap install-skill [--dest] [--force]` (d3c6891); two doc gaps a
  retrieval test found (9b77df1); README "Agent skill" section and CHANGELOG entry (9b7b1e6).
  tests/test_skill.py and tests/test_skill_api.py enforce every check above, plus every warning code
  and output column named in classify.md; the six example tests over a second are in
  tests/durations.json (timed on a Mac, not a GitHub runner).
  Review fixes: SKILL.md made a router and pitfalls, detail moved to classify.md and example-data.md
  (47e3dfa); gzipped FASTA said refused, every listed extension read in tests/test_skill_facts.py
  (9b498da; H8 will flip that row to "read"); install-skill staged beside an absolute target, the old
  copy moved aside and restored on failure (559a747); a VCF's FORMAT DP depth (afbfcdd) and its always
  unknown coverage (8fbdd68); gVCF reference blocks count as called records (7105344); SampleProfile,
  the damage_filter keyword and LIBRARY_MISMATCH in python-api.md, whose example now checks itself
  against the CLI (d52c146); numbers pinned to constants (3eba28d); reader-filled defaults checked
  (8719de6); versions and sample outputs checked (dabd556); warnings, columns, JSON fields and choices
  checked both ways (0352e7b); four wording fixes and a foreign-flag test (3c9880f); README link
  (6fedafa). Reviewed; merged into 1.1-work.
- [x] **M2** Documentation fact-checked against the code and revised for clarity _(owner, 2026-12-09)_  
  Every claim in README.md, pipelines/README.md and validation/results/*/README.md, every `--help` text and
  every error message checked against the code; each wrong one fixed (a doc that describes a bug is a failing
  test first), then the prose revised with the writing-clearly-and-concisely skill. SPEC.md stays historical;
  released CHANGELOG entries stay as published.
  _Progress (m2-readme):_ README.md fact-checked: 92 groups of claims against the code, tests, results files
  and runs on the fixtures; 13 wrong or imprecise, corrected (32e16e5), among them the Testing section's
  `-m "not slow"`, which replaces pytest.ini's `-m` and runs the simulation tier, and the mitoLeaf link, which
  was not the pinned commit. The TSV example and the fast-test command are now pinned by tests. One code bug:
  classify's stderr counted the loader's top node as a haplogroup (6381 for 6,380), fixed with a test
  (1c53c86). Clarity revision a7ef421. pipelines/README.md, validation READMEs, `--help` and error messages
  are other lanes.
  _Progress (m2-docs):_ pipelines/README.md, validation/results/*/README.md, rerun.sh, every `--help`
  and every CLI error message checked (README.md is another branch's). Wrong and fixed: 12 validation
  claims (446f08c, 48c75c3, 3a7cf6c), 13 pipelines claims (271635f), help text that click
  rewrapped (fbe02de) and 6 help claims (0f3e13d), 4 error messages that said nothing useful or
  blamed the network (2b2889f); clarity 714aa28; review fixes fab6312, 57900e0, 8777f85. Left for M7: the `--method traversal`
  error cites TASKS.md A5; VCFAdapter/HSDAdapter.extract_profile (Python API only) say "Available: [...]..."
  without the file. README.md's copies of `classify --help` and `download --help` need refreshing.
  _Progress (lead, 2026-12-09):_ both lanes reviewed and merged into 1.1-work (7f6ffda, 91e9ff2). The README's copies
  of `classify`, `download` and `damage --help` are now the program's own output, held by a test (79f7b04).
- [x] **M3** `DEVIATIONS.md`: every intentional difference from Haplogrep 3, numbered _(popmix)_  
  Each place eveHap's call can differ from Haplogrep 3's by design (back-off to the supported ancestor, `NA`,
  hotspot-only support never `high`, root shown only when seen, damage filtering, the A33 VCF rule) gets an
  entry: what differs, why, and the test that pins it. A disagreement in validation is explained there or is a
  bug (popmix's loop: failing test, least code, ask the oracle, fix or record).
  _Done (b-golden, 2026-12-09):_ `DEVIATIONS.md`, D1-D14, linked from the README;
  `tests/test_deviations.py` checks the numbering, the three parts of each entry and that each of
  the 57 cited tests exists. Found on the C3 data and added: back mutations replayed to states (D5;
  Haplogrep 3 keeps `182T` expected under `182C!` on rsrs, so 68 of the 211 rsrs disagreements agree
  once the tree is rewritten in its same-letter form, shown by a Haplogrep 3.3.2 rerun on the VM,
  committed in `validation/results/1kg-phase3/rsrs-same-letter/` and checked by
  `tests/test_same_letter_rerun.py`), rsrs scored on differences from rCRS (D6), tree polys with no
  definite state unscored (D7), indel placement (D8), FILTER (D10), and after review mixed and
  ambiguous sites (D14; Haplogrep 3's side read from haplogrep-core 3.0.1's source, not tested).
- [x] **M4** Golden tests against Haplogrep 3 in the suite _(popmix)_  
  A small bundled set of real sequences (1000 Genomes FASTA, public) with Haplogrep 3's calls and an
  agreement floor per tree, run in CI, so the C3 result cannot regress unseen between validation runs.
  _Done (b-golden, 2026-12-09):_ `tests/test_golden_haplogrep3.py` classifies 129 records of the
  public 1000 Genomes phase 3 chrMT FASTA (`tests/fixtures/golden/`, 103 KB gzip; source URL and
  sha256 in its MANIFEST and README; built by `scripts/build_golden_set.py` from the committed C3
  results: 2 + n/100 per macro-haplogroup, 10 back-offs per tree, one of each other kind of
  disagreement) on both trees against Haplogrep 3.3.2's committed calls. Exact: rcrs 110 of 129,
  rsrs 70 of 129 (the set is weighted towards disagreements). Each of the 78 disagreements is listed
  in `explained.tsv` with its eveHap call and a DEVIATIONS.md entry (rcrs: D1 18, D7 1; rsrs: D5 43,
  D1 10, D6 6); a new or changed disagreement fails, and so does a listed one that now agrees. The
  six D6 rows (five not backed off; HG01515 backs off from another best-scoring node) are
  attributed from Haplogrep 3's extended report, not shown by a rerun as D5's are.
  The two classifying tests take about 30 s each and are marked `slow`; record them in
  `tests/durations.json` at the next refresh on a GitHub-sized runner. Every eveHap call on the
  2,534 records, both trees, is unchanged from C3's b9cabb9 at 59bfd1f (VM run).
- [x] **M5** Invariance checks _(popmix)_  
  The output does not change with sample order in a multi-sample file, input file order on the command line,
  file and sample names, or worker count; one sample written as FASTA, VCF and HSD gets one call (as far as each
  format can carry it). Determinism under hash seeds is already G13.
  _Done (b-invariance, 2026-12-09):_ `tests/test_invariance.py` (97aa027), seeded tree haplotypes on
  both trees, JSON rows compared by sample with only `input` and `sample_id` ignored. Hold: sample
  order in a FASTA, VCF and HSD; file order; file and sample names; one run per input (the
  pipelines' workers; `classify` has no worker option) and 4 threads sharing a `Classifier`; one
  sample as FASTA, VCF and HSD (a VCF carries no coverage, so `coverage_fraction` is null), and a
  control-region HSD range against an N-masked FASTA. Failed and fixed (ae0a277): JSON alternative
  scores differed in the last digit with the order an input lists a sample's sites (HSD polymorphism
  order, FASTA against HSD); the sample weight is now summed in position order. Every test is over a
  second, so all are in the slow tier (durations.json).
  Review fixes: a thread could read the scorer's sorted informative states as `()` while they
  were built (940f7cf; the thread test now starts cold); a fast-tier scorer test of site order
  (e5686d4); hand-built heteroplasmy, back-off, unobserved-site (VCF `.`) and NA samples (5c727ae;
  a bare VCF `0/1` is unobserved and unreported where an IUPAC code is AMBIGUOUS_BASE); the mean
  depth summed with `math.fsum` (c71ce6e); G15 filed for tied nodes ordered by float noise.
  Owner decision (2026-12-09) applied: a bare VCF `0/1` (no AD or readable AF) is a mixed site,
  counted in `mixed_sites` with `HETEROPLASMY` (the 2026-12-07 split: `AMBIGUOUS_BASE` stays for
  FASTA and HSD codes); still unscored, the same positions unobserved, so no call moves. The
  every-format test now compares that sample too, mapping the warning name per format.
- [x] **M6** Refuse, don't guess _(popmix)_  
  An option that a mode would ignore is an error that says why (for example `--library-type` or `--min-depth`
  with FASTA input, `--top-n`: H5). Audit every option against every input format.
  _Note (m2-readme, 2026-12-09):_ `--reference` accepts a FASTA that is not rCRS without complaint (classifying
  `rCRS.fasta` with an altered reference still gave H2a2a1), while the README says input is always read against
  rCRS. Find what `--reference` is used for, and refuse a reference that is not rCRS or say what it changes.
  _Progress (b-options, 2026-12-09):_ `--reference` was used: FASTA samples are aligned to its first
  sequence, a VCF's unlisted positions are read from it (`Classifier(reference=)`), and a CRAM is decoded
  with it. Every 50th base changed gave a T2b FASTA 331 extra mutations; a 16,000-bp copy cut its
  coverage to 0.9656. A first-sequence rule (6354971) was replaced after review (16dd99a): a FASTA is
  accepted when it holds the rCRS alone, among other sequences (the one under an mtDNA name, else the
  only copy; found by the .fai, no chromosome read) or elongated as CircularMapper writes it (rCRS +
  rCRS[:N], 0 < N < 16,569; H10); else exit 2, saying what was looked for. The classifier gets the
  16,569 bp rCRS and FASTA/VCF input the bundled rCRS, so `--reference` changes no call; a CRAM is
  decoded with the file as given. Plain gzip exits 3 and says to use bgzip. `info --reference` takes
  `rcrs` and is refused with a tree file. The CRAM mismatch error no longer sends users to the FASTA a
  file was written with (82e568b). Found: a CRAM written against a whole-genome FASTA whose chrM reads
  share a multi-reference slice with chr1's (pysam, `multi_seq_per_slice=1`) decodes both with that
  FASTA and, without `--reference`, with the bundled rCRS alone (tested). Not done: a CircularMapper
  BAM/CRAM's 17,069-bp contig is still refused by `check_rcrs_contig` (H10's remainder).
  _Progress (b-options, re-review, 2026-12-09):_ nothing is read from `--reference` once it is shown to
  hold the rCRS: a BAM had taken its reference bases from the file's sequence of its contig's name (an
  altered chrM beside an unnamed rCRS gave a T2b BAM an extra mutation every 50 bases), and a CRAM was
  decoded with the file (an elongated chrM failed the header M5; an rCRS named MT could not decode a CRAM
  on chrM). Every input is now read, and every CRAM decoded, with the bundled rCRS (8e118c2). Provenance
  records `reference_sequence` and `reference_md5` in place of hashing the whole file (00ffe52).
  _Decided by the owner (2026-12-09):_ `--reference` is deprecated in 1.1.0 and removed in 2.0. `classify`
  and `info` still take it and refuse a FASTA without the rCRS (exit 2), and warn on stderr when it is
  given, under -q too (3b7c1eb).
  _Done (evehapUpdate, 2026-12-29):_ `--reference` removed for 2.0 from `classify`, `info`,
  `ClassifyOptions`, both pipelines (`reference` param and config key) and the validation runner's
  pass-through; giving it is click's usage error, exit 2 (`tests/test_reference_option.py`). Kept,
  as the decision names the option only: `Classifier(reference=)` (the sequence a VCF's unlisted
  positions are read from) and `FASTAAdapter(reference_path=)`, neither deprecated. The provenance
  keeps `reference`, `reference_sequence` and `reference_md5`, now always the bundled rCRS's. Run
  from the CLI on `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz`: 129 rows, exit 0; with `--reference rcrs`:
  exit 2.
  _Note (b-gzip, H8):_ the FASTA adapter reads its reference through the same reader as a sample, so a
  gzipped `--reference` is decompressed there too. `classify` first loads `--reference` with
  `pysam.FastaFile`, which refuses plain gzip ("Cannot index files compressed with gzip") and reads a
  bgzipped one, writing `.fai` and `.gzi` beside it; a bgzipped reference now classifies a FASTA (it gave H2a2a1
  for rCRS.fasta). Behaviour left as is: another branch is changing `--reference`.
  _Done (b-refuse, 2026-12-11):_ every option of every command audited against BAM, CRAM, VCF, gVCF,
  FASTA (plain and gzipped), HSD and array input, by the code and by runs with and without each
  option (`docs/review/m6-option-audit.md`): of 144 `classify` cells 97 used, 8 partly (`--reference`,
  deprecated, left as the owner decided), 33 already refused, 6 ignored: `--include-filtered` without
  a VCF, which was also recorded in the row's provenance. Now refused, exit 2, before any input is
  read, naming the input and its format (`refuse_include_filtered`); `evehap.classify` raises
  ValueError. In `download`, `--list` read none of `--category`, `--resource`, `--force`,
  `--check-updates`; `--check-updates` ignored `--force`; `--resource` ignored `--category`: each
  is now a usage error, counted as given by click's parameter source, not its value
  (`_refuse_ignored`). Mixed batches keep the rule A7, A19, B3 and H1 shipped: one input an option
  cannot use refuses the whole run, and with more than one input the message says to classify the
  inputs that can use it in a run of their own. The pipelines run one input per call; Nextflow now withholds
  an option only from a name (any case, `evehap/formats.py`'s suffixes) that cannot use it,
  `--damage-filter` from VCF/FASTA/HSD and `--sample-id` from BAM/CRAM, and passes it to `.txt`
  and the rest for classify to refuse loudly; Snakemake passes `--damage-filter` to BAM/CRAM only; with
  `damage_filter` set a FASTA or VCF sample had failed with exit 2 (Snakemake run on a BAM and a
  FASTA). Two triggers added (`include-filtered-on-hsd`, `download-list-force`). Calls: the
  fixtures (6 BAM/CRAM, HSD, 2 arrays, golden FASTA, a VCF and a gVCF) under rcrs, rsrs and rcrs17,
  TSV and JSON, with the options that still apply, 936 rows against 747c406, 0 differ.
  _For the owner:_ a looser mixed-batch rule (refuse only when the option applies to no input, warn
  for the others) would let `classify *.bam *.vcf --damage-filter` run; it turns six refusals into
  warnings that `-q` pipeline logs hide. Recommendation: keep the strict rule.
  _Decided by the owner (2026-12-11):_ keep the strict rule. One input an option cannot use refuses
  the whole run, and the message says to classify each format in a run of its own.
- [x] **M7** Errors that say what to do _(popmix)_  
  Every error names the file (and line or record), what was expected, and the command or option that fixes it.
  _Done (b-errors, 2026-12-10):_ 225 error sites in 133 functions inventoried: every `raise` of an
  exception (`ValueError`, `FileNotFoundError` and re-raises of a name included), every call of
  `exit`, `fail` or `abort` (`sys.exit`, `ctx.fail`) and the builtins `exit` and `quit` in `evehap/`.
  85 errors are triggered from the command line (`tests/error_triggers/`, one module per area);
  `tests/test_error_guidance.py` checks that each names the file, the record, what was expected and
  the fix, with its exit code, and every trigger has a fix. Of the 85 messages, 61 changed against
  1.2-work (a31e3a1); no exit code changed and none was found wrong; no call moves (message text, and an HSD
  note on stderr). `tests/test_error_sites.py` counts the sites by function and fails when a count
  changes; each function with a site has a trigger that reaches it (60 functions, 119 sites, checked
  under a trace; sites are module:function, their lines found afresh each run, so moved code does not
  break the guard) or a reason in `EXEMPT` (73): Python API only (17), an invariant reported as a bug
  (14), a download (12), bundled data (5), the Ctrl-C/bug boundary and an internal signal (2), and 23
  reached by the CLI with no trigger yet (CRAM decoding, custom trees, a --tree removed after it was
  found, and others), each saying what a trigger would need. Owner decisions (2026-12-10): the FASTA
  "not human mtDNA" and "too costly to align" refusals, an array export with no mtDNA rows and `info`
  on a bad tree each give a next step; an HSD line's skipped polymorphisms are named in a warning on
  stderr (the first five, then how many more; shown under `-q` too), the row keeping
  HSD_SKIPPED_POLYS; click's own messages (a path that does not exist) and Python-API-only errors are
  left. Checked on every input in `tests/fixtures/` against 1.2-work (a31e3a1), TSV and JSON, every
  field but provenance: the four BAMs, the CRAM, synthetic_samples.hsd, the two array exports, and
  the 129-record golden FASTA under rcrs, rsrs and rcrs17: 796 rows (398 per format), 0 differ.
- [x] **M8** Withdrawn-data guard _(popmix O6)_  
  The AADR validation uses v66.p1; a test fails if any individual withdrawn in a `.p1` release appears in the
  repository.
  _Done (b-agents, 2026-12-09):_ popmix's hash list (O6, e42abce: 161 JacobsCell2019 individuals, 27
  populations, 376 SHA-256 hashes, no names) is `validation/aadr_withdrawn_v66p1.json`, with its generator in
  `validation/aadr_withdrawn.py`. `tests/test_withdrawn_data.py` scans every tracked file's tokens (none found),
  forbids paths into v62.0 and v66.0 and checks MANIFEST.tsv names v66.p1; `aadr_select.py` refuses an annotation
  before v66.p1 and drops withdrawn rows. Not regenerated here: the v62.0 annotation is on the VM only.
- [x] **M9** Project instructions for agents _(popmix CLAUDE.md)_  
  A `CLAUDE.md` (and `AGENTS.md`) with the working rules this review settled on: failing test first, done means
  reachable from the CLI and run on real data, one expectation per assertion, ask an independent oracle, no
  private data on the VM or in the repo, human approval for every outward step.
  _Done (b-agents, 2026-12-09):_ `AGENTS.md` is canonical; `CLAUDE.md` imports it (`@AGENTS.md`). It holds
  those rules plus setup, the four test tiers and the durations refresh, lint, row-by-row proof against the
  simulation and validation, the data rules (the 1000 Genomes golden-set exception, M8's guard) and the
  release steps. `tests/test_agent_instructions.py` checks its paths, `python -m` modules and pytest markers
  exist, and that its "Files that carry the version" list equals the tracked files holding `__version__`.
- [x] **M10** Weak assertions _(popmix)_  
  Find and split `assert a or b` and similar assertions that pass when either half does (with K2).
  _Progress (b-tests, 2026-12-09):_ done. 11 `assert a or b` became one expectation each (26631ae; four more went with the K2 rewrites); 63 tuple-packed
  `assert (a, b) == (x, y)` (1ad6d0e, 262a050) and 161 `assert a and b` (e954ee1) were split by an AST rewrite.

## Not covered by any reviewer

- Real data: 1000 Genomes, HGDP, AADR, real 23andMe/AncestryDNA exports, and any run of Haplogrep 3 itself.
  Every accuracy figure above is on synthetic input from the tool's own trees, so it is an upper bound.
- CRAM input, NUMT-contaminated or mixed BAMs, reads spanning the origin.
- Nextflow was not executed (not installed). Python 3.8-3.11 were not run for the test suite beyond SR's
  wheel install on 3.8.
- Windows; a dependency vulnerability scan; the biocontainer image.
