# Review PR: scoring, confidence, and the honesty of the numbers

Reviewer: PR (statistical genetics). Repo: `/Users/alaina/projects/eveHap` @ 01b3117 (v0.1.1). Repository not modified; the only file created in it is this report.

## Scope, setup and caveats

- Environment: the project `.venv` (Python 3.12, editable install). `pytest -q`: 150 passed, 20 skipped, 23 deselected.
- **No validation data exists in the repository.** There are no result files, no ground-truth tables and no Haplogrep3 output. Every path in `validation/` and `tests/test_integration/` points at `/home/a/mtdna_poc/...`. So I could not re-run any real-data comparison. "Reviewer-verified" below means I ran the released code on inputs whose truth I built, and saw the result.
- Scratch directory: `/private/tmp/claude-501/-Users-alaina-projects-eveHap/7ef170e9-8609-4f79-aa17-5081311a65fa/scratchpad/PR/` (called `$S` below). Run anything with `cd $S && /Users/alaina/projects/eveHap/.venv/bin/python <script>`.

| Script | What it does | Output |
|---|---|---|
| `simlib.py` | Independent parser of the bundled tree XML (handles `!`, indels), true haplotype per node, profile builders that mimic the BAM and VCF adapters, tree-relation scoring | |
| `exp0.py` | Compares what eveHap's parser keeps with what the XML contains | stdout |
| `exp1.py <tree> <bam\|vcf> 1000` | Perfect, complete, error-free data for 1,000 random tree nodes | `exp1_*.tsv` |
| `exp2.py <tree> 300` | Breadth 100 % to 0.5 %, with and without error, both methods | `exp2_*.tsv`, `sum2.py` |
| `exp3.py <tree> <n>` | Fine breadth grid and Poisson depth grid, no-call rules | `exp3_*.tsv`, `sum3.py` |
| `mkvcf.py` | Synthetic VCFs (no-calls, low-fraction hets, FILTER) run through the CLI | `inputs/*.vcf.gz` |
| `bamsim.py`, `exp4.py`, `exp5.py` | Synthetic BAMs with known damage; estimator bias; every damage-filter code path | stdout |
| `exp6.py` | Same profiles under six `PYTHONHASHSEED` values | `det_*.txt` |
| `exp7.py`, `exp7b.py` | Indistinguishable nodes, weights, validation metric, validation-harness configuration | stdout |
| `exp8.py` | HSD and FASTA through the real adapters | stdout |
| `exp9.py` | Same BAM in the checkout and in a package-only copy | stdout |

Simulation caveats. Samples are drawn from the tool's own tree (uniformly over nodes, not population-weighted), with no tree error and no nomenclature noise. Errors are uniform miscalls. Partial coverage is 60-bp fragments placed at random. This is the most favourable world for any classifier that uses this tree, so the failure rates below are lower bounds.

Outcome categories used throughout: **exact** (the true node), **ancestor** (a correct but shallower call), **descendant** (deeper than the truth: an over-call), **other** (a different branch).

## Counts

- P0: 9
- P1: 9
- P2: 4

---

## The decision the owner asked for: where a call should become a no-call

Default method (Kulczynski), rCRS tree, n = 300 per row (`exp3_rcrs.tsv`; the RSRS tree gives the same shape, `exp3_rsrs.tsv`). "LCA rule" is a back-off I computed outside the tool: report the lowest common ancestor of every node scoring within 0.001 of the best.

| Condition | Exact | Descendant | Other branch | Mean confidence | Quality "high" | LCA rule: exact | LCA rule: exact or ancestor |
|---|---|---|---|---|---|---|---|
| Breadth 100 %, no error | 99.7 | 0.0 | 0.0 | 1.000 | 100 | 99.0 | 100 |
| Breadth 95 %, no error | 97.0 | 2.3 | 0.3 | 0.999 | 100 | 96.7 | 100 |
| Breadth 90 % | 95.7 | 2.7 | 1.3 | 0.999 | 100 | 94.0 | 100 |
| Breadth 80 % | 92.0 | 5.7 | 2.0 | 0.999 | 100 | 88.7 | 100 |
| Breadth 70 % | 86.0 | 9.3 | 4.3 | 0.999 | 100 | 84.0 | 100 |
| Breadth 60 % | 79.0 | 11.0 | 9.7 | 1.000 | 100 | 80.0 | 100 |
| Breadth 50 % | 69.0 | 17.7 | 12.7 | 0.987 | 99.7 | 70.3 | 99.7 |
| Breadth 35 % | 54.0 | 19.7 | 26.0 | 0.700 | 100 | 53.3 | 100 |
| Breadth 25 % | 47.3 | 17.0 | 35.7 | 0.694 | 99.3 | 43.0 | 99.3 |
| Breadth 10 % (`exp2`) | 16.0 | 13.7 | 70.3 | 0.481 | 95.3 | | |
| Breadth 1 % (`exp2`) | 0.7 | 1.7 | 97.7 | 0.126 | 41.0 | | |
| Mean depth 0.5, 1 % read error | 54.0 | 20.3 | 25.0 | 0.565 | 11.3 | 55.0 | 95.7 |
| Mean depth 1 | 78.7 | 11.3 | 9.0 | 0.821 | 16.0 | 76.0 | 97.3 |
| Mean depth 2 | 90.3 | 6.0 | 2.7 | 0.863 | 30.3 | 92.0 | 99.3 |
| Mean depth 3 | 97.3 | 1.7 | 0.0 | 0.907 | 65.3 | 96.0 | 100 |
| Mean depth 5 | 99.3 | 0.0 | 0.0 | 0.965 | 95.7 | 98.3 | 100 |
| Mean depth 8 and above | 99.7 | 0.0 | 0.0 | 0.996 | 99.7 | 99.0 | 100 |

Candidate no-call rules, pooled over all 29 conditions (8,700 calls, rCRS tree):

| Rule | Calls kept | Exact among kept | Other branch among kept |
|---|---|---|---|
| None (current behaviour) | 100 % | 82.1 % | 9.2 % |
| `confidence >= 0.9` | 55.1 % | 92.6 % | 2.3 % |
| `quality == high` | 66.1 % | 85.8 % | 6.6 % |
| No `LOW_COVERAGE` warning | 79.1 % | 91.1 % | 3.0 % |
| Best score is unique (no node within 0.001) | 75.8 % | 98.7 % | 1.0 % |
| At least 90 % of the called haplogroup's expected mutations observed | 39.7 % | 98.6 % | 0.1 % |
| The same, and every defining mutation of the called node observed | 37.3 % | 99.2 % | 0.1 % |

Terminal-branch evidence is the strongest single predictor. When none of the called node's own defining mutations was observed, the call was exact 28.4 % of the time (n = 1,957). When all were observed it was exact 98.5 % of the time (n = 4,978).

Recommendation from these data:

1. Never report a node whose own defining mutations were not observed. Back off to the deepest ancestor that has observed, derived support (the LCA rule above gives 99 to 100 % compatible calls at every breadth down to 25 %).
2. Report a terminal-level call only when the best score is unique and at least 90 % of the path's expected mutations were observed. Otherwise report the backed-off clade and say so.
3. Below about 3 reads mean depth, or 90 % breadth, expect more than 5 % of unqualified terminal calls to be wrong. State that in the documentation.
4. Neither `confidence` nor `quality` can serve as the threshold in their present form (P0-2).

---

## Findings

### P0-1. With incomplete coverage the scorer returns the deepest node that the data did not contradict, and never declines to call
- **Where:** `evehap/core/classifier.py:273-290` (expected weight counts covered positions only), `:323-326` (bonus proportional to the number of expected mutations, observed or not), `:371-373` (ties sorted towards more expected mutations), `:749-753` (the only no-call is an empty score list).
- **What happens:** an uncovered position costs a haplogroup nothing. Every node whose covered mutations all match scores about 1.0, including nodes on other branches whose distinguishing mutations happen to be uncovered. The depth bonus then prefers whichever of them has the longest mutation list. The result is a confident terminal haplogroup built on unobserved branches.
- **Evidence:** reviewer-verified.
  - Table above: error-free data at 60 % breadth gives 21 % wrong (9.7 % on a different branch) with confidence 1.000 and quality "high" for 100 % of samples. At 10 % breadth 70 % of calls are on a different branch.
  - The repository's own fixtures: `evehap classify tests/fixtures/ERR1341819.chrM.bam --tree-type rcrs -q --output-format json` returns `L1c2b1b*1` from 6 reads. The JSON shows 99 expected mutations, **1 found** (`5087C`), 0 observed ancestral. `ERR1341839` (30 reads) returns `K1a1b1*2` with 1 of 35 found; its four alternatives are `L4b1`, `H5a2a`, `C1b5b*`, `B2v`.
  - One covered tree position carrying the reference allele returns `M61a*2` (rCRS tree) or `J1b1a1c` (RSRS tree).
- **Fix:** score only what was observed and stop where the evidence stops. Report the deepest node with observed derived support on its own branch, or the LCA of the tied best nodes. Remove the depth bonus. Add a `no_call`/`resolved_to` status and a minimum-evidence rule (see the decision section).

### P0-2. `confidence` is not a probability and `quality` does not track correctness
- **Where:** `classifier.py:756-763` (confidence = best Kulczynski score times a step factor), `:882-905` (factor 1.0 / 0.7 / 0.5 / 0.3 at breadth 50 % / 25 % / 10 %), `:812-818` (quality from the unadjusted score). README:19 ("Quality Metrics: Confidence scores"), README:258 and `cli.py:372,420` print it as a percentage.
- **What it is:** a similarity score between 0 and 1 for the winning node. It does not involve the runner-up, the amount of evidence, or any error model. The coverage factor is a four-level step function with no derivation.
- **Calibration** (`sum2.py exp2_rcrs.tsv`, 4,800 calls pooled over breadth 100 % to 0.5 %):

  | Confidence bin | n | Exact | Same major clade |
  |---|---|---|---|
  | 0.9-1.0 | 735 | 83.9 % | 99.5 % |
  | 0.8-0.9 | 318 | 85.8 % | 100 % |
  | 0.7-0.8 | 406 | 52.5 % | 97.5 % |
  | 0.5-0.6 | 483 | 25.5 % | 78.9 % |
  | 0.3-0.4 | 1,280 | 4.9 % | 36.7 % |
  | 0.0-0.1 | 729 | 0.0 % | 8.4 % |

  | Quality label | n | Exact | Other branch |
  |---|---|---|---|
  | high | 2,674 | 34.3 % | 55.8 % |
  | medium | 1,035 | 46.3 % | 40.7 % |
  | low | 1,091 | 2.2 % | 95.8 % |

  "Medium" calls are more often right than "high" calls. The reason is that sequencing error lowers the score (more unexplained sample variants) while missing data does not.
- **Direction of error is wrong in both senses.** Complete data with 0.5 % miscalls: 99 % exact, mean confidence 0.86, only 28 % "high". 60 % breadth without error: 79 % exact, confidence 1.000, 100 % "high".
- **The RSRS tree can never report 1.0.** On 1,000 perfect, complete genomes (`exp1_rsrs_bam.tsv`) no sample reached confidence 1.0; the mean was 0.926 and 24 % were labelled "medium" or "low" (cause: P1-1).
- **No evidence:** an empty profile gives `unknown`, confidence 0, with no warning at all (`classifier.py:749-753` returns before `_add_warnings`). The traversal method gives the root name (`H2a2a1` or `mtMRCA`) with confidence 0.
- **Evidence:** reviewer-verified (simulation).
- **Fix:** rename the field (`score`), document the formula, and stop printing it as a percentage. If a probability is wanted, derive one: a per-site likelihood with an error rate, posterior over clades, calibrated on simulation like `exp2.py`. Replace `quality` with explicit evidence counts and the status from P0-1.

### P0-3. A VCF without an index is silently read as "no variants" and the sample is called as the reference haplogroup
- **Where:** `evehap/adapters/vcf.py:141-142` (`vcf.fetch(mt_contig)`), `:235-237` (`except ValueError: pass`, commented "Contig not in VCF, all reference").
- **What happens:** `fetch` raises `ValueError: fetch requires an index` for every plain `.vcf` and every `.vcf.gz` without a `.tbi`. The handler swallows it. A malformed record does the same. The sample is classified with zero variants and the exit code is 0.
- **Evidence:** reviewer-verified. `inputs/A_truth.vcf` holds the 26 variants of U5a1a1.
  ```
  $ evehap classify inputs/A_truth.vcf.gz --tree-type rcrs -q      # indexed
  S1  U5a1a1  1.0000  high  1.0000  40.0  kulczynski
  $ evehap classify inputs/A_truth.vcf --tree-type rcrs -q         # same content, plain text
  S1  H77     0.0713  low   1.0000        kulczynski
  $ evehap classify inputs/A_truth.vcf --tree-type rsrs -q
  S1  H2a2a1  0.9579  high  1.0000        kulczynski
  ```
  A bgzipped copy without its `.tbi` (`inputs/A_noindex.vcf.gz`) gives the same wrong answer, exit 0.
- **Fix:** iterate the file directly when there is no index (filter on contig), and let real errors propagate. A VCF that yields no records for the mtDNA contig should be an error or an explicit no-call.

### P0-4. In a VCF, a no-call genotype and an absent record both count as the reference allele, and coverage is reported as 100 %
- **Where:** `vcf.py:128-132` (`assumes_full_coverage=True`), `:151-152, :159-161` (missing GT skipped), `profile.py:190-191` (coverage 1.0), `classifier.py:282-287` (uncovered = reference).
- **What happens:** a low-coverage sample exported as a variants-only VCF, or a multi-sample VCF where this sample is `./.`, is scored as if every unlisted position had been sequenced and found to be reference. `coverage` prints `1.0000` and no `LOW_COVERAGE` warning can ever fire for VCF input.
- **Evidence:** reviewer-verified. `inputs/C_all_nocall.vcf.gz` (every genotype `.`): `H2a2a1  0.9579  high  1.0000` on the RSRS tree, `H77  0.0713  low  1.0000` on the rCRS tree. An empty VCF (`B_empty`) gives the same lines.
- **Fix:** treat a missing genotype as an unobserved position. Do not assume reference unless the user states the VCF is complete (a flag, or a gVCF/BED of callable regions). Report coverage as unknown for variants-only input.

### P0-5. In a VCF, any alternate allele named in GT becomes the call, whatever its read fraction or FILTER status
- **Where:** `vcf.py:168-187` (only non-reference indices are recorded), `:268-280` (the observation holds the alternate allele alone, so it is always the major allele). FILTER is never read. `HETEROPLASMY_THRESHOLD` (`profile.py:14`) is not used in calling.
- **What happens:** a `0/1` site with 3 % alternate reads is stored as `{ALT: 0.03}`. With one allele in the dictionary it is the major allele. No heteroplasmy warning is raised, because the reference allele is not recorded.
- **Evidence:** reviewer-verified. `inputs/D_lowfrac_het.vcf.gz`: a homoplasmic U5a1a1 sample plus the J1c2-specific variants as `0/1` with AD `970,30`.
  ```
  D_lowfrac_het [rcrs]  S1  J1c2    0.7760  medium  1.0000  1000.0
  D_lowfrac_het [rsrs]  S1  J1c2a2  0.6360  low     1.0000  1000.0
  E_filtered    [rcrs]  S1  J1c2    0.7760  medium   (same variants at AD 998,2 and FILTER=LowQual)
  F_trace_alt   [rcrs]  S1  U5a1a1  1.0000  high     (sample is reference; U5a1a1 variants at AD 999,1, LowQual)
  ```
  Contamination or NUMT signal at 0.1 to 3 % decides the haplogroup.
- **Fix:** build the observation from AD (both alleles), call the major allele, flag sites between two thresholds as heteroplasmic and exclude them from scoring, honour FILTER by default, and document the thresholds. Add tests for each of the four inputs above.

### P0-6. HSD input through the CLI ignores the range column; perfect samples are miscalled and confidence is pinned at 0.30
- **Where:** `evehap/cli.py:178` (`HSDAdapter(reference_path=ref_path)`), `evehap/adapters/hsd.py:84-96` (`fill_reference=False` by default), `:266-286`.
- **What happens:** only the listed polymorphisms enter the profile. Everything else is "uncovered", so P0-1 applies in full: descendants and other branches tie with the truth. Coverage is reported as about 0.002 and the confidence factor is 0.3.
- **Evidence:** reviewer-verified (`exp8.py`, 150 perfect full-range samples, range `1-16569`).
  ```
  rcrs hsd   n=150 {'exact': 84, 'descendant': 57, 'other': 9}  mean conf 0.300  quality {'high': 150}  mean coverage 0.0019
  rsrs hsd   n=122 {'exact': 69, 'descendant': 40, 'other': 13} mean conf 0.272
  rcrs fasta n=150 {'exact': 148, 'ancestor': 2}                 (same genomes as FASTA)
  ```
  CLI on the last sample: `s1  L3h1a1  0.3000  high  0.0021  kulczynski  LOW_COVERAGE`.
- **Fix:** parse the range and mark every position inside it as observed (reference unless listed). This is Haplogrep's own format, so the comparison with Haplogrep3 through HSD (`validation/run_matrix_validation.py:366`, which also builds `HSDAdapter()` with no fill) is affected too.

### P0-7. `--method traversal`, which the README recommends for ancient DNA, returns wrong branches on perfect data
- **Where:** `classifier.py:549-641`. README:41 (`--damage-filter --method traversal`), README:278-280, `tests/run_integration_tests.py:256`, `tests/test_integration/test_aadr.py:107`.
- **Evidence:** reviewer-verified (`sum2.py`, n = 300 per row, error-free).

  | Tree | Breadth | Exact | Ancestor | Other branch | Mean confidence |
  |---|---|---|---|---|---|
  | rCRS | 100 % | 18.7 % | 0.0 % | 81.3 % | 1.000 |
  | RSRS | 100 % | 59.7 % | 25.3 % | 13.3 % | 0.931 |
  | RSRS | 50 % | 5.0 % | 78.3 % | 16.7 % | 0.783 |
  | RSRS | 10 % | 0.3 % | 99.3 % | 0.3 % | 0.212 |

  Below 50 % breadth it returns the root or a near-root node almost every time. Both fixture BAMs return `mtMRCA  0.0000`.
- **Why:** the walk is greedy with no backtracking; a child with one derived and no ancestral observation is accepted (`:603`); a child with nothing covered is rejected, so one uncovered branch ends the walk; back mutations are missing from the tree (P1-1). The code already says so at `classifier.py:652-656` ("Traversal method has issues with rCRS trees (returns wrong haplogroup)").
- **Fix:** remove the option, or replace it with the evidence-aware descent of P0-1. Remove the recommendation from the README.

### P0-8. `--damage-filter` does nothing
- **Where:** `cli.py:333` creates the filter, `cli.py:363` calls `adapter.extract_profile(input_file)` without it. `classifier.py:717-718` calls `filter_profile(profile)`, whose default `remove_potential_damage=False` returns the profile unchanged (`damage.py:160-161`). `HaplogroupResult.damage_filtered` is never set.
- **Evidence:** reviewer-verified (`exp5.py`). On 60 synthetic damaged BAMs per condition (30 % C>T at the first 5' base), the call and confidence with and without the flag were identical in 60/60 samples at every depth, and `DamageFilter.should_filter` was called 0 times. CLI JSON with and without `--damage-filter` on `inputs/dmg/c.bam` is the same in every field except last-digit float noise (P2-1), and prints `"damage_filtered": false` in both.
- **Cost of the missing filter** (same run, depth 2, 30 % damage): 86.7 % exact and 5.0 % other-branch, against 95.0 % and 0 % without damage; 83 spurious "private" mutations per sample.
- **Fix:** pass the filter to the BAM adapter, set `damage_filtered`, fix the strand logic first (P1-6), and add a test that the flag changes the profile of a damaged BAM. README:308 says the flag will "automatically detect and filter"; no detection step exists.

### P0-9. A sample identical to rCRS is called `H77`; the root haplogroup of the default tree can never be called
- **Where:** `classifier.py:251-252` (a node with no expected mutations scores 0), `phylotree.py:53-63` (insertion `N.1X` parsed as a substitution to `X` at position N).
- **What happens:** on the rCRS tree the root `H2a2a1` has an empty expected set, so its score is forced to 0. The nodes that do score are those defined by an insertion whose inserted base equals the reference base at that position: `Mutation.matches` reports the insertion as present in any genome that covers the position.
- **Evidence:** reviewer-verified.
  ```
  rCRS-identical genome, full coverage (BAM-like): H77 0.0713 low | alternatives H40a, H1c15, H7d2
  insertion polys that Mutation.matches() reports as PRESENT in a plain rCRS genome: 87 of 164
     e.g. H1c15: 12310.1A parsed as 12310A (rCRS base A); H6b1: 44.1C parsed as 44C
  ```
  README:316 shows `H2a2a1g` as the example output; its parent cannot be returned.
- **Fix:** represent insertions as insertions (and observe them, or exclude them from scoring for inputs that cannot show them). Give a node with an empty expected set the score its evidence supports (all sample variants unexplained, none missing), not 0.

---

### P1-1. Every back mutation in the tree is silently discarded
- **Where:** `phylotree.py:36-38` tests for a leading `!`; the bundled XML writes a trailing one (`263G!`). The substitution regex at `:66` is anchored and fails; `:396-398` swallows the `ValueError`. The back-mutation branch at `classifier.py:193-195` is dead code (and would compare against `m.ancestral`, which is always `"N"` because `RCRS_REFERENCE` at `phylotree.py:18` is empty).
- **Evidence:** reviewer-verified (`exp0.py`, `exp7.py`).

  | | rCRS tree | RSRS tree |
  |---|---|---|
  | Polymorphisms in XML | 17,590 | 13,384 |
  | Dropped by eveHap | 666 | 1,179 |
  | Of which back mutations | 626 | 1,182 (3 kept as mangled insertions) |
  | Haplogroups with a dropped mutation on their path | 1,471 (23.1 %) | 5,277 (97.1 %) |
  | Nodes left identical to their parent (cannot be called) | 59 | 225 |
  | Nodes whose expected set demands two alleles at one position | 87 | 128 |

  Also dropped: 15 IUPAC polys (`16172Y`) and 28 malformed `8289` entries in the rCRS XML.
- **Effect:** with complete data the top call survives in about 99 % of cases (rCRS: 994/1,000 exact; RSRS: 984-986/1,000), because the penalty is shared within a clade. The failures are exactly the nodes defined by a back mutation (`L3e1a3 -> L3e1a`, `X2+225+@153 -> X2+225`). The scores and confidence are wrong for nearly every RSRS sample (P0-2), and `missing_mutations` lists reverted mutations as missing.
- **Fix:** parse the trailing `!`, apply mutations in path order to a per-position state (last write wins), and fail loudly on any poly that cannot be parsed. Add a test that the count of parsed polys equals the count in the XML.

### P1-2. Deletions cannot be observed from BAM, and indel weights are not looked up
- **Where:** `bam.py:334-345` (`count_coverage` reports bases only), `phylotree.py:41-50`, `classifier.py:167-175`.
- **What happens:** the 331 (rCRS) / 271 (RSRS) deletion polys expect allele `-`. The BAM adapter never produces it, so a covered deletion site always counts as expected-and-missing (for example the 9-bp deletion `8281-8289d` of haplogroup B). The weight lookup builds `8281d` and never the range key. For VCF, a deletion is recognised only if the record is left-anchored exactly as the tree writes it.
- **Evidence:** suspected for the size of the effect (my BAM-like simulations leave deleted positions uncovered); the mechanism is verified by reading and by P0-9.
- **Fix:** call indels from CIGAR for BAM, normalise VCF indels, or exclude indel polys from the expected set for inputs that cannot observe them.

### P1-3. The score is not the Kulczynski measure the documentation describes
- **Where and what:**
  1. `classifier.py:316-321`: with fewer than 1,000 observations the halves are weighted 0.33/0.67. The comment says this is for microarrays and that "VCF/BAM" use 50/50. Every VCF and HSD profile holds variants only (about 30 observations), so **all VCF and HSD input uses 0.33/0.67**.
  2. `:218-222`: a sample variant counts in the sample weight only if the tree contains that exact mutation somewhere. Private mutations absent from the tree are ignored, so they cannot lower the score. (Whether Haplogrep3 does the same: suspected not; I did not check its source.)
  3. `:73-80`: `rstrip("!")` makes `X` and `X!` share one key, last row wins. For 151 forward mutations on the rCRS tree the scorer uses the back-mutation weight. The three largest hotspots are affected: `152C` 1.0 becomes 4.1, `16311C` 1.7 becomes 6.5, `146C` 1.7 becomes 5.6 (`exp7.py`).
  4. `:323-326`: the depth bonus (P0-1). `:129`: 160 tree mutations absent from the weights file get 5.0.
  5. `load_mutation_weights(None)` (`:48`) tries the RSRS weights first whatever tree is loaded. `validation/run_validation.py:429` and every integration test build `Classifier(phylotree)` this way.
- **Evidence:** reviewer-verified for items 1, 3, 4 (code plus `exp7.py`). Same 1,000 genomes presented as BAM-like and as VCF-like profiles on the RSRS tree: confidence differs by more than 0.005 in 780, the quality label differs in 70, the haplogroup differs in 2 (`HV23 -> U5b1i`, `L3'4'6 -> L3d3a` for the VCF form).
- **Fix:** one formula for all inputs, keyed on what was observed and not on the observation count. Keep `X` and `X!` as separate weights. Write the formula in the README and state each deviation from Haplogrep3.

### P1-4. No accuracy or concordance figure can be reproduced, and the validation code does not test what users run
- **Where:** `validation/config.yaml`, `validation/run_validation.py`, `validation/run_matrix_validation.py`, `.github/workflows/validation.yml`, `tests/test_integration/*`, SPEC.md:761-765.
- **What I found** (reviewer-verified by reading and by running the functions):
  1. **No results exist.** The repository contains no validation output. README makes no numeric accuracy claim; SPEC.md:761-765 lists targets (95 % major clade, 85 % full, 95 % agreement with Haplogrep3) with no measured values. All data paths are `/home/a/mtdna_poc/...`. The release workflow has its download step commented out and ends with `echo "Validation completed successfully"`.
  2. **The Haplogrep3 comparison in `run_validation.py` is a stub.** `run_haplogrep3_batch` (`:363-383`) returns `{}` in every path. The `23andme` dataset ("compare against Haplogrep3 instead") has type `microarray`, which `main` rejects as "Unknown dataset type" (`:960-962`).
  3. **The validated configuration is not the CLI's.** `run_validation.py:429` builds `Classifier(phylotree)` with no reference, so VCF samples are scored without the "absent = reference" rule the CLI applies. On 300 perfect VCF-like samples (`exp7b.py`): CLI configuration 294 exact; validation configuration **174 exact, 112 descendant, 14 other**; the two disagree on 126 of 300 calls. `run_matrix_validation.py:437-441` does pass the reference.
  4. **The pass criterion is "not a mismatch".** `aggregate_results` (`:597, :658`) counts exact + prefix + major clade. `get_major_clade` returns the letters before the first digit, so `L0a1` and `L3e2b` agree ("L" is not a clade: L0 to L6 are the deep lineages from which M and N descend), and a name without a digit collapses to its first letter. `classify_match("unknown", "U5")` returns `major_clade`: a failed call is scored correct for every U sample. `classify_match("H", "HV0a")` returns `prefix`. Two independent random tree nodes "agree" 8.8 % of the time; a constant call of `H` would score whatever share of the cohort is H (roughly 40 % in European samples).
  5. **Thresholds in the tests are far below the stated targets:** 0.7 (`test_1kg.py:204,324`), 0.5-0.6 (`test_hgdp.py:206,321`), and for AADR "success rate >= 0.5" where success means a non-empty result (`test_aadr.py:185,323`).
  6. **Three different definitions** of match exist (`run_validation.py:96`, `run_matrix_validation.py:259`, the integration tests), none tree-aware.
  7. **Circularity.** The tree XML and weights are Haplogrep3's files. Agreement with Haplogrep3 on the same tree and weights measures whether two programs implement the same rule; it says nothing about whether the haplogroup is right. The provenance of the "ground truth" CSVs is not recorded anywhere (suspected: Haplogrep output).
- **Fix:** commit a small public validation set with provenance, or a script that downloads one. Run the CLI itself. Score with the tree (exact / ancestor with depth deficit / descendant / other / no call), with n and a Clopper-Pearson interval beside each percentage. Store version, git SHA, tree hash and arguments in each results file, and generate any table in the README from those files. Call the Haplogrep3 figure "concordance" and report exact concordance. Add the simulation in `$S/exp1.py` and `exp3.py` as a regression test: it needs no external data.

### P1-5. The `coverage` figure means something different for each input, and the warnings carry little information
- **Where:** `profile.py:182-192`, `classifier.py:907-928`.
- **Coverage** is observed positions / 16,569 for BAM and FASTA; always 1.0 for VCF (P0-4); the number of variants / 16,569 for HSD (about 0.002, P0-6); the chip's site count for microarray (about 0.18 for 3,000 sites). The confidence factor and `LOW_COVERAGE` inherit these meanings. What matters for a call is the share of the candidate's defining positions that were observed, which is not reported.
- **`HETEROPLASMY`** fires when any position has a second allele at 10 % or more, with no depth condition. In the depth simulation (1 % read error, no true heteroplasmy, mean depth 0.25 to 20) it fired for **100 % of samples at every depth** (`exp7.py`). Two reads that disagree are "heteroplasmy".
- **`LOW_DEPTH`** uses the mean over covered positions, so a sample at depth 1 over 2 % of the genome and one at depth 9 over all of it get the same flag.
- **Evidence:** reviewer-verified.
- **Fix:** report `sites_expected`, `sites_observed`, `derived`, `ancestral` for the called path and for its terminal branch. Require a minimum depth and minor-allele read count (for example depth >= 20 and >= 3 minor reads) before calling a site heteroplasmic, and report the count of such sites.

### P1-6. The damage estimator reads half the signal, pools three positions, samples the first 10,000 reads by coordinate, and hides failures
- **Where:** `evehap/core/damage.py:234-350`, `:41-47`, `cli.py:464-489`.
- **Problems** (reviewer-verified, `exp4.py`):
  1. **Strand error.** For reverse-strand reads the code flips the coordinate (`:315-317`) but not the bases. In BAM orientation, damage appears as C>T at the left end and G>A at the right end of every alignment on both strands. The code looks for C>T at the right end of reverse reads, where there is none. On a 20,000-read BAM with a true 30 % rate: forward reads give `ct5 0.1824`, reverse reads give `ct5 0.0013`.
  2. **Bias.** The reported "C>T rate at 5' end" pools read positions 0-2 (`end_positions=3`). With true rates 30 %, 15 %, 7.5 % the pooled truth is 17.5 %, and with the strand error the tool prints **8.8-9.1 %** at every read count. A library at 10 % prints 3.0 %, which is the `is_ancient` threshold: it is declared ancient in only 66-80 % of runs at 30 to 3,000 reads (31 % at 10 reads).
  3. **Variance and false positives.** At 30 reads the standard deviation of the estimate is 0.053 (C>T) and 0.081 (G>A) around 0.09. Undamaged data with 0.5 % sequencing error is declared "ANCIENT" in 10.5 % of runs at 30 reads and 4.5 % at 100 reads. No interval and no minimum read count are applied. The fixture `ERR1341839` (30 reads) prints "G>A rate at 3' end: 50.00 %".
  4. **Sampling.** `bam.fetch` returns reads in coordinate order and stops at `max_reads` (`:281-286`). On the 20,000-read BAM the 10,000 reads analysed end at position 8,259. At 2,000x they cover only the first few hundred bases of the control region.
  5. **Silent failure.** A BAM without MD tags makes `get_aligned_pairs(with_seq=True)` raise for every read; `:292-295` skips the read after counting it. The same 30 %-damaged BAM with MD removed prints `Reads analyzed: 3,000`, both rates `0.00%`, and "Damage patterns consistent with modern DNA", exit 0. The outer `except Exception: pass` at `:341-342` does the same for any other error.
  6. True variants and sequencing errors are counted as damage; there is no interior baseline to subtract.
- **Fix:** orient by strand correctly (complement the bases for reverse reads, or work in alignment coordinates). Report the rate per position with a binomial interval, subtract the interior C>T rate, sample reads across the genome, take the reference base from the FASTA so MD is not needed, and refuse to conclude below a stated number of informative sites.

### P1-7. `filter_profile` with removal on, and `filter_profile_strict`, delete evidence asymmetrically and raise confidence while lowering accuracy
- **Where:** `damage.py:181-203`, `:212-232`. `should_filter` (`:111-117`) carries the same strand error as P1-6.
- **What it does:** removes every position whose consensus is C>T or G>A against the reference, true variants included (transitions are the large majority of mtDNA variation). Without a reference it removes every variant whose allele is `T`. Only derived-looking observations are removed; reference-matching observations stay. The sample therefore moves towards the reference haplogroup, and the sample weight loses its unexplained variants.
- **Evidence:** reviewer-verified (`exp5.py`, 60 samples, depth 2, 30 % damage). Not reachable from the CLI (P0-8), reachable from the API.

  | Path | Exact | Other branch | Mean confidence |
  |---|---|---|---|
  | No filter | 86.7 % | 5.0 % | 0.766 |
  | Filter passed to the BAM adapter | 88.3 % | 5.0 % | 0.793 |
  | `filter_read_ends=True` | 85.0 % | 8.3 % | 0.818 |
  | `filter_profile_strict` | 83.3 % | 10.0 % | 0.954 |

  The read-level filter removes half the damage it should (strand error). The strict filter doubles the wrong-branch rate and reports the highest confidence.
- **Fix:** filter at read level only, on both strands. If a site-level rule is kept, drop the position entirely (do not keep it as reference) and apply it to both alleles, so that the tree's C>T and G>A mutations become "unobserved" and are handled by the rule in P0-1.

### P1-8. The BAM consensus has no depth or allele-fraction rule
- **Where:** `bam.py:54` (`min_depth=1`), `:283-295` and `:361-373`, `profile.py:50-62`.
- **What happens:** the major allele is the plurality of reads. At depth 1 a single read is the call. Ties (1 vs 1 at depth 2) go to the alphabetically first base, which is neither the reference nor a random choice: a C/T tie is always called C, a G/T tie always G. The 10 % heteroplasmy threshold labels a site but does not affect the call. `min_depth`, `min_base_quality`, `min_mapping_quality`, `adaptive_quality` and `filter_read_ends` are not exposed by the CLI (`cli.py:171-172`). `adaptive_quality` lowers base and mapping quality to 10 when breadth is below 25 %, which admits more error exactly where there is least redundancy; it has no supporting data in the repo.
- **Evidence:** reviewer-verified for the consequences (depth rows of the table in the decision section: 79 % exact at mean depth 1, 90 % at 2, 97 % at 3, 99 % at 5, with 1 % read error). The tie rule is from reading.
- **Fix:** expose `--min-depth` and a minimum major-allele fraction; treat ties and sub-threshold sites as unobserved; document defaults and the accuracy to expect at depth 1-3.

### P1-9. Outside a source checkout the BAM adapter loses the reference, and the sample half of the score disappears
- **Where:** `bam.py:21-22` (`DEFAULT_REFERENCE` is three levels up: the repository's `data/`, not `evehap/data/`), `:28-39`, `:297-309`, `:441-451` (the reference is used only if its contig name equals the BAM's; the bundled FASTA's contig is `rCRS`).
- **What happens:** for a BAM whose contig is `chrM` or `MT`, the reference sequence is taken from the repository-root `data/` directory. In an installed package that directory does not exist. The fallback sets the reference allele to the sample's own major allele, so no position is a variant, `weight_sample_all` is 0, and `classifier.py:306-310` substitutes the haplogroup half for the sample half. Private mutations and errors then cannot lower the score.
- **Evidence:** reviewer-verified (`exp9.py`): the same four 30x BAMs in the checkout report 26-38 "variants vs reference seen by adapter"; with only the `evehap/` package directory on the path they report **0**. Calls were unchanged at 30x complete coverage; I did not measure the effect at low coverage (suspected worse, since nothing can then penalise a wrong node).
- **Fix:** load the reference from package data, match contigs by length or alias, and raise if no reference is available. Run the test suite against a built wheel.

---

### P2-1. Scores are not bit-reproducible, and ties are broken by dictionary order
- **Where:** `classifier.py:189-196` (expected mutations held in a `set` of tuples containing strings), `:273-304` (float sums in set order), `:371-375`.
- **Evidence:** reviewer-verified (`exp6.py`). The same 60 profiles under six `PYTHONHASHSEED` values on the RSRS tree: the haplogroup was stable in 60/60, the confidence differed in the last digits in 20/60. Two CLI runs with identical arguments gave JSON with different `alternative_haplogroups` scores (`0.9764997831773332` against `...333`). Whether an exact tie can flip the top call between runs: suspected possible, not observed in 120 samples. Exact ties otherwise resolve to XML order, parent first.
- **Fix:** iterate in sorted order, round scores before comparing, and define the tie rule (the common ancestor).

### P2-2. Method selection and search are not what the documentation says
- `classifier.py:656` sets `HIGH_COVERAGE_THRESHOLD = 0.0`, so `auto` always uses Kulczynski. README:14-16 and :276-280, SPEC.md:509-510, and the docstrings at `classifier.py:3-7, :706-708` describe a switch at 80 % coverage.
- The search actually used is exhaustive (`:747`), so the best-scoring node under the score is never missed. `score_with_pruning` (`:377-492`) is greedy with an early stop after 500 nodes and can miss it; it is dead code in the CLI path but remains the default of `score_all` (`:332`).
- `--top-n` is accepted and ignored (`cli.py:232`); four alternatives are always returned (`classifier.py:766`).
- Evidence: reviewer-verified by reading. Fix: delete the dead paths and correct the documents.

### P2-3. The tests do not pin any statistical behaviour
- No test asserts the haplogroup returned for a real-tree sample. The only haplogroup assertions on classifier output are on a five-node toy tree (`tests/test_core/test_classifier.py:224, :247`).
- Assertions that cannot fail: `assert result.confidence >= 0.0` (`test_classifier.py:367`), `assert result.uncovered_count >= 0` (`:262`), `assert after >= 0` (`tests/test_damage_filter.py:254`), `assert mut.weight >= 0` (`test_phylotree.py:251`), and about 25 `isinstance`/`is not None` checks.
- The three "coverage confidence adjustment" tests (`test_classifier.py:349-410`) assert the coverage fraction they constructed, not the confidence; the comment reads "we can't test exact value".
- Score tests use bands (`> 0.8`, `< 0.3`, `0.3 < score < 0.9`, `:89, :110, :133`) on a tree with no weights file entries, so the weighting is not exercised.
- 20 tests skip for missing `/home/a/...` data, including every VCF adapter test and both damage-estimation tests. The VCF adapter has 20 % line coverage.
- No test uses mocks, so nothing patches in the thing under test.
- Fix: add the simulation as tests (perfect-data recovery >= 99 % on both trees; no descendant or other-branch calls at 50 % breadth after P0-1; the four VCF cases of P0-5; damaged-BAM estimator within its interval on both strands).

### P2-4. Stated figures that do not match the repository
- SPEC.md:27 and :698, :765: "test-driven with >90 % coverage". Measured: **62 %** total (`pytest --cov=evehap`): `vcf.py` 20 %, `cli.py` 30 %, `bam.py` 49 %, `reference.py` 0 %.
- `cli.py:746`: node counts printed as "~5400" for RSRS and "~2400" for rCRS. Actual: 5,435 and 6,380.
- README:17 and `cli.py:768`: mitoLeaf "6400+ haplogroups" (not checked; the bundled rCRS tree already has 6,380).
- `classifier.py:395-396`: "typically scores 50-200 haplogroups ... 10-100x speedup", with no measurement and on a path that is not used.
- `output/result.py:3`: the module docstring still says "Stub module - to be implemented".
- TSV `depth` prints the unrounded float (`1.2164468580294803`).

---

## Features for honest reporting

1. **A call status and an evidence block** in every output row: `status` (`called` / `resolved_to_ancestor` / `no_call`), sites expected, observed, derived and ancestral on the path and on the terminal branch, number of tied nodes, and the clade the tied nodes share.
2. **A back-off rule with user-set thresholds** (`--min-terminal-observed`, `--min-path-observed-fraction`), defaulting to the rule in the decision section.
3. **A likelihood-based clade posterior** if a probability is wanted: per-site likelihood from read counts with an error term and a damage term, posterior summed over subtrees, and a reliability diagram shipped with the release.
4. **The simulation harness as part of the repository** (`exp1.py`, `exp3.py` are a starting point), run in CI, with its tables regenerated at each release.
5. **Heteroplasmy and contamination summary:** number of sites with a minor allele above threshold at adequate depth, and whether the minor alleles themselves form a haplogroup.

## Not covered

- Real data of any kind (none is available here), including the claimed agreement with Haplogrep3. I did not run Haplogrep3 or read its source; statements about its behaviour are marked suspected.
- The microarray adapter and rsID handling (only its coverage figure), the FASTQ adapter, CRAM input, the mitoLeaf JSON tree, and the Nextflow/Snakemake pipelines.
- FASTA input with indels or large N tracts (only substitution-only genomes were tested: 148/150 exact).
- The effect of P1-9 at low coverage, and the size of the indel effect in P1-2 on real BAMs.
- Population-weighted accuracy: truth nodes were drawn uniformly from the tree.
