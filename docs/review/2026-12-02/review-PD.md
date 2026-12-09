# eveHap review: algorithmic and implementation correctness (reviewer PD)

Repo state reviewed: `main` @ 01b3117 (v0.1.1). Repository not modified; this report is the only file added.
All scratch scripts, synthetic inputs and raw outputs are in
`/private/tmp/claude-501/-Users-alaina-projects-eveHap/7ef170e9-8609-4f79-aa17-5081311a65fa/scratchpad/PD/` (called `PD/` below).

## Environment and method

- macOS, 16 cores, 68.7 GB RAM; Python 3.12.12; pysam 0.24.1; biopython 1.88; click 8.5.1; the repo's `.venv` (editable install). The machine was heavily loaded by other jobs during the review (load average above 400), so wall times are upper bounds; user-CPU times are given where they matter.
- A second install was made from a real wheel: `git archive HEAD | tar -x -C PD/wheelsrc; uv build --wheel --offline` gives `PD/wheelhouse/evehap-0.1.1-py3-none-any.whl`, unpacked to `PD/wheelsite` and put first on `PYTHONPATH`. This is what a `pip install evehap` user runs.
- Synthetic truth (`PD/synth.py`): the bundled XML trees are parsed independently of `evehap.core.phylotree`. For a node, the haplotype is the root sequence (rCRS for `tree-rcrs.xml`; RSRS from phylotree.org for `tree-rsrs.xml`) with every mutation on the root-to-node path applied in order: substitutions, back mutations (`!`), deletions, insertions. Check on the model: the RSRS-tree haplotype of `H2a2a1` reproduces rCRS at 51 of the 52 rCRS/RSRS differences (16519 is the exception). Every node has a distinct haplotype in both trees (6,380 and 5,435), so exact recovery is possible in principle for every node.
- From each haplotype: FASTA (full sequence with indels), VCF (bgzip + tabix, haploid GT, indels anchored at the tree's coordinates), HSD (range `1-16569`), BAM (perfect 100 bp reads every 10 bp, both strands, indels in CIGAR, about 10x), 23andMe-style file (3,000 random tree positions).
- Classification mirrors `evehap/cli.py` (`TREE_TYPES`, `get_adapter`, `Classifier(tree, reference=..., weights_path=...)`); spot checks confirm the CLI gives the same calls.
- samtools/bcftools are not installed; pysam was used for bgzip, tabix, sort, index, CRAM.

## Counts

| Priority | Count |
|---|---|
| P0 (wrong result, or silent failure presented as success) | 9 |
| P1 (crash, misleading output, broken docs/workflow/release) | 12 |
| P2 (quality, structure, performance, tests) | 9 |

## Exact-recovery rates on noiseless synthetic samples

`python PD/proptest.py <tree> <format> <N> 1 [method]` (N=0 means every node). Raw rows in `PD/prop_*.tsv`. "Wrong, high" = wrong call reported with `quality=high`.

| Tree | Input | n | Exact | Ancestor | Descendant | Other | Wrong, high |
|---|---|---|---|---|---|---|---|
| rcrs | VCF (indexed) | 6,380 (all) | **98.9%** | 61 | 10 | 0 | 68 |
| rsrs | VCF (indexed) | 5,435 (all) | **95.4%** | 207 | 25 | 20 | 144 |
| rcrs | FASTA | 1,000 | 98.0% | 19 | 1 | 0 | 18 |
| rsrs | FASTA | 1,000 | 96.1% | 36 | 1 | 2 | 23 |
| rcrs | BAM, editable install | 600 | 99.2% | 5 | 0 | 0 | 5 |
| rsrs | BAM, editable install | 600 | 97.7% | 12 | 1 | 1 | 7 |
| rcrs | BAM, **wheel install** | 300 | **72.0%** | 54 | 0 | 30 | 84 |
| rcrs | HSD | 6,380 (all) | **54.2%** | 3 | 2,647 | 271 | 2,920 |
| rsrs | HSD | 5,435 (all) | **53.9%** | 9 | 2,143 | 351 | 1,548 |
| rcrs | 23andMe-style, all IDs `rs*` | 1,000 | 77.4% | 5 | 134 | 87 | 153 |
| rsrs | 23andMe-style, all IDs `rs*` | 1,000 | 73.3% | 13 | 153 | 101 | 98 |
| rcrs | 23andMe-style, `i*` IDs except 159 dbSNP sites | 1,000 | **35.1%** | 1 | 221 | 427 | 639 |
| rsrs | 23andMe-style, `i*` IDs except 159 dbSNP sites | 1,000 | **27.1%** | 2 | 185 | 542 | 526 |
| rcrs | VCF, `--method traversal` | 1,000 | **13.0%** | 3 | 0 | 867 | 797 |
| rsrs | VCF, `--method traversal` | 1,000 | **3.5%** | 965 | 0 | 0 | 0 |
| rcrs | BAM, `--method traversal` | 300 | 14.3% | 7 | 0 | 250 | 95 |
| rsrs | BAM, `--method traversal` | 300 | 62.0% | 77 | 5 | 32 | 1 |

The Kulczynski core is sound on full-coverage data (VCF, FASTA, BAM in the developer install). Almost every miss there traces to tree parsing (P0-6). The other rows are the P0 findings below.

Misses for VCF on the rCRS tree (71): 57 nodes defined only by back mutations (parent returned), 13 involving insertions, 1 substitution case (`A2v1` called `A2v1+152`). RSRS tree (252): 201 back-mutation-only nodes, 27 back mutation plus substitution (17 land on another branch, e.g. `H+195!` called `H4b1`), 17 involving insertions, 7 substitution cases.

## Findings

Evidence: **reviewer-verified** = I ran it, command and output given; **suspected** = from reading.

### P0-1. BAM/CRAM calls differ between the developer checkout and a pip-installed wheel; the wheel gives wrong calls with confidence 1.0
- `evehap/adapters/bam.py:21-22, 28-39, 376-389, 427-451`; `evehap/data/reference/rCRS.fasta` (header `>rCRS`)
- The bundled reference's contig is named `rCRS`. `_get_reference_sequence` looks for the BAM contig name (`chrM`/`MT`) in it, finds nothing and returns `None`. The fallback `_load_rcrs_sequence` reads `Path(__file__).parent.parent.parent / "data/reference/rCRS.fasta"`, which is the repository-root `data/` directory. It exists in a git checkout, but not in a wheel (`package-data` ships `evehap/data/` only). In a wheel install the fallback is an empty string, so line 387 sets `ref_allele` to the sample's own major allele. No position is ever a variant, `weight_sample_all` is 0, the sample-weight term collapses to the haplogroup-weight term (`classifier.py:306-310`), and a shallow node wins with score 1.0.
- Measured, same file, same command:
  ```
  $ evehap classify eq/u5.bam --tree-type rcrs -q                       # editable install
  u5  U5b1b1a  0.9892  high  0.9999  9.97  kulczynski  LOW_DEPTH
  $ PYTHONPATH=PD/wheelsite python -m evehap.cli classify eq/u5.bam eq/u5_MT.cram --tree-type rcrs -q
  u5     U  1.0000  high  0.9999  9.97  kulczynski  LOW_DEPTH
  u5_MT  U  1.0000  high  0.9999  9.97  kulczynski  LOW_DEPTH
  ```
  Over 300 random rCRS-tree nodes (`PD/wheelrun/prop_rcrs_bam_auto.tsv`): editable install 297 exact; wheel 216 exact, 84 different calls, all `quality=high` (truth `L3e3'4` gives `H2a2` 1.0; truth `K1a7*` gives `H2`; truth `D4m1` gives `R`). `evehap info` on the wheel reports `Variants from reference: 0` for the same BAM (27 in the checkout).
- `--reference data/reference/rCRS_chrM.fasta` repairs a `chrM` BAM but not an `MT` BAM (still `U 1.0000`), because the lookup is by exact contig name.
- Evidence: reviewer-verified.
- Fix: load the reference once from package data (`importlib.resources`), take the first (only) sequence regardless of its name, and pass it to every adapter. Delete the `parent.parent.parent / "data"` paths (`bam.py:21`, `core/reference.py:19`). Never fall back to "major allele as reference": raise. Add a CI job that installs the built wheel in a clean directory and runs a BAM, VCF and FASTA classification with known answers.

### P0-2. A VCF that cannot be fetched (no index, plain `.vcf`, unrecognised contig name, unindexed BCF) is silently treated as "all reference" and classified
- `evehap/adapters/vcf.py:141-142, 235-237, 306-327`
- `vcf.fetch(mt_contig)` raises `ValueError` when the file has no index or the contig is unknown. `except ValueError: pass` (comment: "Contig not in VCF, all reference") discards it. The profile is empty, `assumes_full_coverage=True` reports coverage 1.0, and the classifier scores the rCRS itself.
- Measured (all are the same 27-variant U5b1b1a sample; exit code 0 each time):
  ```
  eq/u5.vcf.gz (bgzip+tbi, MT)        u5  U5b1b1a  0.9930  high  1.0000
  eq/u5_plain.vcf (uncompressed)       u5  H77      0.0713  low   1.0000
  eq/u5_noidx.vcf.gz (no .tbi)         u5  H77      0.0713  low   1.0000
  eq/u5_crlf.vcf (CRLF, uncompressed)  u5  H77      0.0713  low   1.0000
  eq/u5_odd.vcf.gz (contig chrMito)    u5  H77      0.0713  low   1.0000
  eq/u5_nc.vcf.gz (contig NC_012920)   u5  H77      0.0713  low   1.0000
  eq/u5.bcf --format vcf (no .csi)     u5  H77      0.0713  low   1.0000
  ```
  The README lists `.vcf` as a supported extension. `evehap info eq/u5_plain.vcf` prints `Positions covered: 0`, `Coverage: 100.0%`, `Variants from reference: 0`.
- The same `except` also swallows any `ValueError` raised inside the loop (for example `AlleleObservation` rejecting a position above 16569 at `profile.py:42`), which silently truncates the remaining records. Suspected; in my test the bad record was last.
- Evidence: reviewer-verified.
- Fix: iterate the file without `fetch` when there is no index and filter on `record.chrom`; match contigs against a normalised alias set; raise a clear error when no mtDNA contig is present or when zero records were read for the sample. Remove the blanket `except ValueError`.

### P0-3. HSD input: 54% exact recovery; the rest are over-calls or wrong branches, nearly all reported `quality=high`, confidence 0.30
- `evehap/adapters/hsd.py:199, 283-286, 326`; `evehap/core/classifier.py:273-290, 316-318, 813-818, 894-905`; `evehap/cli.py:177-178`
- The adapter emits observations only at variant positions (the Range column is parsed and dropped; `fill_reference` exists but the CLI never sets it). The scorer counts an expected mutation only if its position is observed, so mutations the sample lacks are not counted against a haplogroup. Every descendant of the true node whose extra mutations fall at unobserved positions scores the same, and the depth tie-break (`classifier.py:323-326, 373`) then picks the deepest.
- Measured: all 6,380 rCRS-tree nodes: 3,459 exact, 2,647 descendants of the truth (up to 23 levels deeper), 271 other branch or sibling, 2,920 wrong with `quality=high`. RSRS tree: 2,932 of 5,435 exact. Every row has confidence 0.29-0.30 and `LOW_COVERAGE` whether right or wrong (5,725 of 6,380 rows are exactly 0.3000).
  ```
  $ evehap classify eq/u5.hsd --tree-type rcrs -q
  u5  U5b1b1a1a1  0.3000  high  0.0016  kulczynski  LOW_COVERAGE        # truth U5b1b1a
  $ evehap classify mech/B4.hsd --tree-type rcrs -q
  B4  B2l*  0.3000  high ...                                            # truth B4
  $ printf 's1\t1-16569\t?\t73G\tfoo\t99999T\t0A\n' > weird.hsd; evehap classify weird.hsd --tree-type rcrs -q
  s1  L0a2c  0.3000  high  0.0001  kulczynski  LOW_COVERAGE             # one variant; three unparseable tokens dropped silently
  ```
- `quality` is computed from the unadjusted score and `confidence` from the coverage-adjusted score, which is how "high" and 0.30 appear together.
- Evidence: reviewer-verified.
- Fix: honour the Range column: mark every position in the range as observed with the reference allele unless a polymorphism says otherwise (this is what HSD means). Derive quality and confidence from the same number. Report unparseable polymorphisms as an error.

### P0-4. Multi-sample VCF, HSD and FASTA: only the first sample is classified, with no warning; `--sample-id` is ignored for HSD
- `evehap/adapters/vcf.py:115-116`; `evehap/adapters/hsd.py:179-180`; `evehap/adapters/fasta.py:412-417`; `evehap/cli.py:154-182, 360-363`
- There is no multi-sample path. `get_adapter` passes `sample_id` only to `VCFAdapter`; `HSDAdapter.extract_profile` takes `sample_id` as a keyword that the CLI never supplies; `FASTAAdapter.sequence_index` is never set.
- Measured (five samples per file: u5, H1a, L3e1, B4a1a1, M7b1a1):
  ```
  $ evehap classify eq/multi.vcf.gz --tree-type rcrs -q       -> 1 row: u5      U5b1b1a
  $ evehap classify eq/multi_rev.vcf.gz --tree-type rcrs -q   -> 1 row: M7b1a1  M7b1a1
  $ evehap classify eq/multi.fasta --tree-type rcrs -q        -> 1 row: u5
  $ evehap classify eq/multi.hsd --tree-type rcrs -q          -> 1 row: u5
  $ evehap classify eq/multi.hsd --tree-type rcrs -q --sample-id L3e1   -> u5  U5b1b1a1a1   (option ignored)
  ```
  Exit code 0 in every case. A user who runs a 2,504-sample 1000 Genomes VCF gets one row.
- Duplicate IDs in HSD and FASTA overwrite each other silently (`hsd.py:342`, `fasta.py:443`).
- Evidence: reviewer-verified.
- Fix: classify every sample by default (iterate samples/records; one row each), keep `--sample-id` as a filter for all three formats, and error on duplicates.

### P0-5. `--damage-filter` does nothing
- `evehap/cli.py:225, 333, 363`; `evehap/core/classifier.py:716-718`; `evehap/core/damage.py:160-161`; `evehap/adapters/bam.py:184`
- The CLI builds a `DamageFilter` and gives it to `Classifier`, which calls `filter_profile(profile)`. That returns the profile unchanged unless `remove_potential_damage=True`, which nothing passes. The read-level filter in `BAMAdapter.extract_profile(damage_filter=...)` is never reached because the CLI calls `adapter.extract_profile(input_file)` with no filter. `damage_filtered` in the JSON is always `false`.
- Measured: `evehap classify tests/fixtures/ERR1341839.chrM.bam --tree-type rsrs -q --output-format json` with and without `--damage-filter`: `cmp` reports identical files (same for ERR1341819). `evehap damage` on the same BAM reports "C→T rate at 5' end: 13.89% ... Damage patterns suggest ANCIENT DNA. Consider using --damage-filter when classifying".
- If the profile-level filter were enabled as written it would delete every C→T and G→A variant from the profile (about half of all mtDNA transitions), not only read-end ones.
- Evidence: reviewer-verified (no-op); the second point is from reading.
- Fix: pass the filter to `BAMAdapter.extract_profile` so it works at read level; set `damage_filtered`; reject `--damage-filter` for non-BAM input. Add a test with a synthetic BAM that has terminal C→T on a diagnostic site and assert the call changes.

### P0-6. Tree parsing drops or mis-reads 6-10% of mutations: all back mutations, heteroplasmy codes and bare positions are discarded; insertions match the reference base; multi-base deletions depend on alignment
- `evehap/core/phylotree.py:18, 35-38, 41-50, 53-63, 66, 292-294, 396-398`; `evehap/core/classifier.py:186-197`; `evehap/adapters/vcf.py:213-228`; `evehap/adapters/fasta.py:246-248`
- Counts (`python PD/treestats.py`):

  | Notation | tree-rcrs.xml (17,590 polys) | tree-rsrs.xml (13,384) | mitoLeaf tree.json (18,114) | What the parser does |
  |---|---|---|---|---|
  | `73G` | 16,429 | 11,801 | 16,397 | kept; ancestral always `"N"` because `RCRS_REFERENCE` is an empty dict |
  | `152C!`, `182T!!` (back mutation) | 623 | 1,179 | n/a | **dropped**: the code tests `startswith("!")`, the data has a trailing `!`, the regex then fails and `except ValueError: pass` hides it |
  | `A263` (mitoLeaf back mutation) | n/a | n/a | 688 | **dropped** |
  | `8281-` (mitoLeaf deletion) | n/a | n/a | 339 | **dropped** |
  | `16172Y`, `16241R`, other IUPAC | 15 | 0 | 457 | dropped |
  | `8289` (bare position) | 28 | 0 | 0 | dropped |
  | `249d` | 331 | 271 | 0 | kept as `(pos, "-")`; `522-523d` keeps the first position only |
  | `42.1G`, `5899.XC`, `315.1c` | 161 | 130 | 231 | kept as `(pos, "G")`, `(pos, "XC")`, `(pos, "1c")`; `15944.1T!` loses its `!` |
  | **Total dropped** | **666 (3.8%)** | **1,179 (8.8%)** | **1,484 (8.2%)** | |

  `is_backmutation` is never true for any node of either bundled tree, so the back-mutation branch of `_get_expected_positions` is dead. 57 rCRS-tree nodes and 215 RSRS-tree nodes have polys in the XML and none after parsing.
- Consequences measured:
  - Back-mutation nodes cannot be called and the forward mutation stays "expected" in the whole subtree: 57 of the 71 rCRS VCF misses and 201 of the 252 RSRS misses, reported `high`. A noiseless `U5b1b1a` sample lists `16192T` under `missing_mutations` (the path contains `16192T` then `16192T!`).
  - An insertion `P.1X` is stored as "allele X at P". When X equals the reference base at P the child node is "found" in every sample: truth `C4` gives `C4a'b'c` (`2232.1A`), `C5` gives `C5b` (`1719.1G`), `H1c` gives `H1c15` (`12310.1A`), all 1.0000 `high`. When X differs (`42.1G`, `5899.XC`, `960.XC`) the node can never be found: `H1a3a2` gives `H1a3a`, `U5a2b1` gives `U5a2b`. The HSD adapter stores insertions as `"+C"`, which never matches either.
  - The 9-bp deletion is matched only at 8281-8289. A left-normalised VCF (deletion at 8272-8280, what `bcftools norm` writes) or a FASTA (the aligner puts the gap at 8271-8279) misses it:
    ```
    mech/B4_lit.vcf.gz       -> B4        1.0000 high   '-' at 8281..8289
    mech/B4_leftnorm.vcf.gz  -> R+16189   0.9444 high   '-' at 8272..8280
    mech/B4.fasta            -> R+16189   0.9586 high   '-' at 8271..8279
    mech/B4.bam              -> B4        1.0000 high   no '-' alleles (count_coverage ignores deletions)
    ```
  - Weights: insertions are looked up as `f"{pos}{derived}"` (`"42G"`, not `"42.1G"`), so 160 (rcrs) and 129 (rsrs) mutations get the default 5.0, or the weight of an unrelated substitution if one has that key. `Mutation.weight`, filled by `Phylotree.load(tree, weights)`, is never read anywhere in the package.
- Evidence: reviewer-verified.
- Fix: parse into typed mutations (substitution / insertion / deletion / back mutation, with the resulting state), build each node's expected state by replaying the path, and fail loudly on any notation the parser does not recognise (print the count). Compare indels by normalised representation (left-align both the tree's and the sample's against the reference). Keep a test that asserts zero dropped mutations for each bundled tree.

### P0-7. `--method traversal` returns wrong haplogroups on noiseless data
- `evehap/core/classifier.py:549-641, 656`; README line 42 recommends `--damage-filter --method traversal` for ancient DNA
- Greedy descent picks the child with the best derived/ancestral ratio; a child with one matching mutation and none tested otherwise wins, and VCF profiles (variants only) leave almost every branch "uncovered".
- Measured: exact recovery 13.0% (rcrs VCF, 797 of 870 wrong calls `high`), 3.5% (rsrs VCF; 965 of 1,000 stop at an ancestor, 958 of them at `mtMRCA`), 14.3% (rcrs BAM), 62.0% (rsrs BAM).
  ```
  $ evehap classify eq/u5.bam eq/u5.vcf.gz --tree-type rcrs -q --method traversal
  u5  H2a2a1g  1.0000  high  traversal        # truth U5b1b1a
  u5  H2a2a1g  1.0000  high  traversal
  $ evehap classify eq/u5.vcf.gz --tree-type rsrs -q --method traversal
  u5  mtMRCA   0.0000  low   traversal
  ```
  The class comment at `classifier.py:652-655` already says traversal "returns wrong haplogroup" on rCRS trees.
- `--method auto` always selects Kulczynski (`HIGH_COVERAGE_THRESHOLD = 0.0`); the docstring at line 706 still describes an 80% switch.
- Evidence: reviewer-verified.
- Fix: remove the option (and the README line) until it passes the property test, or mark it experimental and exclude it from documentation.

### P0-8. Consumer-array input: default settings discard most probes and over-call; 27-35% exact with `i*` probe IDs, 73-77% in the best case
- `evehap/adapters/microarray.py:31, 209, 214, 248`; `evehap/cli.py:179-180`; `evehap/core/classifier.py:316-318`
- `rsid_only=True` is the default and the CLI cannot change it, so every probe whose ID does not start with `rs` is dropped. In my synthetic chip with 3,000 tree positions plus the 159 positions in `data/dbsnp/mtdna_rsids.tsv`, only the 159 survive (coverage 0.96%). The sparse-data scoring has the same over-call behaviour as P0-3.
- Measured: with `i*` IDs: rcrs 351 of 1,000 exact, 639 wrong calls with `quality=high`; rsrs 271 of 1,000. With every ID written as `rs*` (3,000 positions used): 77.4% and 73.3%. Example: truth `U5b1b1a` gives `U5b1b1a1a1 0.2851 high` (`i*`) and `U5b1b1a1 0.4574 high` (`rs*`).
- Also measured: a file whose chromosome column is `chrM` gives `unknown 0.0000` (`chrom.upper()` is compared with a set containing mixed-case `"chrM"`, line 209).
- Suspected: line 299 `if allele in "ACGT"` is a substring test, so an empty allele or `"AC"` passes; the build-36 "-1 above position 310" shift (lines 222-225) is applied on a text match of the header.
- How many mtDNA probes on real 23andMe chips carry `i*` IDs was not measured here; no real array file was available.
- Evidence: reviewer-verified on synthetic files.
- Fix: use every probe by position (the rsID is irrelevant to an mtDNA call), expose nothing that silently drops data, and apply the P0-3 scoring fix. Return a clade-level call (deepest node whose path is fully supported) rather than the deepest tied descendant.

### P0-9. FASTA: a partial, short or non-mtDNA sequence is aligned end to end, the gaps are recorded as deletions, and coverage is reported as 99.9%
- `evehap/adapters/fasta.py:133-134, 140-201, 246-248`
- Any length mismatch triggers a global alignment against the 16,569-bp reference. Every reference position opposite a gap becomes an observation with allele `"-"`, which counts as covered.
- Measured (truth `U5b1b1a` where applicable; exit 0 in each case):
  ```
  bad/half.fasta    (first 8,000 bp)        half  B4'5     0.6098  low  0.9999
  bad/short.fasta   (12 bp, 4 of them N)    s     H27e     0.2298  low  0.9997
  bad/protein.fasta (34 aa)                 p     H27e     0.2298  low  0.9992  HETEROPLASMY
  bad/rot.fasta     (same genome, start rotated to 8001)  rot  H2a2a1g  0.5069  low  0.9999
  bad/rc.fasta      (reverse complement)    exit 1: "number of optimal alignments is larger than 9223372036854775807"
  ```
  A control-region-only FASTA (a common mtDNA product) falls in the first case. Quality is `low`, but the coverage column says the genome was fully observed and a specific haplogroup is printed.
- IUPAC codes: an ambiguous base is split equally and `major_allele` takes the alphabetically first (`profile.py:60-62`), so `R` at a G-defining site is read as `A`. Measured on `bad/iupac.fasta` (73R): call unchanged, confidence 0.989 to 0.975, `HETEROPLASMY` warning.
- Evidence: reviewer-verified.
- Fix: treat terminal gaps and long internal gaps as not covered; report true covered length; refuse sequences that align over less than a stated fraction or identity; try the reverse complement and a rotation before failing; treat ambiguity codes as missing for classification.

### P1-1. VCF genotypes: low-fraction alleles are called as full variants, missing genotypes become reference, FILTER and depth are ignored
- `evehap/adapters/vcf.py:151-152, 159-187, 268-276`
- Only ALT alleles are written to `alleles`, so a 2% allele is the only allele at its position and therefore the major one. `./.` is skipped, and a skipped position is later read as reference because `assumes_full_coverage=True`.
- Measured (27 U5b1b1a sites each):
  ```
  bad/lowaf.vcf.gz    GT 0/1, AD 980,20, DP 1000   -> U5b1b1a  0.9930  high   (no HETEROPLASMY warning)
  bad/filtered.vcf.gz FILTER=LowQual, QUAL 3, DP 2 -> U5b1b1a  0.9930  high   LOW_DEPTH
  bad/missing.vcf.gz  GT ./. at every site         -> H77      0.0713  low    coverage 1.0000
  ```
- Evidence: reviewer-verified.
- Fix: include the reference allele with its AD fraction, call the major allele, flag heteroplasmy above a threshold; treat `./.` as not covered; skip non-PASS records unless asked.

### P1-2. The reference haplotype itself cannot be called on the rCRS tree; an empty variant set gives `H77`
- `evehap/core/classifier.py:251-252`
- `H2a2a1` (the rCRS) has no expected mutations, so `score()` returns 0.0 for it. With no variants the best remaining node is whichever has the smallest penalty.
- Measured: `mech/rcrs_exact.fasta` (the bundled rCRS sequence) and the synthetic `H2a2a1` VCF both give `H77 0.071 low` with `--tree-type rcrs`; `--tree-type rsrs` gives `H2a2a1 0.958 high`. This is also the value every failure in P0-2 produces.
- Evidence: reviewer-verified.
- Fix: score a node with an empty expected set by the sample's unexplained-variant weight (1.0 when the sample has none).

### P1-3. The wheel omits `rCRS.fasta.fai`; every command fails when site-packages is read-only
- `pyproject.toml:61-66` (`data/reference/*.fasta` only); `evehap/cli.py:326`
- Measured: the wheel lists `evehap/data/reference/rCRS.fasta` and no `.fai`. First run writes the index into site-packages. With that directory read-only:
  ```
  [E::fai_build3_core] Failed to open FASTA index .../evehap/data/reference/rCRS.fasta.fai : Permission denied
  Error loading reference: error when opening file `.../rCRS.fasta`      exit 1
  ```
  This is the normal situation in a container, a system-wide install or a shared conda environment.
- Evidence: reviewer-verified.
- Fix: read the 16.5 kb reference with plain Python (no index needed), or ship the `.fai`.

### P1-4. Damage estimation misses damage on reverse-strand reads, reports 0% when MD tags are absent, and hides all errors
- `evehap/core/damage.py:255-256, 277-278, 292-295, 315-336, 341-342`; `evehap/cli.py:464-489`
- (a) BAM stores reverse-strand reads in reference orientation. Their 5' deamination appears as G→A at the right-hand end. The code flips the end for reverse reads but still looks for C→T there, so it tests the wrong substitution at the wrong end. (b) `get_aligned_pairs(with_seq=True)` needs MD tags; without them the exception is caught and the read is counted as analysed with no damage. (c) A missing or unreadable file, or a missing contig, returns empty stats.
- Measured (`PD/dmg/`, 653 reads each, every terminal C deaminated):
  ```
  fwd_damage.bam       forward reads, C→T at first base     C→T 29.15%   G→A 0.00%
  rev_damage.bam       reverse reads, same damage           C→T  0.00%   G→A 0.00%   "consistent with modern DNA"
  fwd_damage_noMD.bam  as the first, MD tags removed        C→T  0.00%   G→A 0.00%   "consistent with modern DNA"
  $ evehap damage bad/garbage.bam; echo $?      -> "Reads analyzed: 0 ... consistent with modern DNA", 0
  $ evehap damage eq/u5.fasta; echo $?          -> same, 0
  ```
  `DamageFilter.should_filter` (`damage.py:111-131`) has the same strand logic.
- Evidence: reviewer-verified.
- Fix: work in reference orientation: C→T within N bases of the read's left end on forward reads, G→A within N of the right end on reverse reads (and the mirror for the 3' signal). Compare against the reference FASTA instead of MD. Exit non-zero with a message when no reads were analysed or the file cannot be opened.

### P1-5. Every documented `classify` example fails; the program prints examples that fail; version strings disagree
- `README.md:33-46, 88-95`; `pipelines/snakemake/Snakefile:94-95`; `pipelines/nextflow/main.nf:96-97`; `evehap/cli.py:186, 723-727, 733, 766-772`; `evehap/__init__.py:3`
- `--tree-type` is required, and `--tree` accepts only a path. The README, both pipelines and `evehap version` use `--tree rsrs --reference rcrs` with no `--tree-type`.
- Measured:
  ```
  $ evehap classify eq/u5.bam --tree rsrs --reference rcrs      -> "Error: Missing option '--tree-type'", exit 2
  $ evehap classify eq/u5.bam --tree-type rcrs --tree rsrs      -> "Error: Tree file not found: rsrs", exit 1
  $ evehap download --list                                      -> "Error: Missing option '--outdir'", exit 2
  $ evehap --version                                            -> evehap, version 0.1.0
  $ python -c "import evehap, importlib.metadata as m; print(evehap.__version__, m.version('evehap'))"   -> 0.1.0 0.1.1
  ```
  `evehap version` also prints "~2400 haplogroups" for the rCRS tree; the loader reports 6,381.
- With `--tree some.json` the banner still says "Tree type: rcrs (rCRS-rooted phylotree ...)" and the weights of the chosen `--tree-type` are applied to the custom tree.
- Evidence: reviewer-verified.
- Fix: one source for the version (`importlib.metadata`); make `--tree-type` default to `rcrs` or accept the old spellings; generate the README examples from a tested script.

### P1-6. The README's Python API gives a different answer from the CLI for the same file
- `README.md:240-258`; `evehap/core/classifier.py:48, 263-267`; `validation/run_validation.py:431, 533`
- `Classifier(phylotree)` has no reference, so VCF profiles are scored on variant positions only (the P0-3 behaviour), and `load_mutation_weights(None)` picks `weights-rsrs.txt` first whatever the tree.
- Measured (`eq/u5.vcf.gz`, truth U5b1b1a): CLI `U5b1b1a 0.9930 high`; README-style API with the rCRS tree `U5b1b1a1a1 1.0 high`; with the RSRS tree `U5b1b1a1a1 0.9277 high`.
- `validation/run_validation.py` builds its classifier the same reference-less way, so its accuracy figures are not the CLI's. Which published numbers came from which script: suspected, not traced.
- Evidence: reviewer-verified (API vs CLI).
- Fix: one public entry point (`evehap.classify(path, tree_type=...)`) used by the CLI, the README and validation; make `reference` and `weights_path` come from the tree-type configuration, not from optional arguments.

### P1-7. The validation scripts do not start
- `validation/run_matrix_validation.py:1321, 1411`; `validation/run_validation.py:41`; `pyproject.toml:43-47`
- Measured:
  ```
  $ python validation/run_matrix_validation.py --help
  UnboundLocalError: cannot access local variable 'Path' where it is not associated with a value   (line 1321)
  $ python validation/run_validation.py --help
  ModuleNotFoundError: No module named 'yaml'
  ```
  A function-local `from pathlib import Path` at line 1411 shadows the module import for all of `main()` (ruff F823 reports it). `pyyaml` is not in the `validation` extra. All data paths are `/home/a/mtdna_poc/...` (`validation/config.yaml:42-91`, `run_matrix_validation.py:55-69, 1186-1352`, `scripts/verify_cli.py:28`).
- Evidence: reviewer-verified.
- Fix: delete the inner import, add `pyyaml`, take data locations from arguments or environment, and run `--help` for each script in CI.

### P1-8. Exit codes and error handling hide partial failure; one path gives a traceback
- `evehap/cli.py:355-357, 376-378, 381-383, 387-389, 460-461`

  | Situation | Exit | Output |
  |---|---|---|
  | all inputs classified | 0 | rows |
  | some inputs fail, at least one succeeds (`eq/u5.fasta bad/empty.fasta`) | **0** | row for the good file; "Error: No sequences found" on stderr |
  | unknown extension (`.fas`, `.fasta.gz`, `.bcf`, `.xyz`) | 1 if it was the only input, else **0** | "Warning: Cannot detect format" |
  | every input fails (empty, garbage or truncated BAM/VCF/FASTA, no mtDNA contig, BAM without index, VCF without samples, unknown `--sample-id`) | 1 | "No samples successfully classified" |
  | `garbage.hsd`, `novars.hsd`, all-N FASTA | **0** | row with `unknown 0.0000 low` |
  | `-o /nonexistent/dir/out.tsv` | 1 | **Python traceback** (`FileNotFoundError`), after all classification work |
  | bad `--tree`, bad `--reference` | 1 | clear message |
  | missing input path, missing/invalid option | 2 | click usage |
  | `evehap info` on unreadable or unknown file | **0** | "Error reading file: ..." |
  | `evehap damage` on anything unreadable | **0** | zero rates, "modern DNA" (P1-4) |

- A BAM without an index reports "Failed to count coverage for chrM: fetch called on bamfile without index" (clear enough), but under `-q` only "No samples successfully classified" is shown, for this and every other per-file error. A gzip file forced to FASTA reports "'utf-8' codec can't decode byte 0x8b".
- `except Exception` at `cli.py:316, 328, 376, 460, 504, 712`, `bam.py:178, 447`, `microarray.py:103`, `damage.py:294, 341`.
- Evidence: reviewer-verified (`PD/bad/`, commands in the scratch log).
- Fix: exit non-zero when any input fails (or add `--keep-going` and still exit non-zero); open the output file before classifying; make `info` and `damage` exit 1 on error; print the reason for a failure even with `-q`.

### P1-9. No minimum-evidence rule: six reads, or one variant, produce a terminal haplogroup
- `evehap/core/classifier.py:747-758, 813-818`
- Measured: `tests/fixtures/ERR1341819.chrM.bam` (6 mapped reads, coverage 2.0%) gives `L1c2b1b*1 0.1395 low` on the rCRS tree and `L1c2b1b1 0.1997 low` on the RSRS tree. `ERR1341839` (30 reads, 7.8%) gives `K1a1b1*2` (rcrs) and `H5a2a` (rsrs): different macro-haplogroups from the same file. One HSD variant gives `L0a2c ... high` (P0-3).
- Evidence: reviewer-verified.
- Fix: return the deepest node whose path is supported by observed defining sites, and stop (or return "no call") when fewer than a stated number of defining positions are covered. Print how many defining sites were tested and matched.

### P1-10. Haplogroup names are emitted with trailing spaces (RSRS tree) and `*` suffixes (rCRS tree)
- `evehap/core/phylotree.py:368`; `evehap/data/phylotree/tree-rsrs.xml`, `tree-rcrs.xml`
- Measured: 214 RSRS-tree node names end in a space (`'L3b1a+152C! '`, `'D4h3a+152T!! '`); 154 contain `!`. 945 rCRS-tree names contain `*` (`H1*1`, `L1c2b1b*1`, `C4a1a1a*`). They are written to TSV/JSON verbatim, so joins against PhyloTree or Haplogrep names fail and the two tree types name the same clade differently (`L1c2b1b*1` vs `L1c2b1b1` above). No duplicate names in either tree.
- Evidence: reviewer-verified (`PD/treestats.py`).
- Fix: strip names on load; document the `*` convention or map it to the PhyloTree name in an extra output column.

### P1-11. mitoLeaf JSON, which the README and `download` promote, loses 8% of its mutations in the parser
- `evehap/core/phylotree.py:252-300`; `evehap/cli.py:66-72`
- Measured on the current `tree.json` (6,409 nodes, fetched read-only into `PD/dl/`): 1,484 of 18,114 mutation tokens are dropped (688 back mutations `A263`, 339 deletions `8281-`, 457 IUPAC); 12 lower-case insertions are stored as unmatchable alleles (`"1c"`). The same U5b1b1a sample scores 0.71-0.81 `medium` with this tree against 0.99 `high` with the bundled one.
- Evidence: reviewer-verified.
- Fix: as P0-6; add mitoLeaf's notation to the parser and a fixture test.

### P1-12. BAM adapter: sample ID from the file name, hg19 `chrM` accepted, deletions invisible
- `evehap/adapters/bam.py:116-121, 137-138, 334-345`
- Sample ID is the file stem (`u5_MT.bam` gives `u5_MT`; the `@RG SM` tag `u5` is ignored), so two BAMs of one sample differ and renamed files change IDs. A contig of length 16,571 (hg19 `chrM`, NC_001807) is accepted and classified in shifted coordinates; it fails only if a read covers position 16,570 ("Position 16570 out of range", measured with `bad/hg19chrM_end.bam`). `count_coverage` never reports deletions, so no BAM sample can match a tree deletion. Reads spanning the origin are not handled.
- Evidence: reviewer-verified (ID, 16,571 behaviour, no `-` alleles); the wrong-coordinate consequence for a real hg19 BAM is suspected.
- Fix: use `SM`; require contig length 16,569 or an explicit override; count deletions from CIGAR.

### P2-1. Output is not reproducible across runs: scores differ in the last digits and alternatives change order
- `evehap/core/classifier.py:147, 189-196, 273, 301`
- `expected` is a `set` of `(int, str)` tuples; iteration order depends on string hashing, so float sums differ with `PYTHONHASHSEED`.
- Measured: `for s in 0 1 2 3; do PYTHONHASHSEED=$s evehap classify eq/u5.bam --tree-type rcrs -q --output-format json | md5; done` gives three different digests. Differences: `"confidence": 0.9306916913429811` vs `...812`; alternatives `U5b1b1a2`/`U5b1b1a1` swap places. The top call did not change in 600 samples under three seeds (`PD/det_*.tsv`) or in eight seeds on eight tie-prone inputs, and results are independent of input order within a batch.
- Evidence: reviewer-verified.
- Fix: keep expected mutations in a sorted tuple; sort ties by name; round scores in JSON.

### P2-2. Options and code that have no effect
- Reviewer-verified: `--top-n` (`cli.py:232`; JSON always has 4 alternatives, `classifier.py:766`); `--method auto` equals `kulczynski`; `--sample-id` for HSD; `--damage-filter` (P0-5).
- From reading and coverage (0% or unreachable from the CLI): `core/reference.py` (whole module; `RSRS.fasta` does not exist anywhere in the repo); `KulczynskiScorer.score_with_pruning`; `output/report.py`; `FASTQAdapter` (raises `NotImplementedError`; README does not list FASTQ but the package exports it); `BAMAdapter(adaptive_quality, filter_read_ends, min_depth)`; `HSDAdapter(fill_reference)`; `MicroarrayAdapter(rsid_only=False)`; `FASTAAdapter(sequence_index, force_alignment)`; `Phylotree.hotspots`/`is_hotspot`; `RCRS_REFERENCE`; `Mutation.weight`; `check_for_updates`, `get_resource_path`; `QC_WARNINGS` codes `CONFLICTING_MUTATIONS`, `DAMAGE_DETECTED`, `HOTSPOT_VARIANT`; `HaplogroupResult.damage_stats`.
- `output/result.py` and `output/report.py` still carry "Stub module - to be implemented" docstrings.
- Fix: delete, or wire in with a test.

### P2-3. The sparse-data switch keys on the number of observations, so every VCF is scored as "microarray"
- `evehap/core/classifier.py:316-321`
- `len(profile.observations) < 1000` selects 0.33/0.67 weighting. A VCF profile holds variants only (27 here), a BAM or FASTA profile 16,568. The same sample is scored with different formulas by format: `eq/u5.vcf.gz` 0.9930, `eq/u5.fasta` 0.9892. Across 1,000 rCRS-tree nodes the FASTA and VCF calls differ for 10 (9 of them FASTA indel placement, P0-6); mean absolute confidence difference 0.009.
- Evidence: reviewer-verified.
- Fix: key on `coverage_fraction()`/`assumes_full_coverage`, or drop the special case once P0-3 is fixed.

### P2-4. Format detection is by extension only and narrow
- `evehap/cli.py:128-151`
- `.bcf`, `.fas`, `.fasta.gz`, `.fa.gz`, `.vcf.bgz`, `.sam` are "unknown" (measured for `.bcf`, `.fas`, `.fasta.gz`); any `.txt` or `.csv` is "microarray". `VCFAdapter.can_handle` accepts `.bcf` but nothing calls `can_handle`.
- Fix: sniff magic bytes/first line; use the adapters' `can_handle`.

### P2-5. Tests: 150 pass, but none checks a haplogroup call against the bundled trees
- `pytest -q --cov=evehap`: **150 passed, 20 skipped, 23 deselected; coverage 62%**. By file: `adapters/vcf.py` 20%, `cli.py` 30%, `adapters/bam.py` 49%, `adapters/fasta.py` 54% (alignment path untested), `core/reference.py` 0%, `core/classifier.py` 89%.
- The only haplogroup assertions in the unit suite are on hand-built toy trees (`test_classifier.py:224` `in ("L", "L1")`, `:247`). No test runs `classify` end to end on a real file with an expected answer. `tests/fixtures/*.bam` hold 6 and 30 mapped reads.
- `tests/test_cli.py`: 8 tests touch an empty file named `test.bam`; 5 assert only that the words "invalid value" or "--tree is required" are absent, one body is `pass` (`:97-103`), two check a real rejection. The four "integration" tests are `pass` (`:119-132`).
- Tests that cannot fail: `test_bam.py:182-191, 240-257` (compute variant counts, then assert coverage > 0; the variables are unused, ruff F841), `test_vcf.py:135-139`, and about 30 `isinstance`/`is not None`/`>= 0` assertions.
- Skips: all 20 need files under `/home/a/mtdna_poc/...` or the parent directory of the repo (`tests/conftest.py:11`, `test_hsd.py:91`). The 23 deselected are `@pytest.mark.integration` tests in the unit files, including the BAM extraction tests (`test_bam.py:88-193`).
- `pytest.ini` overrides `[tool.pytest.ini_options]` in `pyproject.toml` (pytest prints "ignoring pytest config in pyproject.toml"). They disagree: `pytest.ini` adds `--ignore=tests/test_integration`, `-m "not integration"` and `-p no:celery`; `pyproject.toml` only comments that integration tests are excluded.
- Fix: commit the `PD/synth.py` generator (or similar) as a fixture factory and assert exact recovery for a seeded sample of nodes per format and tree; assert CLI = API, wheel = editable, multi-sample row counts, and the exit-code table. Delete one of the two pytest configurations.

### P2-6. Lint, types and CI
- `ruff check evehap`: clean. `ruff check evehap tests scripts validation`: 92 errors (38 UP006, 17 UP045, 10 F841, 9 E402, 4 F401, 4 F541, 4 C401, 3 B007, 2 E741, 1 F823; the F823 is the crash in P1-7).
- `black --check evehap`: clean; with `tests scripts validation`: 7 files would be reformatted.
- `mypy evehap/ --ignore-missing-imports` (the CI command) in the dev environment: **15 errors, exit 1** (`vcf.py:193-227` `record.ref` may be `None`; `bam.py:130` kwargs). With pysam absent, as in the CI lint job (`pip install ruff black mypy` only), it reports success, so the type check passes in CI only because pysam is not installed there. mypy 2.4.1 also prints `python_version: Python 3.9 is not supported` for `pyproject.toml:119`.
- `.github/workflows/ci.yml` as written: lint and test jobs should pass (lint covers `evehap/` only; tools unpinned). Coverage is never produced (`pytest` runs without `--cov`, and the Codecov step uploads a `coverage.xml` that does not exist; `fail_ci_if_error: false` hides it). No job installs the built wheel and runs it. Python 3.8 in the matrix was not checked here.
- Fix: install the package in the lint job, pin tool versions, add `--cov --cov-report=xml`, add a wheel smoke test, lint all four directories.

### P2-7. Performance
| Case | Wall | User CPU | Peak RSS |
|---|---|---|---|
| `evehap --version` | 0.05 s | 0.03 s | 26 MB |
| tree load (`Phylotree.load`, rcrs) | 0.06 s | | |
| 1 VCF | 0.29 s | 0.22 s | 63 MB |
| 1 FASTA, same length as rCRS | 0.28 s | 0.26 s | 69 MB |
| 1 FASTA with a 1-bp insertion (alignment path) | **5.7 s** | 2.7 s | **773 MB** |
| 1 BAM, 10x | 0.54 s | 0.32 s | 71 MB |
| 100 VCFs, one invocation | 19.6 s (loaded machine) | 10.4 s | 64 MB |

- Scoring is about 0.16-0.22 s per sample: 6,380 nodes, each recomputing `get_all_expected_mutations()` twice (`classifier.py:324, 365`; 12,759 path walks per sample) and `major_allele` 70,909 times (it sorts on each call). Nothing is quadratic in the number of samples; memory is flat.
- Any FASTA whose length differs from 16,569 (25% of rCRS-tree haplotypes carry an indel; real assemblies usually do) takes the `PairwiseAligner` path: 20 times slower and 770 MB. 100 such files take about 5 minutes of CPU.
- Fix: cache depth and expected weights per node; cache `major_allele`; use a banded or seed-and-extend alignment (or `edlib`/`parasail`) for near-identical 16.5 kb sequences.

### P2-8. Output details
- `-o` files have no trailing newline (`cli.py:385-389`; `xxd` shows the file ends `...LOW_DEPTH`).
- TSV `depth` is unrounded (`9.969398841139546`), and `str(self.mean_depth) if self.mean_depth else ""` prints empty for a depth of 0.0 (`result.py:107`).
- Text format prints "Coverage: 100.0%" for 0.9999 and omits depth and alternatives. TSV omits alternatives and found/missing counts. Fields otherwise agree between TSV and JSON for the same run.
- `LOW_DEPTH` fires at mean depth 9.97 on a perfect 10x BAM; no threshold is configurable.
- `evehap info` on a VCF prints "Positions covered: 27 / Coverage: 100.0%".

### P2-9. `download`
- `evehap/cli.py:492-505, 591-727`: `--outdir` is required even for `--list`; a failed download prints an error and the command still exits 0 with "Downloaded to:"; no checksum or size check; `_get_remote_metadata` swallows every exception; the closing hint prints commands without `--tree-type`. The five URLs answered 200 on 2026-12-02. I did not run the download command.
- Evidence: suspected (read), URLs checked with `curl -I`.

## Determinism and shared state (checked)

- Same hash seed: batch, reversed batch and one-file-per-run give identical TSV rows (`PD/ord1-3.tsv`).
- Different hash seeds: P2-1.
- `KulczynskiScorer._cache` is keyed by node name and is per-classifier; module-level caches (`bam._RCRS_SEQUENCE`, `reference._RCRS_SEQ`) hold only the reference. `VCFAdapter._add_snp_observation` mutates `AlleleObservation.alleles` in place, within one call. No mutable default arguments found.

## Not done

- No real data: 1000 Genomes, HGDP, AADR, real 23andMe/AncestryDNA files and Haplogrep 3 comparisons were unavailable. All accuracy figures above are on noiseless synthetic samples; robustness to private mutations, hotspots, contamination and damage was not measured.
- Python 3.8-3.11 were not run; CI was read, not executed.
- `evehap download` was not executed; `pipelines/` were read for their `evehap` command lines only, not run.
- The RSRS-tree truth model depends on my reading of `!` (an allele equal to the current state is undone, otherwise it is the state reached); a different reading would move a few of the RSRS percentages.
- The damage read-level filter (`BAMAdapter.extract_profile(damage_filter=...)`, `filter_read_ends`, `adaptive_quality`) is unreachable from the CLI and was not exercised beyond the strand analysis in P1-4.
- Scratch directory `PD/tmp/` holds leftover per-sample temp folders from the property runs; they can be deleted.
