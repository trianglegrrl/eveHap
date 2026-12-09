# eveHap review: AI-built code quality (reviewer AI)

Scope: the gap between what the project says it does and what it does. Repo at `01b3117` (tag `v0.1.1`), working tree unmodified (only the pre-existing untracked `.omc/` and `HANDOFF.md`).

Environment: the repo's `.venv` (Python 3.12.12, editable install). Not installed on this machine: `nextflow`, `samtools`, `bcftools`, a Java runtime. `snakemake` 9.27.2 was run through `uvx` with its cache in the scratch directory.

Abbreviations: `$E` = `.venv/bin/evehap`, `$P` = `.venv/bin/python`, `$S` = `/private/tmp/claude-501/-Users-alaina-projects-eveHap/7ef170e9-8609-4f79-aa17-5081311a65fa/scratchpad/AI`.

Synthetic inputs (`$S/syn/`, built by `$S/mksyn.py` and `$S/mkbam.py` from the tool's own rCRS tree and reference): for ten haplogroups (H1a1, U5a1a1, L3e1a, M7b1a1, A2a, J1c2, K1a1b1a, L0a1a, B4a1a1, T2b) a full-length FASTA carrying exactly the path SNPs, the matching VCF (plain and bgzipped+indexed), HSD and 23andMe-style file, 10x BAMs for three of them (clean, and with 30% simulated 5' deamination), and multi-sample VCF/HSD/FASTA files holding all ten.

One disclosure: my first coverage run wrote a `.coverage` file into the repo root (it is git-ignored). I deleted it; later runs wrote nothing to the repo.

## Tool results

| Tool | Result |
|---|---|
| `ruff check evehap` (what CI runs) | All checks passed |
| `ruff check .` | **92 errors** in `tests/`, `validation/`, `scripts/`, including `F823` (a real crash, F15) and 10 `F841` |
| `black --check .` | 7 files would be reformatted (`black --check evehap` passes) |
| `mypy evehap --ignore-missing-imports` | **15 errors in 2 files** (`adapters/vcf.py`, `adapters/bam.py`) with pysam installed. CI's lint job does not install pysam, so it type-checks those calls as `Any`. `pyproject.toml` sets `python_version = "3.9"`, which mypy 2.x rejects |
| `pytest` (default options) | 150 passed, 20 skipped, 23 deselected |
| `pytest tests/test_integration -o addopts=""` | 30 collected, **30 skipped** (data lives under `/home/a/mtdna_poc`) |
| coverage | **62% total**. `cli.py` 30%, `adapters/vcf.py` 20%, `adapters/bam.py` 49%, `core/reference.py` 0% |
| mutation testing (32 mutants, `$S/mutate.py`) | **24 of 32 survived** (F16) |
| self-consistency (1,000 haplogroups per tree, `$S/selfcheck.py`) | Kulczynski: 97.3% (rCRS tree) and 94.6% (RSRS tree) exact. Traversal: **18.2%** and **40.4%** exact (F1) |
| `vulture evehap --min-confidence 60` | about 50 candidates; the confirmed ones are in F25 |
| `snakemake` (README command, real run) | Fails on the first job, exit 1 (F10) |

## Counts

| Priority | Count |
|---|---|
| P0 | 7 |
| P1 | 15 |
| P2 | 9 |

---

## Findings

### P0: wrong results, or silent failure presented as success

#### F1. `--method traversal` is wrong for most samples, with confidence 0.9-1.0
- **Location:** `evehap/core/classifier.py:549-641`; admitted in the comment at `classifier.py:651-656` ("Traversal method has issues with rCRS trees (returns wrong haplogroup)"). Recommended for ancient DNA at `README.md:42`, `README.md:278-280`, `pipelines/snakemake/config.yaml:41`.
- **What happens:** The greedy walk takes the child with the best derived/ancestral ratio on that child's own mutations. On the rCRS-rooted tree the root's children are H2a2a1 sub-clades, so almost every sample walks into the H branch. On the RSRS tree it stops early or takes a wrong sibling. The reported confidence is derived/(derived+ancestral) along the chosen path, so wrong paths score near 1.0.
- **Evidence:** reviewer-verified.
  - `$P $S/selfcheck.py rcrs 1000 traversal`: 18.2% exact, 81.3% different branch, 301 wrong calls with `quality=high`. Examples: `B4c1a2a -> H2a2a1g (conf 1.000, high)`, `L1c2b1 -> H2a2a1g (conf 1.000, high)`.
  - `$P $S/selfcheck.py rsrs 1000 traversal`: 40.4% exact, 45.8% different branch, 11.3% under-call, 363 wrong calls with `quality=high`. Examples: `L2a4 -> H2a2a1g (0.980, high)`, `J1b8 -> H1bm (0.957, high)`.
  - CLI, `$E classify $S/syn/*.fasta --tree-type rcrs --method traversal -q`: 2 of 11 right; `L0a1a -> H2a2a1d 1.0000 high`, `B4a1a1 -> H2a2a1g 1.0000 high`. With `--tree-type rsrs`: 1 of 11 right.
- **Fix:** Remove `traversal` from the CLI choices and the docs until it passes a self-consistency test (at least the Kulczynski level). If it is kept, score whole paths rather than one branch at a time and never emit `quality=high` from a path ratio alone.

#### F2. `--damage-filter` does nothing
- **Location:** `evehap/core/classifier.py:717-718`, `evehap/core/damage.py:160-161`, `evehap/cli.py:333`, `cli.py:360-363`.
- **What happens:** `Classifier.classify` calls `self.damage_filter.filter_profile(profile)`. `filter_profile` has `remove_potential_damage=False` as its default and returns the profile untouched in that case. The CLI never passes the filter to `adapter.extract_profile()`, so the read-level `should_filter` path in `adapters/bam.py:263-272` is unreachable from the command line. `HaplogroupResult.damage_filtered` is never set, so JSON output says `"damage_filtered": false` either way.
- **Evidence:** reviewer-verified. For 5 BAMs (three with 30% simulated deamination, two repo fixtures) and both trees: `PYTHONHASHSEED=0 $E classify X.bam --tree-type T -q --output-format json` with and without `--damage-filter` gives byte-identical files (`cmp`), 10 of 10. Mutants M10 ("Classifier never applies damage filter") and M27 ("CLI discards the flag") both survive the test suite.
- **Fix:** Decide what the flag means (read-end masking in the BAM adapter, or dropping C>T/G>A sites) and wire that one path through `get_adapter`/`extract_profile`. Set `damage_filtered` and report how many observations were removed. Add a CLI test on a damaged BAM that asserts the output changes.

#### F3. An uncompressed or unindexed VCF is classified as the reference sequence, exit 0
- **Location:** `evehap/adapters/vcf.py:142`, `vcf.py:235-237`.
- **What happens:** `vcf.fetch(mt_contig)` needs an index. Without one pysam raises `ValueError`, which the adapter catches under the comment "Contig not in VCF, all reference". The profile comes back empty with `assumes_full_coverage=True`. The same branch hides a VCF whose mtDNA contig has an unexpected name. README lists `.vcf` as a supported extension (`README.md:267`).
- **Evidence:** reviewer-verified. `$E classify $S/syn/*.vcf --tree-type rsrs -q`: all ten samples (A2a, L0a1a, M7b1a1, ...) return `H2a2a1  0.9579  high  coverage 1.0000`, no warning, rc=0. With `--tree-type rcrs` all ten return `H77 0.0713 low`. The bgzipped+indexed copies of the same files are all called correctly.
- **Fix:** Iterate the file when there is no index (`for record in vcf` with a contig check). Raise when the mtDNA contig is absent or no record is read. Never convert an I/O error into "all reference".

#### F4. The published wheel classifies BAMs differently from the checkout the tests run against
- **Location:** `evehap/adapters/bam.py:21-22`, `bam.py:28-39`, `bam.py:298-309`, `bam.py:376-389`, `bam.py:441-451`; same wrong path in `evehap/core/reference.py:19-24`.
- **What happens:** The bundled reference FASTA's contig is named `rCRS`. `_get_reference_sequence` looks for the BAM's contig name (`chrM`, `MT`) in it, fails, and returns `None`. The fallback reads `PACKAGE_DIR/data/reference/rCRS.fasta` where `PACKAGE_DIR` is three `parent`s up, i.e. the repository root, not the package. That file exists in a git checkout and does not exist in an installed wheel. The next fallback sets `ref_allele` to the sample's own major allele, so no position is ever a variant. The sample-weight half of the Kulczynski score then falls back to the haplogroup weight (`classifier.py:306-310`), which changes scores and calls.
- **Evidence:** reviewer-verified. Built the wheel from `git archive HEAD` with `uv build`, unpacked it to `$S/site`, and ran the same inputs through both (`$S/wc.sh`). The PyPI 0.1.1 wheel has the same layout (downloaded to `$S/pypi`, `bam.py:22` identical, no top-level `data/`).

  | Input | Tree | Checkout | Wheel |
  |---|---|---|---|
  | `ERR1341839.chrM.bam` (fixture) | rcrs | K1a1b1*2, 0.1745, low | **C1b5b\*, 0.3000, high** |
  | `ERR1341839.chrM.bam` (fixture) | rsrs | H5a2a, 0.1781, low | **T2f1a1, 0.3000, high** |
  | `J1c2.dmg.bam` (synthetic J1c2) | rsrs | J1c2, 0.9261, high | **L3, 0.9403, high** |
  | `U5a1a1.bam` | rsrs | U5a1a1, 0.9803 | U5a1a1, 0.9601 |

  `evehap info U5a1a1.bam` prints `Variants from reference: 27` in the checkout and `0` in the wheel.
- **Fix:** Load the reference once, from the path the CLI already resolved, by "first/only contig" rather than by the BAM's contig name, and pass the sequence into the adapter. Delete `_load_rcrs_sequence`, both "most common allele as reference proxy" fallbacks and the stray `PACKAGE_DIR` definitions. Add a CI job that installs the built wheel into a clean environment and runs the golden tests there.

#### F5. Every back-mutation in both bundled trees is silently discarded by the parser
- **Location:** `evehap/core/phylotree.py:35-38` (expects a leading `!`), `phylotree.py:66-74`, `phylotree.py:396-398` and `292-294` (`except ValueError: pass`); `evehap/core/classifier.py:190-195` (the back-mutation branch, which is therefore dead).
- **What happens:** The Haplogrep XML writes back-mutations with a trailing `!` (`<poly>152C!</poly>`). The parser strips a leading `!` only, the substitution regex is anchored with `$`, the string fails to parse, and the loader drops it without a message. Polys with IUPAC codes (`NY`, `NR`) and bare positions are dropped the same way. The CLI then reports the tree as loaded.
- **Evidence:** reviewer-verified (`$P $S/polyparse.py`).
  - `tree-rcrs.xml`: 17,590 polys, 626 with `!`, **666 dropped**, 0 parsed as back-mutations.
  - `tree-rsrs.xml`: 13,384 polys, 1,182 with `!`, **1,179 dropped (8.8%)**, 0 parsed as back-mutations.
  - Effect on perfect sequences (`selfcheck.py`, Kulczynski, RSRS tree): 14/1000 haplogroups are called as an ancestor, 13 of them with `quality=high`, e.g. `B5b2+204T! -> B5b2 (0.940, high)`, `U5a2b2a1 -> U5a2b2a (0.955, high)`. All 14 are on paths with a back-mutation. On the rCRS tree 8/1000 are under-called (all `high`), 2 of them on back-mutation paths, e.g. `T2f3 -> T2+16189 (0.952, high)`; I did not trace the other 6. Scores for every clade below a back-mutation are also depressed (RSRS-tree confidence for perfect input is 0.81-0.98 where the rCRS tree gives 1.0).
  - No test contains a back-mutation string (`grep -n '!' tests/test_core/test_phylotree.py` finds none).
- **Fix:** Parse the trailing `!` (and `!!`), set `is_backmutation`, and make the expected-state computation "last allele on the path wins". Count unparsed polys at load time and fail, or at least warn with the count. Add a self-consistency test over every node of each bundled tree.

#### F6. HSD input is called too deep, with `quality=high` and confidence 0.30
- **Location:** `evehap/adapters/hsd.py:192-195`, `hsd.py:283-286`; `evehap/cli.py:177-178`; `evehap/core/classifier.py:276-290`.
- **What happens:** The CLI builds `HSDAdapter(reference_path=...)` with `fill_reference=False`, so the profile holds only the listed variants and is not marked `assumes_full_coverage`. The HSD range column (`1-16569`) is parsed and ignored. The scorer skips every expected mutation at a position that is "not covered", so a descendant haplogroup whose extra mutations the sample lacks is never penalised and wins the depth tie-break.
- **Evidence:** reviewer-verified. `$E classify $S/syn/*.hsd --tree-type rcrs -q`: 0 of 10 correct, each one or more levels too deep: `H1a1 -> H1a1a1`, `B4a1a1 -> B4a1a1a1a1*`, `J1c2 -> J1c2c1a`, `T2b -> T2b15`. All report `confidence 0.3000`, `quality high`, `coverage 0.0007-0.0053`, `LOW_COVERAGE`. With `--tree-type rsrs`: 1 of 10 correct.
- **Fix:** Use the range column: positions inside the range and not listed are reference. Build the profile with the reference filled (or `assumes_full_coverage=True` restricted to the range). Add the ten-sample HSD round trip as a test.

#### F7. A partial FASTA sequence is reported as 99.99% covered and called without a warning
- **Location:** `evehap/adapters/fasta.py:190-194`, `fasta.py:246-248`.
- **What happens:** When the sample is shorter than the reference, global alignment pads it with gaps, and every gap becomes a deletion observation (`alleles = {"-": 1.0}`). Unsequenced positions therefore count as covered, with a deletion allele that matches nothing. Coverage is reported as 0.9999 and `LOW_COVERAGE` is not raised.
- **Evidence:** reviewer-verified. A 377 bp HVS-I fragment (16024-16400) of the synthetic T2b sequence: `$E classify $S/hvs1.fasta --tree-type rcrs -q` gives `hvs1  H27e  0.2311  low  coverage 0.9999`, no warnings.
- **Fix:** Treat leading and trailing alignment gaps (and long internal gaps) as "not covered", not as deletions. Report real coverage and let the existing low-coverage logic apply.

### P1

#### F8. Every `classify` example in the README, in `--help` hints and in `evehap version` fails
- **Location:** `README.md:33-46`, `88-95`, `350-362`; `pipelines/README.md:18-30`, `197-221`; the tool's own output at `evehap/cli.py:610`, `723-727`, `737`, `766-772`; real interface at `cli.py:198-203`.
- **What happens:** The CLI requires `--tree-type {rcrs,rsrs}`. The documentation describes an older interface in which `--tree rsrs --reference rcrs` selects bundled resources. `--tree` now accepts a file path only.
- **Evidence:** reviewer-verified (fixture BAM substituted for `sample.bam`).

  | Documented command | Result |
  |---|---|
  | `evehap classify sample.bam --tree rsrs --reference rcrs` | rc=2, `Missing option '--tree-type'` |
  | `... --tree rsrs --reference rcrs --sample-id HG00096` | rc=2, same |
  | `... --tree rsrs --reference rcrs --damage-filter --method traversal` | rc=2, same |
  | `evehap classify sample.bam --tree ./evehap_data/mitoleaf_tree.json --reference ./evehap_data/rCRS.fasta` | rc=2, same |
  | with `--tree-type rsrs --tree rsrs` added | rc=1, `Tree file not found: rsrs` |
  | `evehap download` / `evehap download --list` (README.md:176-194) | rc=2, `Missing option '--outdir'` |
  | `evehap version --check-updates` (README.md:202-205) | rc=2, `No such option` |
  | `evehap download --outdir DIR`, `--list`, `--check-updates`, `info`, `damage`, `version` | work |

  `evehap version` and `evehap download` themselves print "Example usage: `evehap classify sample.bam --tree rsrs --reference rcrs`".
- **Fix:** Pick one interface. Either make `--tree` accept `rsrs`/`rcrs`/path and drop `--tree-type`, or rewrite every example. Generate the README option tables from `--help` and add a test that runs each documented command.

#### F9. Other README statements that do not match the program
- **Evidence:** reviewer-verified unless marked.
- **Items:**
  - `README.md:83` and `cli.py:746`, both pipelines' messages: the rCRS tree has "~2400" haplogroups. It has **6,380** (`Using phylotree: tree-rcrs.xml (6381 haplogroups)`). The `version` command hardcodes the string instead of counting.
  - `README.md:214-237`: the `evehap version` sample output (data directory, default tree, `tree.xml`, downloaded resources with dates) is not what the command prints.
  - `README.md:14-16`, `274-280`: "Dual classification strategy", traversal as "default for low-coverage". `HIGH_COVERAGE_THRESHOLD = 0.0` (`classifier.py:656`) means `auto` always picks Kulczynski; the docstring at `classifier.py:706-708` still says 80%. Verified: the 2%-coverage fixture reports `method kulczynski`.
  - `README.md:300`: "eveHap automatically handles the translation between rCRS-aligned input files and the RSRS-based phylotree". The module written for this (`core/reference.py`) has no callers and 0% coverage, and needs `RSRS.fasta`, which is git-ignored and not shipped.
  - `README.md:308`: "`--damage-filter` to automatically detect and filter potentially damaged bases" (F2).
  - `README.md:70`: `--sample-id` "for multi-sample VCF/HSD files" (F11).
  - `README.md:74`: `--top-n` (F12).
  - `README.md:242-260`: the Python example loads `data/phylotree/mitoleaf/tree.json`, a path that does not exist and that `download` does not create (`FileNotFoundError`). It also builds `Classifier(phylotree)` (F14).
  - `README.md:316`: example depth `19004.1`; the real column is unrounded (`9.967403114813473`).
  - `README.md:24-27`: installation is "cd evehap; pip install -e ." only; the package is on PyPI and bioconda at 0.1.1.
  - `README.md:417-449`: project structure shows `data/` at the repo root with `tree.xml`, `mitoleaf/`, `RSRS.fasta`; the package uses `evehap/data/`.
  - `README.md:451-456`: Requirements list `numpy` (never imported) and omit `biopython` (required by the FASTA adapter).
- **Fix:** Correct each item, or remove the claim. Count haplogroups from the loaded tree.

#### F10. Both shipped workflows fail on every sample
- **Location:** `pipelines/snakemake/Snakefile:92-103`, `127-128`; `pipelines/nextflow/main.nf:96-123`; `pipelines/snakemake/profiles/slurm/config.yaml:6`; `pipelines/nextflow/nextflow.config:27`, `61-64`, `84`.
- **What happens:** Both render `evehap classify <file> --tree <t> --reference <r> --method auto ...` with no `--tree-type`.
- **Evidence:**
  - Snakemake, reviewer-verified. Copied `pipelines/snakemake` to `$S/smk` with three synthetic samples. `snakemake -n --cores 4 --config input_dir=samples tree=rsrs reference=rcrs` plans 6 jobs. The real run exits 1 on the first job: `evehap classify samples/U5a1a1.bam --tree rsrs --reference rcrs --method auto -q ...` returned exit status 2; the rule log reads `Error: Missing option '--tree-type'`.
  - `snakemake --profile profiles/slurm ...` (README.md:399): `WorkflowError: Resource definition must start with a valid identifier, but found --cluster.` The profile uses the `cluster:` key, removed in Snakemake 8.
  - Nextflow: not installed here, not run. suspected from reading: the rendered command is the same one that returns rc=2 above. In addition the BAM index is not staged with the BAM (pysam `count_coverage` needs it), a relative `--tree` path is passed as a string rather than a `path` input, the `docker` profile enables Docker but no `container` is defined (line 27 is commented out, and no image exists: `hub.docker.com/v2/repositories/trianglegrrl/evehap/` returns 404), and `manifest.version` is `0.1.0`.
  - Both workflows run `classify` twice per sample to get TSV and JSON. The Snakemake `damage` rules are never requested by `all`.
- **Fix:** Pass `--tree-type`. Stage `.bai`/`.crai`/`.tbi` alongside inputs. Use the biocontainer (`quay.io/biocontainers/evehap`) or drop the container profiles. Replace the SLURM profile with an executor-plugin profile. Add `snakemake` and `nextflow -stub` runs on a fixture to CI.

#### F11. Multi-sample files: only the first sample is classified; `--sample-id` is ignored for HSD and FASTA
- **Location:** `evehap/cli.py:177-178`, `360-363`; `evehap/adapters/hsd.py:148`, `179-180`; `evehap/adapters/fasta.py:60`, `412-417`; `evehap/adapters/vcf.py:115-116`.
- **What happens:** One profile per file. For VCF without `--sample-id` the first sample is taken silently. `get_adapter` passes `sample_id` to the VCF adapter only; the HSD adapter takes it as an `extract_profile` argument that the CLI never supplies, and the FASTA adapter has only `sequence_index`.
- **Evidence:** reviewer-verified. Files with ten samples each: `$E classify multi.vcf.gz|multi.hsd|multi.fasta --tree-type rcrs -q` prints one row (H1a1), rc=0. `--sample-id T2b` returns T2b for the VCF and **H1a1** for HSD and FASTA. `--sample-id NOPE` on the HSD still returns the first sample, rc=0.
- **Fix:** Classify every sample in a multi-sample file by default (one row each); let `--sample-id` filter for all three formats; error on an unknown ID in every format.

#### F12. `--top-n` is accepted and ignored
- **Location:** `evehap/cli.py:232`, `245`; `evehap/core/classifier.py:747`, `766`.
- **What happens:** `top_n` is a parameter of `classify()` that the body never reads. The classifier hardcodes `top_n=10` and `scores[1:5]`.
- **Evidence:** reviewer-verified. `--top-n 1`, `5` and `20` each give 4 entries in `alternative_haplogroups`.
- **Fix:** Thread it through to `_classify_kulczynski`, or remove the option.

#### F13. Unusable input ends in `unknown` or a skipped file with exit 0
- **Location:** `evehap/cli.py:148-149`, `355-357`, `376-378`, `381-383`; `evehap/adapters/microarray.py:202-215`; `evehap/core/classifier.py:749-753`.
- **Evidence:** reviewer-verified.
  - A comma-separated 23andMe-style file (`.csv` is an advertised extension): `T2b  unknown  0.0000  low  coverage 0.0000`, no warning, rc=0. The parser splits on tabs only.
  - A 23andMe file whose mtDNA probes have internal `i…` IDs (the usual case for 23andMe mtDNA markers; I had no real file, so the input is synthetic): `unknown`, rc=0. `rsid_only=True` is the default and the CLI cannot change it.
  - An all-`N` FASTA: `unknown`, coverage 0, **no** `LOW_COVERAGE` (the early return at `classifier.py:749-753` skips `_add_warnings`), rc=0.
  - `$E classify T2b.fasta notes.py --tree-type rcrs`: the second file is skipped with a stderr warning, rc=0. `.fasta.gz` and `.fastq` are "Cannot detect format".
- **Fix:** Exit non-zero when any input fails or yields no observations (or add `--fail-on`). Emit an explicit `NO_DATA` status. Accept comma-separated files or reject them by name.

#### F14. `Classifier(phylotree)` picks a weights file by search order, and the weights loader overwrites forward weights with back-mutation weights
- **Location:** `evehap/core/classifier.py:41-55`, `classifier.py:72-80`; duplicate loader at `evehap/core/phylotree.py:407-443`.
- **What happens:**
  1. With `weights_path=None` the loader tries `weights-rsrs.txt` first, in the package and then in the repo root, whatever tree was loaded. The README Python example and `validation/run_validation.py:431`, `533` call `Classifier(phylotree)` this way. An rCRS tree therefore gets RSRS weights.
  2. `mutation.rstrip("!")` stores the weight of `16311C!` under `16311C`. When the `!` row comes later in the file it replaces the forward mutation's weight.
  3. If no file is found the function returns `{}` and every mutation silently gets `DEFAULT_WEIGHT = 5.0`.
- **Evidence:** reviewer-verified. `Classifier(Phylotree.load("…/tree-rcrs.xml"))._scorer.weights["16311C"]` is `8.8` (the RSRS value; the rCRS file says `1.7`). Loading `weights-rcrs.txt` explicitly gives `6.5` for `16311C` (the `16311C!` row); **151** forward weights are overwritten this way in the rCRS file and 7 in the RSRS file. Mutant M6 (loader returns `{}`) survives the tests.
- **Fix:** Make weights part of the loaded tree (`Phylotree.load(tree, weights)` already takes the path) and have the scorer read `Mutation.weight`. Keep `X` and `X!` as separate keys. Raise when a weights file is expected and missing.

#### F15. Neither validation script can run from this repository, and no accuracy claim is reproducible
- **Location:** `validation/run_matrix_validation.py:1321`; `validation/run_validation.py:41`, `363-382`, `431`, `533`, `656-660`; `validation/config.yaml:42-91`; `scripts/verify_cli.py:28`; `.github/workflows/validation.yml:41-58`, `81-84`.
- **Evidence:** reviewer-verified unless marked.
  - `$P validation/run_matrix_validation.py --help` (and with no arguments): `UnboundLocalError: cannot access local variable 'Path'` at line 1321. A later `from pathlib import Path` inside `main()` shadows the module import. `ruff check .` reports it as `F823`.
  - `$P -m validation.run_validation --help`: `ModuleNotFoundError: No module named 'yaml'`. PyYAML is in no dependency list (`[validation]` has tqdm, pandas, tabulate). The Release Validation workflow installs `.[validation]` and would stop here.
  - With PyYAML supplied from the scratch directory, run from a scratch copy: every dataset errors on `/home/a/mtdna_poc/...`, `Unknown dataset type: microarray` (a type its own config enables), `No datasets validated`, rc=1.
  - `scripts/verify_cli.py`: `ERROR: Missing data directories: /home/a/mtdna_poc/data/hgdp/bams ...`.
  - `run_haplogrep3_batch` is a stub that returns `{}` ("For now, return empty"). The config says the 23andMe dataset is compared "against Haplogrep3 instead".
  - The pass criterion is "same major clade", where major clade is the letters before the first digit. Running `classify_match`: predicted `H2a2a1` vs truth `H1a1` counts; `L3` vs `L0a1a` counts; `L1c2b1b*1` vs `L3e1a` counts; `HV+73` vs `H1` counts. The all-reference output of F3 would pass for any H sample, and any L call passes for any L sample.
  - The validation builds `Classifier(phylotree)` with no reference and no weights path, so for VCF it does not exercise the "missing position = reference" logic the CLI uses (`classifier.py:263-267`) and it uses the F14 fallback weights. It measures a different configuration from the one users run.
  - The workflow's "Download validation data" step is commented out and its last step is `echo "Validation completed successfully"`. suspected: the Haplogrep3 step moves only the launcher script to `/usr/local/bin`, leaving the jar behind.
  - `SPEC.md:757-766` lists acceptance targets (95% major clade, 85% full haplogroup, 95% agreement with Haplogrep3, 90% coverage). No results file, table or log for any of them is in the repository; measured coverage is 62%.
- **Fix:** Delete the shadowing import. Add `pyyaml` to the extra. Take data locations from arguments or environment variables. Report exact-match and "ancestor/descendant within k levels" separately and gate on those. Build the classifier through the same function the CLI uses. Publish a small public benchmark (sample list, truth, command, output) with the release.

#### F16. The test suite passes with most of the tool broken: 24 of 32 mutants survive
- **Location:** `tests/` (all files), `pytest.ini:6`, `tests/conftest.py:10-11`, `tests/test_cli.py`, `tests/test_adapters/test_bam.py:223`.
- **What happens:**
  - No test runs a file through `classify` and asserts a haplogroup. `tests/test_cli.py` passes an empty `test.bam` and asserts only that click did not reject `--tree-type`; `test_reference_still_required` is `pass  # Placeholder - behavior TBD`; four "integration" tests are bare `pass`.
  - Every test that touches real data is skipped off the author's machine: 20 of the default run, 19 of the 23 deselected `integration` tests, and all 30 in `tests/test_integration/`. Paths: `MTDNA_POC_ROOT = EVEHAP_ROOT.parent` plus `/home/a/mtdna_poc/...` and `/home/a/anaconda3/envs/haplogrep3/bin/haplogrep3` literals (`test_hsd.py:91`, `test_tree_types.py:17-19`, `test_microarray.py:16-20`, `305`).
  - `pytest.ini` adds `--ignore=tests/test_integration -m "not integration"`, so README's `pytest tests/` cannot run them even where data exists. It also carries `-p no:celery` and duplicates, and overrides, `[tool.pytest.ini_options]` in `pyproject.toml`.
  - `test_bam.py:223` looks for the fixture in `tests/test_adapters/fixtures/`, which does not exist (fixtures are in `tests/fixtures/`), so that test always skips.
  - Assertions that cannot fail: `assert len(profile_with_filter.covered_positions) > 0` after computing and discarding `variants_before`/`variants_after` (`test_bam.py:250-257`); `assert profile1.sample_id != profile2.sample_id` after discarding both variant sets (`test_vcf.py:135-139`); `assert result.haplogroup != ""`, `isinstance(result, HaplogroupResult)`, `result.method in ("kulczynski", "traversal")`, `uncovered_count >= 0`, `after >= 0` (`test_classifier.py:224-368`, `test_damage_filter.py:254`).
  - `conftest.py:90` points at `phylotree-fu-rcrs.txt`; the file is `.yaml`.
- **Evidence:** reviewer-verified. `$P $S/mutate.py $S/src $P` against a `git archive` copy:

  | Mutant | Outcome |
  |---|---|
  | M3 `score_all` sorts ascending (worst haplogroup wins) | SURVIVED |
  | M4 classifier always answers `H2a2a1` | SURVIVED |
  | M5 sample-weight term removed from the score | SURVIVED |
  | M6 weights loader returns `{}` | SURVIVED |
  | M7 coverage adjustment of confidence removed | SURVIVED |
  | M8 quality always `high` | SURVIVED |
  | M9 traversal always takes the first child | SURVIVED |
  | M10 classifier never applies the damage filter | SURVIVED |
  | M11 XML loader drops every mutation | SURVIVED |
  | M12 XML loader shifts every position by one | SURVIVED |
  | M13 mitoLeaf loader drops every mutation | SURVIVED |
  | M15 `estimate_damage` C>T rate forced to 0 | SURVIVED |
  | M18 BAM base-quality threshold ignored | SURVIVED |
  | M19 BAM positions off by one | SURVIVED |
  | M20 VCF `--sample-id` ignored | SURVIVED |
  | M21 VCF adapter skips every record | SURVIVED |
  | M23 FASTA alignment path records no variants | SURVIVED |
  | M25 microarray −1 shift applied to every file | SURVIVED |
  | M26 AncestryDNA genotype read from the wrong column | SURVIVED |
  | M27 CLI discards `--damage-filter` | SURVIVED |
  | M28 CLI ignores `--tree-type` | SURVIVED |
  | M29 CLI ignores `--method` | SURVIVED |
  | M30 `detect_format` returns `bam` for everything | SURVIVED |
  | M31 TSV prints the sample ID in the haplogroup column | SURVIVED |
  | M1, M2, M14, M16, M17, M22, M24, M32 | killed |

  What still passes if a module returns garbage: `cli.py`, `adapters/vcf.py`, the tree loaders, the classifier's choice of haplogroup, the BAM adapter's coordinates, and the TSV writer.
- **Fix:** Commit small golden fixtures built from the bundled tree (the `mksyn.py` approach: FASTA, VCF, HSD, 23andMe, BAM for about ten haplogroups, a few hundred KB) and assert exact calls through the CLI for every format and both trees. Add the per-node self-consistency test. Delete the placeholder tests. Move machine paths to environment variables. Keep one pytest configuration.

#### F17. Citation and licence metadata are wrong or unresolvable
- **Location:** `CITATION.cff:5-9`; `README.md:476-477`; `LICENSE:35-38`; `pyproject.toml:12-14`; `README.md:5-6`, `78-84`.
- **Evidence:** reviewer-verified (HTTP checks on 2026-12-02).
  - `https://doi.org/10.5281/zenodo.18305868` returns **404**. The DOI handle API answers `responseCode 100` (handle not found), `zenodo.org/api/records/18305868` is 404, and a Zenodo search for "evehap" has 0 hits. The DOI is in both README and CITATION.cff.
  - `CITATION.cff:9` says `license: MIT`. The repository, `pyproject.toml`, PyPI and bioconda say PolyForm Noncommercial 1.0.0.
  - CITATION.cff has no `version`, no `date-released`, and its only author is `name: "eveHap Contributors"`. `pyproject.toml` has `eveHap Authors`. No person or organisation is named anywhere.
  - `LICENSE` is the unmodified PolyForm text. It contains no `Required Notice: Copyright …` line for this project (only the template's "Yoyodyne, Inc." example), so the licence names no licensor. GitHub reports the licence as `NOASSERTION`.
  - The bundled rCRS tree is "PhyloTree 17 - Forensic Update" 1.2 (Dür et al., per `data/phylotree/phylotree-fu-rcrs.yaml`); the RSRS tree and both weight files come from Haplogrep 3. README calls them "Bundled rCRS-based XML tree" and cites only the Haplogrep 3 paper. PhyloTree (van Oven), the Forensic Update and mitoLeaf are not cited, and there is no notice file for the redistributed data. suspected: whether redistributing them under a noncommercial licence is compatible with their own terms was not checked.
  - The Haplogrep 3 citation is correct: Crossref gives NAR 51(W1):W263-W268, 2023, the four listed authors. `doi.org/10.1093/nar/gkad284` returns 403 to scripts (publisher bot block), not a dead link.
  - All five download URLs in `cli.py:52-85` return 200.
- **Fix:** Mint the Zenodo record (or remove the DOI until it exists). Fix the CFF licence to `LicenseRef-PolyForm-Noncommercial-1.0.0`, add version, date and real authors. Add the Required Notice line. Add a `NOTICE`/data-provenance section naming each bundled file, its source version, licence and citation.

#### F18. The released 0.1.1 package reports version 0.1.0 everywhere
- **Location:** `evehap/__init__.py:3`; `evehap/cli.py:186`, `733`; `pyproject.toml:7`; also `README.md:218`, `SPEC.md:3`, `pipelines/nextflow/nextflow.config:84`, `validation/run_validation.py:216`, `708`, `validation/run_matrix_validation.py:827`.
- **Evidence:** reviewer-verified. `$E --version` prints `evehap, version 0.1.0`; `$E version` prints `eveHap v0.1.0`; the PyPI `evehap-0.1.1` wheel contains `__version__ = "0.1.0"`. Result files carry no version at all, and validation output hardcodes `"evehap_version": "0.1.0"`.
- **Fix:** Single-source the version (`importlib.metadata.version("evehap")` or `dynamic = ["version"]`), use it in `--version`, `version` and the JSON output, and add a test that compares it with the package metadata.

#### F19. mitoLeaf support does not work as documented
- **Location:** `evehap/core/phylotree.py:217-300`, `phylotree.py:52-63`; `evehap/cli.py:304-305`; `README.md:17`, `44-46`, `93-95`.
- **What happens:** mitoLeaf writes back-mutations ref-base-first (`C16192`), deletions as `<pos>-` and uses IUPAC codes; none of these parse, and they are dropped silently (F5's mechanism). Insertions such as `315.1c` parse to a derived allele of `"1c"` because the insertion regex is upper-case only. The weights applied are those of whichever `--tree-type` the user was forced to pick, although the script comment at `run_matrix_validation.py:423` says "Mitoleaf doesn't use weights".
- **Evidence:** reviewer-verified. Downloaded with `$E download --outdir $S/dl` (5 files, all 200). `Phylotree.load` gives 6,409 nodes; **1,484 of 18,114 mutation tokens (8.2%) are dropped** (339 of the form `<pos>-`, 688 ref-first reversions, the rest IUPAC codes). Perfect synthetic samples with `--tree-type rcrs --tree dl/mitoleaf_tree.json`: `U5a1a1 -> U5a1a1+152 (0.70, medium)`, `L3e1a -> L3e1a (0.75, medium)`, `H1a1 -> H1a1 (0.60, low)`. The bundled rCRS tree gives 1.00/high for the same files. The README command itself fails (F8).
- **Fix:** Write a mitoLeaf-specific token parser with a test over the whole file that asserts zero unparsed tokens, and run the self-consistency test on it. Until then, mark mitoLeaf as experimental or remove it from the feature list.

#### F20. `evehap damage` under-reports, and reports "modern" when it cannot measure
- **Location:** `evehap/core/damage.py:292-295`, `315-336`, `341-342`, `42-47`; `evehap/cli.py:476-489`.
- **What happens:**
  1. `get_aligned_pairs(with_seq=True)` needs MD tags. Without them it raises, the `except Exception: continue` swallows it after the read has been counted, and the command prints 0% damage and "consistent with modern DNA".
  2. For reverse-strand reads the code looks for reference C / read T near the right-hand end. Deamination at the 5' end of a reverse-strand read appears as G>A in reference orientation, so that half of the signal is missed.
  3. The verdict has no minimum read count, and true C>T SNPs count as damage.
  4. A missing file, a missing contig or any other exception returns zeros, which the CLI prints as a result.
- **Evidence:** reviewer-verified.
  - Synthetic BAM with 30% 5' deamination, no MD tags: `Reads analyzed: 2,752`, `C→T rate at 5' end: 0.00%`, "consistent with modern DNA".
  - Same BAM with MD tags added: `C→T rate at 5' end: 14.06%` (half of the simulated 30%; half the reads are reverse-strand), `G→A rate at 3' end: 0.09%`.
  - Repo fixture with 6 reads: `C→T rate at 5' end: 50.00%`, "Damage patterns suggest ANCIENT DNA".
  - M15 (rate forced to 0) survives the tests.
- **Fix:** Take reference bases from the FASTA instead of MD. Handle strand by complementing. Report counts with the rates and refuse a verdict below a minimum number of informative positions. Let exceptions surface.

#### F21. VCF genotypes: a 5% minor allele is called as the sample's allele, and no-calls become reference
- **Location:** `evehap/adapters/vcf.py:159-187`, `268-276`; `evehap/core/profile.py:190-192`.
- **What happens:** Only non-reference alleles are stored (`alleles={alt: freq}`), so the alternate allele is the "major allele" whatever its frequency, and `is_heteroplasmic` can never be true for a ref/alt site. `GT` of `./.` and `0/0` are both skipped, and `assumes_full_coverage` reports coverage 1.0. This is the algorithm reviewers' ground; it is listed here because the docstring ("Optionally parsing AD/DP fields for allele depths") describes behaviour the code does not have.
- **Evidence:** reviewer-verified. The 26 U5a1a1 sites written as `0/1` with `AD 95,5`: `U5a1a1  1.0000  high`, no `HETEROPLASMY`. The same sites as `./.`: `H77  0.0713  low  coverage 1.0000`.
- **Fix:** Store all alleles with their fractions including the reference, apply a majority rule (or a documented threshold), and record no-call positions as not covered.

#### F22. A sample identical to rCRS can never be called H2a2a1 with `--tree-type rcrs`
- **Location:** `evehap/core/classifier.py:249-252`, `362-366`.
- **What happens:** The root haplogroup of the rCRS tree has no defining mutations, `score()` returns 0.0 for an empty expected set, and zero scores are dropped. The best remaining node wins on noise.
- **Evidence:** reviewer-verified. An all-`0/0` VCF with `--tree-type rcrs`: `H77  0.0713  low`. (This is also the output of F3 on that tree.)
- **Fix:** Score the root explicitly: no informative variants and full coverage is a positive match for the reference haplogroup.

### P2

#### F23. Constants and formulas with no source
- **Location and items:** all in `evehap/core/classifier.py` unless noted. Evidence: reviewer-verified by reading; M5-M8 show the tests do not constrain them.
  - `316-321`: "adaptive weighting" switches the Kulczynski mix from 0.5/0.5 to 0.33/0.67 when a profile has fewer than 1,000 observations. The comment says this is for microarrays and that "VCF/BAM data" use 50/50. VCF profiles hold only variant sites (`evehap info U5a1a1.vcf.gz`: 26 positions), so **every VCF and HSD and every low-coverage BAM gets the microarray formula**. Haplogrep's measure is 0.5/0.5.
  - `894-905`: confidence multiplied by 0.7 / 0.5 / 0.3 below 50% / 25% / 10% coverage.
  - `813-818`, `867-872`: quality thresholds 0.9 / 0.7 (Kulczynski) and 0.9 / 0.6 (traversal).
  - `129`: `DEFAULT_WEIGHT = 5.0` for 491 (rCRS) and 400 (RSRS) tree mutations that have no weight row.
  - `324-325`: depth bonus `depth * 0.00001` added to the score before clamping to 1.0.
  - `509-510`: `max_conflicts=3`, `min_support_ratio=0.7`; `598`: support 0.5 for an uncovered branch; `637`: confidence 0.5 when nothing was evaluated.
  - `evehap/core/damage.py:47`: "ancient" if either rate exceeds 3%. `damage.py:72-73`: `end_positions=3`; `min_damage_rate=0.1` is stored and never read.
  - `evehap/core/profile.py:14`: heteroplasmy at 10%.
  - `evehap/adapters/microarray.py:173-175`, `222-225`: "build 36/37 positions > 310 are offset by +1 from rCRS", applied when the header mentions build 36. No source is given, and the docstring says 36/37 while the code checks 36 only. suspected wrong as stated: the older 23andMe mtDNA coordinates follow the Yoruba reference, whose offsets relative to rCRS are not a single +1.
  - `evehap/adapters/fasta.py:55`, `99-102`: `NAIVE_DIFF_THRESHOLD = 100` and the alignment scores 2 / −1 / −10 / −0.5.
- **Fix:** Name each constant, cite its source or mark it as a tuning choice with the data it was tuned on, and expose the ones users may need. Remove the observation-count switch; choose the formula from the input type.

#### F24. `confidence` and `quality` contradict each other
- **Location:** `evehap/core/classifier.py:757-763`, `812-818`.
- **What happens:** `confidence` is the score after the coverage multiplier; `quality` is derived from the score before it.
- **Evidence:** reviewer-verified. HSD rows (F6) and the wheel rows in F4 read `0.3000  high`. In the other direction the mitoLeaf run gives `0.6906  low` next to `0.7010  medium` for the same sample on two trees.
- **Fix:** Derive both from one number, or rename them so that they are clearly different measures and document each.

#### F25. Dead, stubbed and unreachable code in the installed package
- **Evidence:** reviewer-verified (`vulture`, plus `grep -rnw` over `evehap`, `validation`, `scripts`, `tests` via `$S/uses.sh`).
- **Stubs exported as features:**
  - `evehap/adapters/fastq.py`: `FASTQAdapter.extract_profile` raises `NotImplementedError`. It is exported from `evehap.adapters`, SPEC lists FASTQ as an input format (`SPEC.md:17`, `338-358`, `673`), and the CLI has no `fastq` format (`--format fastq` gives `Unknown format: fastq`).
  - `evehap/output/report.py`: `QCReport`, docstring "Stub module - to be implemented", no callers. `evehap/output/result.py:3` has the same stub docstring on a module that is in use.
- **No callers anywhere (not even tests):** all of `evehap/core/reference.py` (179 lines, 0% coverage); `KulczynskiScorer.score_with_pruning` (116 lines; `use_pruning=False` is hardcoded at `classifier.py:747`); `DamageFilter.filter_profile_strict`; `DamageStats.position_rates`; `cli.check_for_updates`, `cli.get_resource_path`, `cli.DEFAULT_WEIGHTS`; `QC_WARNINGS` (the messages are never printed; `CONFLICTING_MUTATIONS`, `DAMAGE_DETECTED`, `HOTSPOT_VARIANT` are never raised); `HaplogroupResult.damage_stats`; `FASTAAdapter.list_sequences`, `sequence_index`, `force_alignment`; `RCRS_REFERENCE` (`phylotree.py:18`, an empty dict "for the most common positions", so 99% of tree mutations carry `ancestral="N"`).
- **Tests only:** `Phylotree.hotspots`/`is_hotspot` (the set is never populated: 0 entries after loading either tree), `PhyloNode.distance_to`, `get_defining_positions`, `get_mutations_at`, `AlleleObservation.allele_frequency`, `DamageStats.damage_rate`, every adapter's `can_handle`, `BAMAdapter(adaptive_quality=, filter_read_ends=, min_depth=)`, `HSDAdapter(fill_reference=)`, `MicroarrayAdapter(rsid_only=)`. None of the last five is reachable from the CLI.
- **Parameters accepted and never read:** `damage_filter` in the VCF, FASTA, HSD and microarray adapters' `extract_profile`; `damage_stats` in `filter_profile`; `position` in `should_filter`; `length` in `BAMAdapter._get_reference_sequence`; the `obs.metadata` check in `damage.py:176-179` (`AlleleObservation` has no such field).
- **Docstrings describing something else:** `rcrs_to_rsrs_allele` ("This function is mainly for documentation", returns its argument); `Classifier.classify` (80% threshold); `HIGH_COVERAGE` comments; `VCFAdapter` class docstring (AD/DP); `TraversalResult`'s "from pathPhynder" lineage in SPEC.
- **Fix:** Delete what has no caller. For each adapter option decide whether it becomes a CLI option or goes.

#### F26. Duplicated logic that has drifted
- **Evidence:** reviewer-verified (read). F4 and F14 are consequences.
- **Instances:**
  - Three definitions of the package directory: `cli.py:24` (`parent`, correct), `bam.py:21` and `reference.py:19` (`parent.parent.parent`, the repo root).
  - Four FASTA readers: `pysam.FastaFile` (`cli.py:326`, `vcf.py:288`), and hand-written parsers in `bam.py:33-35`, `hsd.py:363-372`, `fasta.py:421-457`, `reference.py:32-37`. They choose the contig differently (first sequence, named contig, or "any sequence under 20 kb").
  - Two weights loaders with different handling of `!` (`classifier.py:27-84`, `phylotree.py:407-443`).
  - Two mtDNA contig lists in different orders (`bam.py:18`, `vcf.py:19`) and a third inline in `damage.py:272`.
  - `BAMAdapter.extract_profile` (316 lines) has two copies of the count-to-observation loop (`bam.py:278-320`, `352-400`) and of the reference-allele fallback.
  - `_extract_variants_from_alignment` and `_extract_variants_naive` duplicate the IUPAC handling.
  - The read-end distance arithmetic appears three times (`damage.py:110-117`, `315-320`, `bam.py:248-253`).
  - `_classify_kulczynski` builds the same `Mutation(...)` in two adjacent branches (`classifier.py:787-810`).
  - Two pytest configurations (`pytest.ini`, `pyproject.toml`).
- **Fix:** One `load_reference(path)`, one `resolve_resources(tree_type, tree, reference)`, one weights loader, one contig list. Split the BAM adapter into "count" and "to observations".

#### F27. Repository hygiene
- **Evidence:** reviewer-verified (`git ls-files`, `cmp`, `md5`).
- **Items:**
  - `data/` (6.9 MB, tracked) duplicates `evehap/data/` byte for byte for the four tree/weights files and `rCRS.fasta`. Inside `data/`, `tree.xml` is identical to `tree-rcrs.xml` and `weights.txt` to `weights-rcrs.txt`. There are three copies of the reference under different contig names (`rCRS.fasta`, `rCRS_MT.fasta`, `rCRS_chrM.fasta`) and an orphan `RSRS.fasta.fai` whose FASTA is git-ignored. The package reads the root copy by accident (F4).
  - `mtdna_poc.code-workspace` is tracked and points at `..`.
  - `/home/a/...` appears 38 times across `tests/`, `validation/`, `scripts/verify_cli.py` and `validation/config.yaml`.
  - `requirements.txt` lists `pyfaidx`, `numpy`, `pandas` (none imported by the package) and `pytest-xdist`, and omits `biopython` and `tabulate`/`tqdm`/`pyyaml`. `pyproject.toml` is the list that is installed. `SPEC.md:772-779` repeats the stale list.
  - `evehap/data/reference/rCRS.fasta.fai` is tracked but not in `package-data`; an installed copy creates the index at first use inside site-packages, which fails on a read-only install. suspected for the read-only case; the wheel listing confirms the file is absent.
  - `pyproject.toml:17,19`: classifiers say "4 - Beta" and "Other/Proprietary License". `requires-python >=3.8` with `target-version py38` while mypy is set to 3.9.
  - `SPEC.md` describes a different program: `evehap validate`, `--parallel 8`, `--tree phylotree-fu-rcrs`, `--sample`, an exception hierarchy (`EveHapError` and four subclasses, none of which exist), a tab-separated tree format, `tests/test_fastq.py`.
  - `scripts/generate_rsid_lookup.py` and `generate_23andme_from_vcf.py` support only the skipped microarray integration test; `data/dbsnp/mtdna_rsids.tsv` likewise.
- **Fix:** Remove root `data/` (keep test-only files under `tests/data/`), the workspace file and `requirements.txt`. Mark SPEC.md as a historical design note or delete it.

#### F28. Output differs in the last digits from run to run
- **Location:** `evehap/core/classifier.py:189-197`, `273-304` (weights summed while iterating a `set`).
- **Evidence:** reviewer-verified. Three identical invocations of `$E classify U5a1a1.dmg.bam --tree-type rsrs -q --output-format json` gave three different md5 sums; the difference is `0.9803305979780599` vs `…598`. With `PYTHONHASHSEED=0` the output is stable. Across 12 seeds the calls for four low-information inputs did not change, so this affected only the digits in my tests; a near-tie could flip.
- **Fix:** Iterate expected mutations in a fixed order (sorted list) and round reported scores to 4-6 places.

#### F29. CI does not test what is shipped
- **Location:** `.github/workflows/ci.yml`, `.github/workflows/validation.yml`.
- **Evidence:** reviewer-verified (read; local runs above).
  - Lint covers `evehap/` only; `tests/`, `validation/` and `scripts/` carry 92 ruff errors including the crash in F15.
  - The mypy step runs without the package's dependencies installed.
  - The test step passes no `--cov`, so the Codecov step uploads a `coverage.xml` that is never written. There is no coverage threshold (62% measured; SPEC promises 90%).
  - Nothing installs the built wheel and runs it (F4, F18), runs a documented command (F8) or a workflow (F10).
  - `api.github.com/repos/trianglegrrl/eveHap/actions/runs` lists 0 workflow runs today. I could not tell whether CI has never run or the records have expired.
- **Fix:** Lint and compile everything tracked. Add `--cov --cov-fail-under`. Add a wheel-install smoke job with the golden fixtures, a docs-command job and workflow stub runs.

#### F30. Errors are swallowed at every layer
- **Location:** `evehap/cli.py:376-378`, `504-505`; `evehap/core/damage.py:294-295`, `341-342`; `evehap/adapters/bam.py:178-180`, `447-448`; `evehap/adapters/vcf.py:235-237`; `evehap/adapters/microarray.py:103-104`; `evehap/core/phylotree.py:292-294`, `396-398`; `evehap/adapters/hsd.py:262-264`.
- **What happens:** Each site catches broadly and continues with a default: empty weights, empty reference, zero damage, "all reference", a dropped mutation, a dropped polymorphism. F3, F4, F5, F13, F19 and F20 are all instances. `validation/` and `scripts/` add 10 more `except Exception` blocks.
- **Evidence:** reviewer-verified (read; the listed findings are the reproductions).
- **Fix:** Define the small exception hierarchy SPEC already describes, raise it from adapters and loaders, and catch only in the CLI, where a failure sets a non-zero exit code. Count and report anything skipped on purpose (unparsed polymorphisms, filtered records).

#### F31. Smaller items
- **Evidence:** reviewer-verified unless marked.
- **Items:**
  - Microarray observations get `ref_allele="N"` (`microarray.py:248`, `311`), so every genotyped position is a "variant": `evehap info` reports every position as a variant, and perfect 23andMe-style input scores 0.68-0.91 with quality `low`/`medium` where the same sequence as FASTA scores 1.00/high. The calls were right for all ten.
  - `HaplogroupResult.to_tsv_row` prints depth with `str(float)` and treats depth `0.0` as missing (`result.py:104`).
  - BAM sample IDs come from the file name (`bam.py:116-121`), never from the `@RG SM` tag; FASTA/microarray likewise, so `T2b.23andme.txt` becomes sample `T2b.23andme`.
  - `detect_format` sends every `.txt`/`.csv` to the microarray adapter and has no `.bcf`, `.fasta.gz` or `.fa.gz`, although `VCFAdapter.can_handle` accepts `.bcf`.
  - `evehap download` reads each file fully into memory, has no checksum, and `_check_update_available` returns "up to date" when the HEAD request fails (`cli.py:538-539`).
  - `--reference` on `classify` accepts the alias `rcrs` (`cli.py:289-290`) while `--tree` accepts no alias; `info --reference` requires an existing path.
  - Files and functions over the owner's limits: `classifier.py` is 928 lines; 24 functions exceed 50 lines, led by `BAMAdapter.extract_profile` (316), `VCFAdapter.extract_profile` (171), `cli.classify` (159), `HSDAdapter.extract_profile` (145), `cli.download` (137), `estimate_damage` (117), `score_with_pruning` (116), `score` (104). `validation/run_matrix_validation.py` is 1,489 lines and `run_validation.py` 981.
  - Mutable dataclasses throughout (`AlleleObservation`, `Mutation`, `HaplogroupResult`), and `_save_metadata` mutates its argument (`cli.py:514`), against the owner's immutability rule.
- **Fix:** Fix each item; the size and immutability points fall out of F26's restructuring.

---

## Not covered

- Nextflow was not run (no Nextflow or Java here). Its findings in F10 are from reading plus the CLI's behaviour on the command it renders.
- No real 23andMe, AncestryDNA, CRAM or 1000 Genomes/HGDP/AADR data: every accuracy statement above is on synthetic, error-free input built from the tool's own tree, so it bounds the tool from above. Real-data accuracy against Haplogrep 3 was not measured.
- The Kulczynski formula was not compared line by line with Haplogrep 3's implementation, and the bundled XML/weights were not diffed against upstream releases.
- Indel handling (insertions in FASTA/VCF, range deletions) was only touched through the parse counts in F5 and F19.
- Compatibility of the bundled third-party data with the PolyForm licence (F17) needs a person who can read the upstream terms.
- Python 3.8-3.11 behaviour was not tested; everything ran on 3.12.
- `scripts/generate_rsid_lookup.py --download` and `generate_23andme_from_vcf.py` were only run with `--help`.
- The bioconda recipe was checked for version and licence only (0.1.1, PolyForm-Noncommercial-1.0.0), not built.
