# eveHap review: security, reliability, release engineering (reviewer SR)

Repo state reviewed: `main` @ `01b3117` (same commit as tag `v0.1.1`). Nothing in the repo was modified; this report is the only file created.
Scratch work: `/private/tmp/claude-501/-Users-alaina-projects-eveHap/7ef170e9-8609-4f79-aa17-5081311a65fa/scratchpad/SR/`

Variables used in the reproductions below:
```
S=/private/tmp/claude-501/-Users-alaina-projects-eveHap/7ef170e9-8609-4f79-aa17-5081311a65fa/scratchpad/SR
R=/Users/alaina/projects/eveHap
E=$R/.venv/bin/evehap            # editable install of the checkout (Python 3.12, pysam 0.24.1, biopython 1.88)
W=$S/pypiv/bin/evehap            # fresh venv with the wheel downloaded from PyPI (evehap-0.1.1-py3-none-any.whl, sha256 c91a4fc6...)
```
Synthetic inputs come from `$S/scripts/mkseq.py`: it walks the bundled rCRS tree to a named haplogroup, applies that path's substitutions to rCRS, and writes a 10x BAM (contig `chrM`), a FASTA, a VCF and an HSD into `$S/bam/`. So each input has a known truth (the haplogroup in the file name). Hostile inputs are in `$S/cases/`. The clean export used for builds is `$S/export` (`git archive HEAD`); built artefacts are in `$S/dist`; downloaded PyPI and bioconda artefacts are in `$S/pub`.

Not installed here, so not run: Nextflow, Snakemake. Workflow findings are labelled accordingly.

**Counts:** P0 = 2, P1 = 11, P2 = 9 (several P2 items group related small issues).

---

## P0

### P0-1. The released package (PyPI wheel, bioconda) gives different, wrong BAM results from the source checkout
- **Where:** `evehap/adapters/bam.py:21-22` (`PACKAGE_DIR = Path(__file__).parent.parent.parent`, `DEFAULT_REFERENCE = PACKAGE_DIR / "data" / "reference" / "rCRS.fasta"`), `bam.py:28-39`, `bam.py:427-448`, used at `bam.py:235-243, 298-309, 376-387`. Same pattern in `evehap/core/reference.py:19-24` and `evehap/core/classifier.py:44-51`.
- **What happens:** The bundled reference's contig is named `rCRS` (`evehap/data/reference/rCRS.fasta`, first line `>rCRS`). A BAM's contig is `chrM` or `MT`, so `_get_reference_sequence` (`bam.py:442`, `if contig in fasta.references`) returns `None` for every normal BAM. The fallback `_load_rcrs_sequence()` reads `<three levels up>/data/reference/rCRS.fasta`. In a git checkout that is the repo-root `data/` directory, which exists. In an installed package it resolves to `site-packages/data/reference/rCRS.fasta`, which does not exist, and the code silently substitutes an empty sequence ("will use sample alleles as proxy"). The reference allele at each site is then wrong, and the classification changes. There is no warning and the exit code is 0.
- **Consequence:** Every validation number produced from the checkout describes code paths the PyPI and bioconda users do not get. BAM is the headline input format.
- **Repro (reviewer-verified)** with the wheel downloaded from PyPI against the checkout, same Python, same dependency versions:
  ```
  cd $S/bam && for f in B4a1a1 H1a J1c2; do for t in rcrs rsrs; do
    $W classify $f.bam --tree-type $t -q | tail -1 | cut -f2-4
    $E classify $f.bam --tree-type $t -q | tail -1 | cut -f2-4; done; done

  input (truth)  tree   PyPI wheel            checkout
  B4a1a1         rcrs   R+16189 1.0000 high   B4a1a1 0.9095 high
  B4a1a1         rsrs   R       0.9022 high   B4a1a1 0.8694 medium
  H1a            rsrs   R       0.9487 high   H1a    0.9697 high
  J1c2           rsrs   L3      0.9403 high   J1c2   0.9261 high
  ```
  4 of 10 synthetic full-coverage cases are wrong in the wheel, all reported as `high` quality. The repo's own fixtures also differ: `tests/fixtures/ERR1341839.chrM.bam --tree-type rcrs` gives `C1b5b* 0.3000 high` from the wheel and `K1a1b1*2 0.1745 low` from the checkout; `ERR1341819` gives the same haplogroup but `0.3000 high` versus `0.1395 low`.
  Cause confirmed three ways: (a) `$S/wv/bin/python -c "from evehap.adapters import bam; print(bam.DEFAULT_REFERENCE.exists())"` prints `False`; (b) the wheel with `--reference $R/data/reference/rCRS_chrM.fasta` (contig named `chrM`) returns `B4a1a1 0.9095 high`; (c) copying `rCRS.fasta` to `site-packages/data/reference/` in the scratch venv makes the wheel return `B4a1a1 0.9095 high`.
  The bioconda package (`evehap-0.1.1-pyhdfd78af_0.conda`, unpacked in `$S/pub/conda/x`) contains the same `bam.py` and no top-level `data/`, so it behaves like the wheel.
- **Security note:** (c) also means any other distribution that drops a top-level `data/` directory into `site-packages` silently changes eveHap's reference. The same applies to `classifier.py:44-51`, which looks for weights in `site-packages/data/phylotree/`.
- **Related dead end:** `reference.py:24` points `RSRS_PATH` at the repo-root `data/reference/RSRS.fasta`, which is git-ignored and never shipped. `get_rsrs_sequence()` returns `""` and `get_reference_differences()` returns nothing. README line 300 says "eveHap automatically handles the translation between rCRS-aligned input files and the RSRS-based phylotree". Nothing in `evehap/` calls `translate_profile_reference`.
- **Fix:** Load package data through one helper based on `importlib.resources.files("evehap") / "data"`; delete every `parent.parent.parent` lookup. In `_get_reference_sequence`, when the reference FASTA has exactly one sequence of the same length as the BAM contig, use it regardless of its name; if no reference sequence can be obtained, raise instead of guessing. Add a CI job that installs the built wheel into a clean environment, runs the tests from outside the repo, and compares results against the checkout.

### P0-2. A plain `.vcf` or an unindexed `.vcf.gz` loses every variant and still reports a haplogroup with exit 0
- **Where:** `evehap/adapters/vcf.py:141` (`vcf.fetch(mt_contig)`) and `vcf.py:235-237` (`except ValueError: # Contig not in VCF, all reference` / `pass`).
- **What happens:** `fetch()` needs an index. Without one pysam raises `ValueError: fetch requires an index`, which this handler swallows as "contig not in VCF". The profile is left with zero variants, `assumes_full_coverage=True`, and the classifier returns a call. `.vcf` is an accepted extension (`cli.py:142`), and an uncompressed VCF can never have a tabix index, so every plain `.vcf` input is affected.
- **Repro (reviewer-verified):** `$S/cases/plain.vcf` is the 30-SNP L3e1 VCF; `idx.vcf.gz` is the same file bgzipped and tabix-indexed; `noidx.vcf.gz` is bgzipped only.
  ```
  cd $S/cases
  $E classify plain.vcf    --tree-type rcrs -q   # L3e1  H77   0.0713 low   exit 0
  $E classify noidx.vcf.gz --tree-type rcrs -q   # L3e1  H77   0.0713 low   exit 0
  $E classify idx.vcf.gz   --tree-type rcrs -q   # L3e1  L3e1  1.0000 high  exit 0
  $E info plain.vcf     # Positions covered: 0 / Coverage: 100.0% / Variants from reference: 0
  $E info idx.vcf.gz    # Positions covered: 30 / Variants from reference: 30
  ```
  A header-only VCF (`empty.vcf`) gives the same `H77 0.0713 low`, so the two cases cannot be told apart from the output.
- **Fix:** Iterate the file directly (`for record in vcf:` with a contig filter) when there is no index, and use `fetch` only when `vcf.index` or a `.tbi`/`.csi` exists. Catch nothing here: a contig that is absent from the header is a different, explicit check. Add tests for plain, bgzipped-unindexed and indexed VCF that assert identical results.

---

## P1

### P1-1. A read-only install cannot run at all: the FASTA index is not packaged and is written into `site-packages` on first use
- **Where:** `pyproject.toml` `[tool.setuptools.package-data]` lists `data/reference/*.fasta` only. `evehap/data/reference/rCRS.fasta.fai` is tracked in git but is in neither the wheel nor the sdist nor the bioconda package (`diff -rq` of each against the tag: `Only in .../evehap/data/reference: rCRS.fasta.fai`). `cli.py:326` opens the reference with `pysam.FastaFile`, which then builds the index next to the FASTA.
- **Repro (reviewer-verified)** in a scratch venv with the wheel:
  ```
  D=$S/wv/lib/python3.12/site-packages/evehap/data/reference; rm -f $D/rCRS.fasta.fai; chmod a-w $D
  $S/wv/bin/evehap classify $S/bam/H1a.fasta --tree-type rcrs -q
  [E::fai_build3_core] Failed to open FASTA index .../evehap/data/reference/rCRS.fasta.fai : Permission denied
  Error loading reference: error when opening file `.../rCRS.fasta`
  exit 1
  ```
  This is the state of a system-wide pip install run by another user, a shared conda environment or HPC module, and a Singularity/Apptainer image (read-only by default; suspected for the biocontainer, since the mechanism is the same). The first user with write access silently "fixes" it for everyone, and two first runs in parallel race on writing the file.
- **Fix:** Add `data/reference/*.fai` to package-data. Better, read the 16.5 kb reference with plain Python and stop depending on an on-disk index. Add a CI test that runs `classify` from a wheel installed into a read-only directory.

### P1-2. Exit codes do not distinguish success from failure
All reviewer-verified from `$S/cases` (`B=$S/bam`):

| Command | Observed | Problem |
|---|---|---|
| `classify $B/H1a.fasta garbage.bam what.xyz $B/L3e1.fasta --tree-type rcrs -q -o mixed.tsv` | exit 0; `mixed.tsv` has 2 rows | Two of four inputs failed. The output has no row for them and the exit code says success (`cli.py:376-378`, `355-357`). The same happens on stdout without `-o`. |
| `damage garbage.bam` | prints `Reads analyzed: 0` and `✓ Damage patterns consistent with modern DNA`, exit 0 | An unreadable file is reported as modern DNA. Same for an unindexed BAM and for a FASTA passed by mistake. Both workflows redirect this text into `{sample}.damage.txt`. |
| `info garbage.bam` | `Error reading file: ...`, exit 0 | `cli.py:460-461` never sets a failing status. |
| `classify bad.hsd` (garbage rows) | row `x  unknown  0.0000 low`, exit 0 | A parse failure is reported as a call of `unknown`. |
| `classify $B/H1a.fasta --tree-type rcrs --tree emptyobj.json` (`{}`) | `H1a  unknown  0.0000 low`, exit 0 | A tree with no haplogroups is accepted. |
| every real failure (bad input, bad tree, bad reference, no result) | exit 1 | One code for everything; usage errors are 2 (click). |
| Ctrl-C | `Aborted!`, exit 1, no output file | Same code as a failed input; should be 130. |
| `download` with any failed resource | exit 0 | See P1-5. |

- **Fix:** Define and document codes (0 all inputs classified, 1 at least one input failed, 2 usage, 3 bad reference data, 130 interrupted). Emit a row for each failed input with a `status`/`error` column so the table can be joined back to the inputs, and add an input-path column. Make `damage` and `info` raise on unreadable input. Refuse a tree with zero haplogroups.

### P1-3. Output-path errors print a traceback after all the work is done; existing files are overwritten without notice
- **Where:** `cli.py:387-389`, outside any `try`.
- **Repro (reviewer-verified):**
  ```
  $E classify $B/H1a.fasta --tree-type rcrs -q -o /nonexistent/dir/out.tsv
    ... File ".../evehap/cli.py", line 388, in classify
    FileNotFoundError: [Errno 2] No such file or directory: '/nonexistent/dir/out.tsv'      exit 1
  $E classify $B/H1a.fasta --tree-type rcrs -q -o $S/cases        # IsADirectoryError traceback
  echo PRECIOUS > keep.tsv; $E classify $B/H1a.fasta --tree-type rcrs -q -o keep.tsv   # silently replaced
  $E download --outdir /nonexistent_root_dir/x --resource rcrs    # OSError traceback from Path.mkdir
  ```
  The write is not atomic (`open(output, "w")` then `write`), so an interrupted or failed write leaves a truncated file under the final name.
- **Fix:** Validate the output path before classification starts. Write to a temporary file in the same directory and `os.replace` it. Catch `OSError` and print one line. Consider `--force` for overwriting.

### P1-4. Only the first record of a multi-sample input is classified, with no warning
- **Where:** `evehap/adapters/fasta.py:411-417` (`sequence_index` defaults to 0), `evehap/adapters/hsd.py:144-160` ("None = first sample"), `evehap/adapters/vcf.py:115-116` (`samples[0]`).
- **Repro (reviewer-verified):** `cat $B/L3e1.fasta $B/H1a.fasta > multi.fasta; $E classify multi.fasta --tree-type rcrs -q` prints one row (L3e1). The same with `multi.hsd`. A multi-sample VCF without `--sample-id` reports only the first sample. Exit 0 in each case.
- **Why it matters:** HSD and multi-FASTA are batch formats by nature; a user who passes a 500-sample file gets one row and no indication that 499 were skipped. `--sample-id` does not apply to FASTA.
- **Fix:** Classify every record by default, one row each. Keep `--sample-id` as a filter and make it work for all three formats.

### P1-5. `evehap download`: no integrity checks, no pinned versions, exit 0 on failure, an HTML page accepted as data
- **Where:** `cli.py:52-85` (URLs), `cli.py:492-505`, `cli.py:676-713`.
- **Repro (reviewer-verified)** with a local server and the URL table patched to point at it (`$S/scripts/dlsrv.py`):
  ```
  404                    ✗ Failed: HTTP Error 404: Not Found                 exit 0
  connection refused     ✗ Failed: <urlopen error [Errno 61] ...>            exit 0
  200 text/html page     ✓ Downloaded (0.1 KB)  -> saved as rCRS.fasta       exit 0
     rerun               ✓ rcrs: Already exists at out_html/rCRS.fasta       (bad file kept for good)
  truncated body         ✗ Error: IncompleteRead(406 bytes read, ...)        exit 0, no file left (good)
  no Content-Length      ✗ Error: int() argument must be ... not 'NoneType'  exit 0, download never attempted
  1 byte per second      ran 40 s until the server closed                    exit 0
  ```
  - `cli.py:693`: `remote_meta.get("content_length", 0)` returns `None` when the HEAD succeeded without that header, so `int(None)` aborts the download. Any proxy or CDN that omits Content-Length on HEAD breaks the command.
  - `timeout=60` (`cli.py:697`) is a per-read socket timeout. A trickling server holds the command open indefinitely.
  - The whole body is read into memory (`response.read()`), then written non-atomically.
  - There is no sha256 anywhere. The mitoLeaf URLs are an unversioned "latest" on GitHub Pages (`tree.json` Last-Modified 19 Aug 2026 today, sha256 `bc881ced...`). Two users a month apart get different trees, and no output field records which tree was used.
  - `download --list` fails with `Missing option '--outdir'` (exit 2), although README lines 176-186 show `download` without `--outdir`.
- **What is fine:** all five URLs are https and currently return 200; TLS verification is the urllib default; destination file names are fixed strings from the table, so there is no path traversal from server-controlled data; the downloaded `rCRS.fasta` is byte-identical to the bundled one.
- **The printed next step does not work:** after a successful download the command prints `evehap classify sample.bam --tree real/mitoleaf_tree.json --reference real/rCRS.fasta`, which fails with `Error: Missing option '--tree-type'` (exit 2). With `--tree-type rcrs` added, the mitoLeaf tree gives different calls from the bundled tree on the same synthetic inputs (`B4a1a1.fasta` → `B4a1a1a7 0.6917 low`; `L3e1.fasta` → `L3e1f1 0.7459 medium`), and the rCRS weights file is applied to a tree it was not built for (`cli.py:304-308`). No validation of this path exists in the repo.
- **Fix:** Pin each resource to an immutable URL (a mitoLeaf commit or release, or a Zenodo deposit) with a sha256 and size in the table; verify after download; write to `.part` and rename; exit non-zero if anything failed; set an overall deadline; record the tree's sha256 and source in every result. Until the mitoLeaf path is validated, label it experimental.

### P1-6. Both workflows fail on their first command
- **Where:** `pipelines/nextflow/main.nf:96-123`, `pipelines/snakemake/Snakefile:92-103, 125-129`, `pipelines/README.md`, `pipelines/snakemake/config.yaml`.
- **What happens:** Both build `evehap classify <file> --tree <rsrs|rcrs> --reference rcrs --method auto ...`. The CLI now requires `--tree-type`, and `--tree` only takes a file path.
- **Repro (reviewer-verified for the rendered command; the workflows themselves were not run):**
  ```
  $E classify $B/H1a.bam --tree rsrs --reference rcrs --method auto -q --output-format tsv -o out.tsv
  Error: Missing option '--tree-type'. Choose from: rcrs, rsrs                       exit 2
  $E classify $B/H1a.bam --tree-type rsrs --tree rsrs --reference rcrs -q
  Error: Tree file not found: rsrs                                                   exit 1
  ```
  The README has the same problem: no occurrence of `--tree-type` in `README.md` or `pipelines/` (`grep -rn tree-type README.md pipelines` returns nothing), so every documented `classify` example exits 2.
- **Further workflow defects:**
  - **BAM index not staged (Nextflow).** `main.nf:89` declares `path(input_file)` only, so the `.bai` is not linked into the work directory. Verified equivalent: a BAM symlinked alone into an empty directory gives `Error: Failed to count coverage for chrM: fetch called on bamfile without index`, exit 1. Indexed VCFs have the same problem and then fall into P0-2 (wrong call, exit 0).
  - **No software provisioning.** No container (`nextflow.config:27` is commented out, yet `-profile docker` and `-profile singularity` are documented), no conda directive, no pinned version. `profiles/slurm/config.yaml:25` sets `use-conda: true` with no `conda:` in any rule.
  - **Unquoted interpolation.** `${input_file}`, `${sample_id}`, `{input}` and `{output}` go into the shell unquoted. Verified with a file named `my sample.fasta`: `Path 'my' does not exist`. A file name containing `;` or `$(...)` is executed by the shell. The names are operator-supplied, so this is low risk, but it is one `:q` (Snakemake) or `'${...}'` (Nextflow) away from correct.
  - **Sample-id collisions (Snakemake).** `Snakefile:65-71` keys `SAMPLES` on the stem, so `s1.bam` and `s1.fasta` silently overwrite each other; `sample_id.replace(".MT", "")` removes the substring anywhere in the name.
  - **Each sample is classified twice** (TSV then JSON) in both workflows.
  - **`damage` never fails** (P1-2), so the damage reports can be meaningless without any task failing.
  - **Suspected:** `nextflow.config:88-102` enables report, timeline and trace without `overwrite = true`, which makes a second run into the same `outdir` fail on current Nextflow. `rule all_damage` (`Snakefile:184-187`) is not reachable from `rule all`.
- **Fix:** Add `--tree-type` and drop the fake `--tree rsrs`. Stage indexes (`tuple val(id), path(bam), path(bai)`). Pin `bioconda::evehap=<version>` and the matching biocontainer by digest. Quote every interpolation. Add `--output-format` support for writing both formats in one run. Add `nextflow run -stub`/`snakemake -n` plus one real two-sample run to CI.

### P1-7. The cited DOI does not exist
- **Where:** `CITATION.cff:8` (`doi: "10.5281/zenodo.18305868"`), `README.md:477`.
- **Repro (reviewer-verified, 2 Dec 2026):** `curl -sL -o /dev/null -w "%{http_code}" https://doi.org/10.5281/zenodo.18305868` → `404`; `curl -s https://zenodo.org/api/records/18305868` → `{"status": 404, "message": "The persistent identifier is not registered."}`.
- **Why it matters:** The README asks users to cite this DOI. A paper that does so carries a dead reference, and there is no archived copy of the released code or bundled data.
- **Fix:** Publish the Zenodo record (or remove the DOI until it exists), then put the concept DOI in `CITATION.cff` and the README. Add `version:` and `date-released:` to `CITATION.cff`.

### P1-8. Version and licence metadata disagree across the release
All reviewer-verified:

| Source | Version | Licence |
|---|---|---|
| `pyproject.toml:7,10`, wheel METADATA, PyPI JSON, git tag `v0.1.1`, GitHub release | 0.1.1 | PolyForm Noncommercial 1.0.0 |
| `evehap/__init__.py:3` (`__version__`) | **0.1.0** | |
| `evehap --version` (`cli.py:186`), `evehap version` (`cli.py:733`), in the PyPI wheel too | **0.1.0** | |
| `pipelines/nextflow/nextflow.config:84` | 0.1.0 | |
| `CITATION.cff:9` | (none) | **MIT** |
| bioconda `meta.yaml` | 0.1.1, sha256 `f02a2c13...` (matches the PyPI sdist) | PolyForm-Noncommercial-1.0.0 |
| PyPI 0.1.0 (yanked, reason "Incorrect license", files removed) | 0.1.0 | MIT |
| GitHub repo licence detection | | `NOASSERTION` |

- **What happens:** `pip install evehap==0.1.1 && evehap --version` prints `evehap, version 0.1.0`. Bug reports, methods sections and the bioconda test (`evehap version`) all record the wrong version. `CITATION.cff` states a licence the software is not under.
- **Also wrong in `evehap version`:** it says the rCRS tree has "~2400 haplogroups" (`cli.py:746`); the loader reports 6381, and the file is PhyloTree-FU 1.2 with 6,380 (see Licensing). It advertises `--tree rsrs` and `--reference rcrs`, which are not valid (P1-6).
- **Published artefacts versus tag:** the PyPI wheel and sdist `evehap/` trees and the bioconda package are identical to the tag except for the missing `.fai` (P1-1). The GitHub release carries the same two files.
- **Fix:** Single-source the version (`version = {attr = "evehap.__version__"}` or `importlib.metadata.version("evehap")` in `cli.py`), and add a test that `--version` equals the package metadata. Correct `CITATION.cff`. Whatever licence is chosen, state it in one place and derive the rest.

### P1-9. CI has never run, would fail today, and there is no release workflow
- **Where:** `.github/workflows/ci.yml`, `.github/workflows/validation.yml`.
- **Never run (reviewer-verified):** `gh api repos/trianglegrrl/eveHap/actions/runs -q .total_count` → `0`; `gh run list` is empty. Both workflows are listed as active. v0.1.0 and v0.1.1 were built and uploaded by hand.
- **Lint job fails with current tools (reviewer-verified on a clean export, Python 3.11, mypy 2.4.1, pysam 0.24.1):** `ruff check evehap/` and `black --check evehap/` pass; `mypy evehap/ --ignore-missing-imports` reports `Found 15 errors in 2 files` (`vcf.py:190-227`, `bam.py:130`) and warns `python_version: Python 3.9 is not supported`. `build` has `needs: [lint, test]`, so it never runs. Tool versions are unpinned, so the result depends on the day.
- **Test job:** `pytest tests/ ...` gives `150 passed, 20 skipped, 23 deselected`. The 20 skips are tests that need data at `/home/a/mtdna_poc/...`; the 23 deselected are the integration tests. Coverage is uploaded from `coverage.xml`, which nothing produces (no `--cov` flag; verified the file is absent after the run). The matrix is 3.8-3.12 on Ubuntu only; the wheel installs and the same tests pass on 3.8, 3.13 and 3.14 (verified with uv venvs), but 3.13/3.14 are not in the classifiers or matrix. `apt-get install libhts-dev` is unnecessary (pysam wheels bundle htslib).
- **Nothing tests the built package.** Tests run against `pip install -e .`, which is exactly why P0-1 and P1-1 were never seen.
- **`validation.yml` cannot work (reviewer-verified locally):** `python -m validation.run_validation` fails with `ModuleNotFoundError: No module named 'yaml'` (PyYAML is not in the `validation` extra). With PyYAML added it fails on `/home/a/mtdna_poc/data/...` paths from `validation/config.yaml`, prints `No datasets validated`, exit 1. The data download step is commented out. The final step `Check validation passed` is an unconditional `echo`. Haplogrep3 is fetched with `wget` with no checksum. `${{ github.event.inputs.* }}` is interpolated straight into a `run:` script (script injection pattern; only people with write access can trigger it, so low risk, but pass it through `env:` instead).
- **Hygiene:** actions are pinned to tags (`@v4`, `@v5`), not SHAs; there is no `permissions:` block; no concurrency group.
- **No release workflow:** no trusted publishing, no attestations, no check that the tag matches the version (see P1-8).
- **Fix:** Get CI green and required on `main`. Pin tool versions in the `dev` extra or a lock file. Add a job that builds the sdist and wheel, installs the wheel in a clean environment, and runs the tests and a classify smoke test from outside the source tree. Add a tag-triggered release job using PyPI trusted publishing. Make the validation workflow either real (public data, pinned checksums, a real pass/fail) or delete it.

### P1-10. An unrelated or oversized FASTA consumes gigabytes and minutes before failing
- **Where:** `evehap/adapters/fasta.py:119-201` (global pairwise alignment whenever length differs from rCRS or more than a threshold of sites differ).
- **Repro (reviewer-verified, `$S/scripts/bigfa.py`, random sequence):**
  ```
  16,569 bp   7.3 s   exit 1   Error: number of optimal alignments is larger than 9223372036854775807
  50,000 bp  20.0 s   exit 1   same error
  200,000 bp  killed after 45 s; peak RSS of the children 7.15 GB
  3,000,000 bp  still running after 60 s, killed
  ```
- **Why it matters:** Passing a whole-genome FASTA, a chromosome, or a non-human mitogenome by mistake is an ordinary user error. On a shared node it takes the job's memory with it. The error for a same-length unrelated sequence is an internal Biopython message.
- **Fix:** Reject sequences outside a plausible length window (for example 15-18 kb) before aligning, with a clear message. Cap the alignment and report "sequence is too divergent from rCRS" instead of the raw error.

### P1-11. The sdist ships two of the test files and none of what they need
- **Where:** no `MANIFEST.in`. The sdist (mine and the one on PyPI) contains `tests/test_cli.py` and `tests/test_damage_filter.py` only: no `conftest.py`, no `tests/fixtures/`, no `tests/test_core/`, `tests/test_adapters/`, `scripts/`, `validation/`, `pipelines/`, `CITATION.cff` or `SPEC.md`.
- **Repro (reviewer-verified):** `tar tzf $S/dist/evehap-0.1.1.tar.gz`; running `pytest tests` in the unpacked sdist gives `23 passed, 3 skipped` out of the repo's 193 tests. It passes, but a downstream packager believes they tested the package. The bioconda recipe builds from this sdist and tests only `evehap --help` and `evehap version`.
- **Fix:** Add a `MANIFEST.in` (`graft tests`, `include CITATION.cff`, the upstream data notices from the Licensing section), or exclude tests from the sdist entirely. Extend the bioconda test with one real classification of a bundled example and an assertion on the output.

---

## P2

### P2-1. Repository data is duplicated and partly unused
`data/` (6.9 MB) and `evehap/data/` (4.4 MB) both hold the trees and weights. Verified by sha256: `data/phylotree/tree.xml` = `data/phylotree/tree-rcrs.xml` = `evehap/data/phylotree/tree-rcrs.xml` (`07275e7a...`); the same for `weights.txt`/`weights-rcrs.txt` and for the RSRS pair. `data/reference/` has three copies of rCRS under different contig names and an `RSRS.fasta.fai` with no FASTA. Only `evehap/data/` is packaged, but the code reads the repo-root copy (P0-1). Keep one copy, inside the package. The wheel is 427 kB (4.8 MB unpacked), which is fine. `mtdna_poc.code-workspace` is an editor file pointing at `..`.

### P2-2. Packaging metadata
All reviewer-verified from the build log and METADATA:
- `license = {text = ...}` and the `License :: Other/Proprietary License` classifier are deprecated. setuptools warns: "By 2027-Feb-18, you need to update your project ... or your builds will no longer be supported." Use an SPDX expression (`LicenseRef-PolyForm-Noncommercial-1.0.0` today, `MIT` later) with `license-files`, and `setuptools>=77`.
- `requires-python = ">=3.8"`: 3.8 and 3.9 are past end of life. The wheel does install and pass on 3.8 (resolving to pysam 0.24.0, biopython 1.83, numpy 1.24.4), but the minimum declared versions (`pysam>=0.21.0`, `biopython>=1.80`, `click>=8.0`) are untested, and there are no upper bounds.
- `requirements.txt` disagrees with `pyproject.toml`: it lists `pyfaidx`, `numpy` and `pandas`, none of which `evehap/` imports, and omits `biopython`, which `fasta.py:93` imports for any FASTA that needs alignment. Delete the file or generate it.
- `validation` extra lacks `pyyaml` (P1-9).
- `authors = [{name = "eveHap Authors"}]` with no contact; `CITATION.cff` has the same anonymous author. A citable tool needs a named, reachable maintainer.
- `Development Status :: 4 - Beta` on a 0.1.x with these findings is generous; `3 - Alpha` is honest.

### P2-3. Tracebacks and raw library errors reach the user
Besides P1-3: htslib writes `[E::hts_hopen] Failed to open file ...` and `[E::idx_find_and_load] Could not retrieve index file ...` straight to stderr even with `-q`. `--tree list.json` gives `Error loading phylotree: 'list' object has no attribute 'get'`; a deeply nested JSON gives `maximum recursion depth exceeded` (recursive parser at `phylotree.py:252-300`, also a limit for any tree deeper than about 1000 levels). `--format bogus` is accepted by click and fails per file (`cli.py:205-209` should be a `click.Choice`). `--top-n -5` is accepted. A missing index says `fetch called on bamfile without index` without telling the user to run `samtools index`. There is no `--debug` flag to get a traceback when one is wanted, and no logging.

### P2-4. Output fields are not sanitised and not self-describing
- `to_tsv_row` (`evehap/output/result.py:91-108`) writes `sample_id` and warnings verbatim. FASTA ids are cut at the first whitespace and BAM/VCF ids come from file names or the VCF header, so tabs and newlines could not be injected in the cases tried (verified with a FASTA header containing a tab, ANSI escape and shell text, and with a file name containing a tab and newline: output rows stayed intact). A sample id beginning with `=`, `+`, `-` or `@` is still passed through to a table that will be opened in Excel. Strip or quote control characters and leading formula characters.
- Depth is printed as `9.945648891841294` and as an empty string when it is 0 or absent (`result.py:104`, truthiness test).
- No row records the input path, tree name and hash, reference, eveHap version or parameters. Two runs with different trees produce indistinguishable tables.
- `LOW_DEPTH` is raised at 10x mean depth for a full-coverage BAM, alongside `quality=high`.

### P2-5. XML and JSON parsing safety
Checked, and acceptable for operator-supplied files:
- `xml.etree.ElementTree.parse` (`phylotree.py:330`) with the bundled expat 2.6.3 rejects a billion-laughs document (`limit on input amplification factor (from DTD and entities) breached`, 0.25 s, 32 MB) and an external entity (`reference to external entity in attribute`). Verified with `$S/cases/bomb.xml` and `xxe.xml`. This protection depends on the expat the interpreter links against; on Python 3.8 with an old system expat it is weaker. Since the tree format needs no DTD, use `defusedxml` or reject any document with a DOCTYPE.
- No `pickle`, `eval`, `exec`, `os.system` or `shell=True` in `evehap/`. `subprocess` is used only in `scripts/` and `validation/` with argument lists. `yaml.safe_load` is used in validation.
- `_parse_mitoleaf_node` trusts structure: duplicate `name` values silently overwrite `self.nodes[...]` (`phylotree.py:271`), unparseable mutations are silently dropped (`phylotree.py:292-294`).

### P2-6. `download` metadata files and update check
`_save_metadata` (`cli.py:508-516`) mutates its argument and writes hidden `.name.meta` files with no hash of the content, so `--check-updates` compares server headers only and reports "Up to date" for a locally corrupted file. `_get_remote_metadata` swallows every exception (`cli.py:504-505`), so offline `--check-updates` prints "Up to date" for everything (suspected from the code: `_check_update_available` returns `False` when the remote metadata is empty). Record sha256 and compare that.

### P2-7. Git history and identities
Read-only checks: `.git` is 2.8 MB (pack 527 kB); the largest blobs are the two tree XML files. A grep of `git log --all -p` for common token and key patterns (AWS, GitHub, Slack, private-key headers, `api_key=`, `password=`, `token=`) found nothing. History contains two author identities: a pseudonymous handle with a personal address (8 commits) and a real name with a work address (2 commits, `0ddd658`, `a9fbc7f`). If the project is meant to be pseudonymous or independent of the employer, that is already public and worth a deliberate decision; add a `.mailmap` either way. Thirty-nine added lines hard-code `/home/a/mtdna_poc/...` or `/home/a/anaconda3/...` in `validation/`, `tests/` and `scripts/` (still present at HEAD), which is why none of the validation can be rerun by anyone else. There is no `v0.1.0` tag for the release that was published and yanked.

### P2-8. Test fixtures have no stated provenance
`tests/fixtures/ERR1341819.chrM.bam` and `ERR1341839.chrM.bam` are real human mtDNA reads from ENA runs, committed without a note on the study, its data-use terms or how the subsets were made. They are tiny (2 kB and 4 kB, about 2% coverage) and not in the wheel. Add a `tests/fixtures/README` with accession, study and the exact extraction command, or replace them with synthetic BAMs generated from the tree (as this review did), which also gives the tests a known truth.

### P2-9. Licence statements inside the repo
`LICENSE`, `pyproject.toml`, the README, PyPI and bioconda say PolyForm Noncommercial 1.0.0. `CITATION.cff` says MIT. Commit `4b0bc9e` ("Release v0.1.0") declared MIT in `pyproject.toml` with no `LICENSE` file in the tree, and that state was published to PyPI as 0.1.0 before being yanked; anyone who obtained 0.1.0 holds it under MIT. The wheel ships third-party MIT data without the upstream copyright notice (next section). PolyForm Noncommercial is not OSI-approved, so `License :: Other/Proprietary License` is the right classifier for now.

---

## Licensing: can the bundled data go into an MIT-licensed package?

Short answer: **yes for everything that is bundled today, on condition that the upstream MIT notices are shipped with it.** They are not shipped at present, so the current release already misses a condition of the upstream licence, whatever eveHap's own licence is.

| Bundled item | Actual origin (verified) | Stated terms | Inside an MIT package |
|---|---|---|---|
| `evehap/data/phylotree/tree-rcrs.xml`, `weights-rcrs.txt` | Byte-identical (sha256 `07275e7a...`, `5328a963...`) to `src/tree.xml` and `src/weights.txt` in <https://github.com/genepi/phylotree-fu-rcrs> at commit `75fde97` (19 Dec 2022; the latest upstream release tag is 1.3, the bundled `tree.yaml` says version 1.2). This is **PhyloTree 17 Forensic Update 1.2** (Dür, Huber and Parson 2021), 6,380 haplogroups. It is not "PhyloTree Build 17" as the README implies. | Repo `LICENSE`: "MIT License / Copyright (c) 2022 Institute of Genetic Epidemiology / Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files ..." | **Clearly allowed**, provided "The above copyright notice and this permission notice shall be included in all copies or substantial portions". |
| `evehap/data/phylotree/tree-rsrs.xml`, `weights-rsrs.txt` | Byte-identical (sha256 `6f517e79...`, `c58538f6...`) to `src/tree.xml` and `src/weights.txt` in <https://github.com/genepi/phylotree-rsrs-17> at commit `1b6e677` (19 Dec 2022; latest upstream release tag 17.2). PhyloTree Build 17, RSRS-oriented, 5,435 haplogroups. | Same MIT text, same copyright holder. | **Clearly allowed**, same condition. |
| The PhyloTree content underneath both trees | <https://www.phylotree.org/> | The site has no licence or terms page. Its only statement is: "Please cite the mtDNA tree as follows: van Oven M, Kayser M. 2009. Updated comprehensive phylogenetic tree of global human mitochondrial DNA variation. Hum Mutat 30(2):E386-E394. http://www.phylotree.org. doi:10.1002/humu.20921". | **Unclear if taken directly from phylotree.org** (no grant of any kind). eveHap does not take it from there; it takes genepi's MIT-licensed encoding, the one Haplogrep 3 distributes. Cite van Oven and Kayser, and Dür et al. for the FU tree, and keep genepi as the documented source. |
| `evehap/data/reference/rCRS.fasta` | Byte-identical to <https://www.phylotree.org/resources/rCRS.fasta>; the sequence equals GenBank NC_012920.1 fetched from NCBI today (16,569 bp, identical). | NCBI, <https://www.ncbi.nlm.nih.gov/home/about/policies/>: "NCBI itself places no restrictions on the use or distribution of the data contained therein. Nor do we accept data when the submitter has requested restrictions on reuse or redistribution. However, some submitters of the original data ... may claim patent, copyright, or other intellectual property rights in all or a portion of the data". | **Allowed in practice.** It is the standard public reference, redistributed by every mtDNA tool. For a clean record, state NC_012920.1 from NCBI as the source rather than the phylotree.org file, which carries no terms. |
| mitoLeaf `tree.json`, `hgmotifs.json`, `mito_representatives.csv` | **Not bundled.** Fetched at run time by `evehap download` from <https://forensicgenomics.github.io/mitoLeaf/data/> (source repo <https://github.com/forensicgenomics/mitoLeaf>, files under `docs/data/`). | Repo README: "This project is licensed under the Mozilla Public License 2.0". Site: "Please cite our work if you use this resource" (Huber, Hurmer, Dür, Parson, mitoLEAF). | **No constraint on eveHap's licence while it is only downloaded by the user.** If it were bundled later: MPL-2.0 is file-level copyleft, so the files could ship inside an MIT package but would stay under MPL-2.0 with their notice; that is allowed, with conditions. Whether the repo's MPL covers the data files as well as the code is not stated explicitly, so ask the authors before bundling. |
| `RSRS.fasta` | Not bundled; downloaded from phylotree.org. | None stated (see PhyloTree row). | Not applicable while unbundled. **Unclear** if bundled. |
| `data/phylotree/phylotree-fu-rcrs.yaml` (repo only) | genepi/phylotree-fu-rcrs `tree.yaml`. | MIT, as above. | Clearly allowed with notice. Not in the wheel. |
| `data/dbsnp/mtdna_rsids.tsv` (repo only) | Derived from dbSNP by `scripts/generate_rsid_lookup.py`. | NCBI policy quoted above. | Allowed in practice. Not in the wheel. |
| `tests/fixtures/*.bam` (repo only) | ENA runs ERR1341819, ERR1341839. | Not recorded in the repo. | **Unclear** until the study's terms are noted (P2-8). Not in the wheel. |

**What to do before switching to MIT:**
1. Add `evehap/data/NOTICE` (or `THIRD_PARTY_LICENSES`) containing the genepi MIT text and copyright line, the source repositories and commits above, and the citations (van Oven and Kayser 2009; Dür et al. 2021; Weissensteiner et al. 2016; Schönherr et al. 2023; Andrews et al. 1999 for rCRS). List it in `license-files` so it lands in the wheel, sdist and conda package. This is needed under the current licence too.
2. Correct the README and `evehap version`: the rCRS tree is PhyloTree-FU 1.2 with 6,380 haplogroups, not "~2400".
3. Record each data file's sha256 and upstream commit in the package and print them in `evehap version`.
4. The classifier reimplements Haplogrep's Kulczynski approach and uses its weights; Haplogrep 3 is MIT (<https://github.com/genepi/haplogrep3>). Attribution in the NOTICE covers it.
5. Relicensing is the copyright holder's call. Both git identities belong to the owner as far as the history shows, so there are no third-party contributors to ask.

**Dependency licences (from installed metadata):** click 8.5.1 BSD-3-Clause; pysam 0.24.1 MIT (bundles htslib, MIT/BSD); biopython 1.88 Biopython License Agreement (BSD-3-Clause-style, dual-licensed); numpy 2.5.5 (transitive via biopython) BSD-3-Clause and other permissive terms. Validation extra: tqdm (MPL-2.0 AND MIT), pandas (BSD-3-Clause), tabulate (MIT). Nothing copyleft that would constrain an MIT release. One mismatch with the present licence: bioconda and PyPI distribute a noncommercial-only package, which is permitted by both, but commercial users of bioconda cannot use it and nothing at install time tells them.

---

## Checked and found OK (so other reviewers don't re-check)
- The PyPI wheel, PyPI sdist and bioconda package contain the same `evehap/` code as tag `v0.1.1` (`diff -rq`), apart from the missing `.fai`. The bioconda recipe's sha256 matches the PyPI sdist, and its licence field matches `LICENSE`.
- Bundled trees and weights are byte-identical to genepi upstream; bundled rCRS equals NC_012920.1.
- Missing input path: click reports it, exit 2. Empty BAM, truncated BAM (`no BGZF EOF marker; file may be truncated`), random bytes, unindexed BAM, empty FASTA, empty HSD, unknown `--sample-id`: one-line error, exit 1, no traceback.
- Ctrl-C during a multi-file run: `Aborted!`, no partial output file written.
- A truncated or failed download leaves no partial file under the final name.
- Run time and memory for normal inputs: 0.28 s and 74 MB for a 10x BAM, the same for a FASTA.
- Wheel installs and the unit tests pass on Python 3.8, 3.12, 3.13 and 3.14.
- No secrets in git history; no large binaries.

## Not done
- Nextflow and Snakemake were not executed (not installed); P1-6 rests on the rendered command lines and on reading the workflow files.
- CRAM input, and BAMs whose contig is named `rCRS` or `NC_012920.1`, were not tried against P0-1.
- `--damage-filter` and `--method traversal` were not compared between wheel and checkout.
- No dependency vulnerability scan (`pip-audit`), no `bandit` run, no wheel reproducibility check (`SOURCE_DATE_EPOCH`).
- The biocontainer image for evehap was not pulled; the read-only failure in P1-1 was reproduced in a venv, not in Singularity.
- Windows was not tested.
- The licence of the article data behind PhyloTree-FU (Dür et al. 2021, Int J Mol Sci) and the mitoLEAF paper's data statement were not read; the table relies on the repositories' own licence files.
