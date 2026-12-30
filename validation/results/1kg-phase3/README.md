# 1000 Genomes phase 3 mtDNA: eveHap against Haplogrep 3

**This is concordance with Haplogrep 3, not accuracy.** Both tools read the same input with the
same tree and weights. Where they agree, both may still be wrong. Where they disagree, either one
may be wrong.

Downloads and Haplogrep 3 ran on 2026-12-07 on a GCP VM (`popmix-fast`). eveHap was re-run on
2026-12-30 from the same inputs and the same Haplogrep 3 outputs, at commit
`331e8ff15900e5b71e275b78a804892e21595e17`, version 2.0.0rc2, after the count rule on complete
input (TASKS.md A42; `../a42/README.md`). The harness is the reviewed one: every expected
sample counts in n, rows for the same sample twice are refused, and the CLI must run the same
eveHap the harness imports. The commands are in `../rerun.sh`. The runs before it are in this
file's git history: the first at `a4a6dff`, the one at
`b9cabb9938a51fa792f591f90daaf69e458c3c20` (1.0.0.dev0, 2026-12-08), which TASKS.md calls C3,
and the one at `20131fb91948e0836c34c640e6d42c20f03b3b5a` (2.0.0rc1, 2026-12-29), the release
candidate's proof (`../rc1/README.md`).

## Inputs

| File | URL | Bytes | sha256 | Last-Modified |
|---|---|---|---|---|
| chrMT VCF | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz | 206,142 | `ab1a8264c49c15728905d60dd11c881697ffcfe88f0437cfe01ad07a4e74c726` | 2016-05-05 |
| chrMT FASTA | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/MT/chrMT_sequences_2534.20160505.fasta.gz | 2,529,808 | `43751e522a83b79de11347669d35a6f9ea52abdb8da17dfc66e4e3614dad3f39` | 2016-05-05 |

`MANIFEST.tsv` lists every file fetched for this run: the READMEs, the index, the tools, the time
each was fetched and its MD5. EBI publishes no checksum for these files, so the sha256 values are
ours, taken at download. Terms: IGSR data reuse, under the Fort Lauderdale principles.

The FASTA holds the curated sequences of 2,534 people (`README_20160505_chrMT_calls`). The VCF was
made from them with callMom. Every VCF record has FILTER `fa`, not `PASS`, so eveHap is run with
`--include-filtered`. The FASTA is aligned to rCRS: 16,569 columns, `-` for a deletion, CRLF line
ends and a few lower-case bases. It cannot hold insertions. Haplogrep 3 refuses `-`, so both tools
read the same copy with the gaps removed, upper case and LF line ends (sha256
`6df01302aaa70a594c3c8e544529f3b5bd200839f82f32691815d833c1db07e4`; see `run.sh`).

## Tools

- **Haplogrep 3.3.2.** Downloaded `haplogrep3-3.3.2-linux.tar.gz`. Its sha256
  `957165143ddd7d6ad9f34cc3af56b784fc236081e031c99bea4a574d6ad70959` matches the GitHub release
  digest. It ran on Temurin JRE 21.0.13.1+2, whose sha256
  `18f44fab9065217f3ba61d0eef8a7b5f3c3713aa7293001b0d4ac10ede3850f0` matches the Adoptium API.
- **The same trees as eveHap.** Haplogrep 3 was given trees installed from
  `genepi/phylotree-fu-rcrs` at `75fde97f82642daf1c7e619a643eaa94dd6b98ca` and
  `genepi/phylotree-rsrs-17` at `1b6e6778b836ec2dacceb03c8322f24e8dcca6d9`. In each,
  `id` and `version` in `tree.yaml` were renamed so that no stock tree is used by mistake. Their
  `tree.xml` and `weights.txt` are byte-identical to eveHap's bundled files:

  | Tree | `tree.xml` sha256 | `weights.txt` sha256 |
  |---|---|---|
  | rcrs | `07275e7a32f2d9ddb13252f357559eaa3537f677600e127f5b3a1a2c089d45be` | `5328a963015f17156754b38acc319ad1d3afdb63e83fbe50e44ebf616412cd23` |
  | rsrs | `6f517e79d3148abee3cb670017caa919f507d531d0493b6bd7f3f83140294de8` | `c58538f6cb76cf5359833336c46f7a973cb8600ee5eaf185fe016bf742686164` |

  On its first run Haplogrep 3 also downloaded its stock trees, without checksums. None of them
  was used.
- **eveHap.** `python -m validation.run_validation` ran `evehap classify` with 14 workers. The
  VCF was split by sample (`bcftools view -S`) and the FASTA by record, one share per worker.
  At `331e8ff` eveHap was not installed: the VM has no Rust toolchain to build the extension
  module, which nothing calls yet, so the harness and the CLI ran from the source tree
  (`PYTHONPATH`) with the Python of the VM's shared environment, and the harness checked that
  the CLI was that tree's (`provenance.evehap_package`).

`run.sh` holds the commands of the first run: preparing the downloaded files, Haplogrep 3 and
eveHap at `a4a6dff`. `../rerun.sh` holds the eveHap re-run these results come from.
`../../fetch.sh` downloads files and writes the manifest. The results JSON files record the
full arguments and each `evehap classify` command. In them, `~` stands for the VM user's home
directory.

## Results

Each cell gives n, %, and the 95% Wilson interval. The categories are where eveHap's call lies
relative to Haplogrep 3's:

- ancestor: eveHap is less specific.
- descendant: eveHap is more specific.

All 2,534 samples have both a row and an expected call. No row failed and no expected name was
missing from the tree.

| Input | Tree | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---|---|---|---|---|---|
| FASTA | rcrs | 2451 (96.7%, 96.0–97.3) | 37 (1.5%, 1.1–2.0) | 45 (1.8%, 1.3–2.4) | 1 (0.0%, 0.0–0.2) | 0 (0.0–0.2) |
| VCF | rcrs | 2449 (96.6%, 95.9–97.3) | 40 (1.6%, 1.2–2.1) | 44 (1.7%, 1.3–2.3) | 1 (0.0%, 0.0–0.2) | 0 (0.0–0.2) |
| FASTA | rsrs | 2395 (94.5%, 93.6–95.3) | 58 (2.3%, 1.8–2.9) | 73 (2.9%, 2.3–3.6) | 8 (0.3%, 0.2–0.6) | 0 (0.0–0.2) |
| VCF | rsrs | *not a valid comparison, see below* | | | | |

Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`). The rcrs file is
rooted at rCRS (H2a2a1), which reverses the branches from there to mt-MRCA.

Changes from the run at `20131fb` (old → new), all of them calls that the count rule on
complete input moved (TASKS.md A42), each to a descendant of the old call; no other row differs
in call, quality, warnings or outcome. `../a42/moved_calls.tsv` lists the FASTA rows, and the
same rows moved between `d38594e` and `331e8ff` run side by side (`../a42/README.md`):

| Input | Tree | Calls moved | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|---|
| FASTA | rcrs | 142 | 2318 → 2451 | 173 → 37 | 42 → 45 | 1 → 1 |
| VCF | rcrs | 147 | 2311 → 2449 | 181 → 40 | 41 → 44 | 1 → 1 |
| FASTA | rsrs | 102 | 2295 → 2395 | 159 → 58 | 72 → 73 | 8 → 8 |
| VCF | rsrs | 107 | 1360 → 1430 | 301 → 230 | 852 → 852 | 21 → 22 |

On rcrs, 136 FASTA calls (141 VCF) that were less specific than Haplogrep 3's now equal it, 3
that equalled it are now more specific, 2 more specific ones are deeper still, and HG00543
stays on another lineage (B5a to B5a2). Rows that warn `BACKED_OFF` went from 182 to 40 (FASTA)
and 188 to 41 (VCF) on rcrs, 143 to 41 and 148 to 41 on rsrs. The moved rows' quality went
from `medium` to `high` in 107 FASTA and 112 VCF rows on rcrs (68 and 73 on rsrs) and stayed
`medium` in 35 and 35 (34 and 34); none went down.

Changes from the run at `b9cabb9` to the one at `20131fb` (old → new), all of them the calls
that counting a multi-base insertion or deletion once moved (TASKS.md A34;
`../a34/moved_calls.tsv` lists the same samples with the same old and new calls, 43, 42, 40
and 39 of them):

| Input | Tree | Calls moved | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|---|
| FASTA | rcrs | 43 | 2357 → 2318 | 175 → 173 | 1 → 42 | 1 → 1 |
| VCF | rcrs | 42 | 2349 → 2311 | 183 → 181 | 1 → 41 | 1 → 1 |
| FASTA | rsrs | 40 | 2323 → 2295 | 165 → 159 | 38 → 72 | 8 → 8 |
| VCF | rsrs | 39 | 1351 → 1360 | 310 → 301 | 852 → 852 | 21 → 21 |

On rcrs, 41 FASTA calls (40 VCF) that agreed with Haplogrep 3 became more specific than it,
and 2 less specific calls came to agree. Haplogrep 3 weighs each deleted base on its own
(DEVIATIONS.md D16); the 30x reads of the 42 people moved on the VCF show the deletion
(`../a34/README.md`). No other call moved between the two runs. From the first run to
`b9cabb9`, VCF rcrs exact went 2183 → 2349 (86.1% → 92.7%), ancestor 344 → 183, other 6 → 1.

Files: `{fasta,vcf}.{rcrs,rsrs}.json` hold the results, one row per sample.
`vcf-vs-fasta.tsv` lists each person whose eveHap call differs between the VCF and the FASTA,
for each tree, with both sets of warnings.
`haplogrep3.{fasta,vcf}.{rcrs,rsrs}.txt` are Haplogrep 3's outputs, used as the expected files.

### What the rows show

- **Disagreements are mostly eveHap calling less specifically.** Other-lineage disagreements are
  at most 0.3% (rsrs FASTA), and 1 of 2,534 on rcrs. Every rcrs ancestor row carries
  `BACKED_OFF`, a `HOTSPOT_VARIANT` warning, or both: 37 FASTA rows and 40 VCF rows.
- **The VCF and the FASTA now give almost the same calls.** eveHap's calls differ between them
  for 3 of 2,534 people on rcrs and 5 on rsrs (`vcf-vs-fasta.tsv`); Haplogrep 3's differ for 5.
  Before the VCF fix it was 189, at `b9cabb9` 7 and 9, and at `20131fb` 6 and 8: the VCF calls
  of HG00136, NA07000 and NA12763 (`T2`) and NA11894 (`T1`) are now `T2b` and `T1a6`, as from
  the FASTA. Of the 3 on rcrs, 2 VCF calls are less specific (`L3b2` for `L3b2a`,
  `G2a1+16189` for `G2a1c2`), and 1 is more specific: HG02837 is `L2b3c` from the VCF, which
  moved there from `L2b`, and still `L2b` from the FASTA. On rsrs, 2 are less specific and 3
  more specific (`M39b` for `M39'70`, 2 people, and HG02837); `G2a1+16189T!` for `G2a1c2` is
  one of the 2.
- **The VCF on the rsrs tree is not a valid comparison.** Given this rCRS-based VCF with the RSRS
  tree, Haplogrep 3 returns `mtMRCA` for 836 of 2,534 samples. It agrees with its own FASTA call
  for only 1,454 of 2,534. eveHap's VCF and FASTA calls on rsrs agree for 2,526. eveHap's scored
  file `vcf.rsrs.json` is kept as a record, but it measures Haplogrep 3's input handling, not
  eveHap.
