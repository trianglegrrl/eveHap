# 1000 Genomes phase 3 mtDNA: eveHap against Haplogrep 3

**This is concordance with Haplogrep 3, not accuracy.** Both tools read the same input with the
same tree and weights. Where they agree, both may still be wrong. Where they disagree, either one
may be wrong.

Downloads and Haplogrep 3 ran on 2026-12-07 on a GCP VM (`popmix-fast`). eveHap was re-run on
2026-12-29 from the same inputs and the same Haplogrep 3 outputs, at commit
`20131fb91948e0836c34c640e6d42c20f03b3b5a`, version 2.0.0rc1, for the release proof
(`../rc1/README.md`). The harness is the reviewed one: every expected sample counts in n, rows
for the same sample twice are refused, and the CLI must run the same eveHap the harness
imports. The commands are in `../rerun.sh`. The runs before it are in this file's git history:
the first at `a4a6dff`, and the one at `b9cabb9938a51fa792f591f90daaf69e458c3c20` (1.0.0.dev0,
2026-12-08), which TASKS.md calls C3.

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
- **eveHap.** `python -m validation.run_validation` ran the installed `evehap classify` with 14
  workers. The VCF was split by sample (`bcftools view -S`) and the FASTA by record, one share
  per worker.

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
| FASTA | rcrs | 2318 (91.5%, 90.3–92.5) | 173 (6.8%, 5.9–7.9) | 42 (1.7%, 1.2–2.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0–0.2) |
| VCF | rcrs | 2311 (91.2%, 90.0–92.2) | 181 (7.1%, 6.2–8.2) | 41 (1.6%, 1.2–2.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0–0.2) |
| FASTA | rsrs | 2295 (90.6%, 89.4–91.6) | 159 (6.3%, 5.4–7.3) | 72 (2.8%, 2.3–3.6) | 8 (0.3%, 0.2–0.6) | 0 (0.0–0.2) |
| VCF | rsrs | *not a valid comparison, see below* | | | | |

Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`). The rcrs file is
rooted at rCRS (H2a2a1), which reverses the branches from there to mt-MRCA.

Changes from the run at `b9cabb9` (old → new), all of them the calls that counting a
multi-base insertion or deletion once moved (TASKS.md A34; `../a34/moved_calls.tsv` lists the
same samples with the same old and new calls, 43, 42, 40 and 39 of them):

| Input | Tree | Calls moved | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|---|
| FASTA | rcrs | 43 | 2357 → 2318 | 175 → 173 | 1 → 42 | 1 → 1 |
| VCF | rcrs | 42 | 2349 → 2311 | 183 → 181 | 1 → 41 | 1 → 1 |
| FASTA | rsrs | 40 | 2323 → 2295 | 165 → 159 | 38 → 72 | 8 → 8 |
| VCF | rsrs | 39 | 1351 → 1360 | 310 → 301 | 852 → 852 | 21 → 21 |

On rcrs, 41 FASTA calls (40 VCF) that agreed with Haplogrep 3 are now more specific than it,
and 2 less specific calls now agree. Haplogrep 3 weighs each deleted base on its own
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
  `BACKED_OFF`, a `HOTSPOT_VARIANT` warning, or both: 173 FASTA rows and 181 VCF rows.
- **The VCF and the FASTA now give almost the same calls.** eveHap's calls differ between them
  for 6 of 2,534 people on rcrs and 8 on rsrs (`vcf-vs-fasta.tsv`); Haplogrep 3's differ for 5.
  Before the VCF fix it was 189, and at `b9cabb9` 7 and 9: HG03870 is now `M39b1` from the
  FASTA too. Of the 6 on rcrs, 6 VCF calls are less specific, e.g. `T2` for `T2b` (3 people)
  and `T1` for `T1a6`, and 0 is more specific. On rsrs, 6 are less specific and 2 more specific
  (`M39b` for `M39'70`); `G2a1+16189T!` for `G2a1c2` is one of the 6.
- **The VCF on the rsrs tree is not a valid comparison.** Given this rCRS-based VCF with the RSRS
  tree, Haplogrep 3 returns `mtMRCA` for 836 of 2,534 samples. It agrees with its own FASTA call
  for only 1,454 of 2,534. eveHap's VCF and FASTA calls on rsrs agree for 2,526. eveHap's scored
  file `vcf.rsrs.json` is kept as a record, but it measures Haplogrep 3's input handling, not
  eveHap.
