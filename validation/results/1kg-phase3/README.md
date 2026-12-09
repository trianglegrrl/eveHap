# 1000 Genomes phase 3 mtDNA: eveHap against Haplogrep 3

**This is concordance with Haplogrep 3, not accuracy.** Both tools read the same input with the
same tree and weights. Where they agree, both may still be wrong. Where they disagree, either one
may be wrong.

Downloads and Haplogrep 3 ran on 2026-12-07 on a GCP VM (`popmix-fast`). eveHap was re-run on
2026-12-08 from the same inputs, at commit `b9cabb9938a51fa792f591f90daaf69e458c3c20`, version
1.0.0.dev0. That commit includes review-fixes `b343f37` (the VCF fix for a record with GT 0)
and the reviewed harness: every expected sample counts in n, rows for the same sample twice are
refused, and the CLI must run the same eveHap the harness imports. The commands are in
`../rerun.sh`. The first run, at `a4a6dff`, is in this file's git history.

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
| FASTA | rcrs | 2357 (93.0%, 92.0–93.9) | 175 (6.9%, 6.0–8.0) | 1 (0.0%, 0.0–0.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0–0.2) |
| VCF | rcrs | 2349 (92.7%, 91.6–93.6) | 183 (7.2%, 6.3–8.3) | 1 (0.0%, 0.0–0.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0–0.2) |
| FASTA | rsrs | 2323 (91.7%, 90.5–92.7) | 165 (6.5%, 5.6–7.5) | 38 (1.5%, 1.1–2.1) | 8 (0.3%, 0.2–0.6) | 0 (0.0–0.2) |
| VCF | rsrs | *not a valid comparison, see below* | | | | |

Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`). The rcrs file is
rooted at rCRS (H2a2a1), which reverses the branches from there to mt-MRCA.

Changes from the first run (old → new): VCF rcrs exact 2183 → 2349 (86.1% → 92.7%), ancestor
344 → 183, other 6 → 1. The FASTA rows did not move.

Files: `{fasta,vcf}.{rcrs,rsrs}.json` hold the results, one row per sample.
`vcf-vs-fasta.tsv` lists each person whose eveHap call differs between the VCF and the FASTA,
for each tree, with both sets of warnings.
`haplogrep3.{fasta,vcf}.{rcrs,rsrs}.txt` are Haplogrep 3's outputs, used as the expected files.

### What the rows show

- **Disagreements are mostly eveHap calling less specifically.** Other-lineage disagreements are
  at most 0.3% (rsrs FASTA), and 1 of 2,534 on rcrs. Every rcrs ancestor row carries
  `BACKED_OFF`, a `HOTSPOT_VARIANT` warning, or both: 175 FASTA rows and 183 VCF rows.
- **The VCF and the FASTA now give almost the same calls.** eveHap's calls differ between them
  for 7 of 2,534 people on rcrs and 9 on rsrs (`vcf-vs-fasta.tsv`); Haplogrep 3's differ for 5.
  Before the VCF fix it was 189. Of the 7 on rcrs, 6 VCF calls are less specific, e.g. `T2` for
  `T2b` (3 people) and `T1` for `T1a6`, and 1 is more specific (`M39b1` for `M39'70`). On rsrs,
  6 are less specific and 3 more specific; `G2a1+16189T!` for `G2a1c2` is one of the 6.
- **The VCF on the rsrs tree is not a valid comparison.** Given this rCRS-based VCF with the RSRS
  tree, Haplogrep 3 returns `mtMRCA` for 836 of 2,534 samples. It agrees with its own FASTA call
  for only 1,454 of 2,534. eveHap's VCF and FASTA calls on rsrs agree for 2,525. eveHap's scored
  file `vcf.rsrs.json` is kept as a record, but it measures Haplogrep 3's input handling, not
  eveHap.
