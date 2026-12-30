# 1000 Genomes 30x (NYGC) chrM reads: eveHap's BAM path

This tests eveHap's BAM path on 500 people from the phase 3 set (`../1kg-phase3`). For each person
it compares eveHap's call on their chrM reads with two references:

- **Haplogrep 3 on the curated phase 3 FASTA.** This is **concordance, not accuracy.**
- **eveHap on the same FASTA.** This asks whether eveHap gives the same call from reads as from a
  finished sequence.

The reads were fetched on 2026-12-07 on the GCP VM (`popmix-fast`). eveHap was re-run on
2026-12-29 from the same slices, at commit `20131fb91948e0836c34c640e6d42c20f03b3b5a`
(2.0.0rc1), with the reviewed harness, for the release proof (`../rc1/README.md`; see
`../1kg-phase3/README.md`). Each BAM set was classified once per tree, against Haplogrep 3.
The comparison with eveHap's FASTA calls (from the `../1kg-phase3` re-run at the same commit)
re-scores those same calls with `python -m validation.rescore --expected`. The commands are in
`../rerun.sh`. Haplogrep 3.3.2 and the trees are as in `../1kg-phase3/README.md`: eveHap's
bundled rcrs and rsrs trees and weights, byte for byte.

No BAM call differs from the run at `b9cabb9938a51fa792f591f90daaf69e458c3c20` (2026-12-08, in
this file's git history), so the rows against Haplogrep 3 are the same. The rows against
eveHap's FASTA calls moved because the FASTA calls did: counting a multi-base deletion once
(TASKS.md A34) moved 8 of these 500 people's FASTA calls on rcrs and 6 on rsrs, each to the
call the reads already gave. Exact went 477 → 485 on rcrs and 477 → 483 on rsrs, descendant
22 → 14 and 21 → 15.

## Samples

- **Choice.** The index lists 2,504 CRAMs, and 2,500 of those people are in the phase 3 chrMT
  VCF. Of these, 500 were drawn with Python's `random.Random(20261207).shuffle` and the first
  500 sorted. The index is
  https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index
  (982,480 bytes, sha256 `0ac5fdda…3d71c08f2`).
- **Why not all 2,504.** A slice averages 68 MB, so all 2,504 would be about 170 GB of transfer
  and disk. The 500 took 34 GB.
- **Files.** `samples.tsv` lists each person's EBI CRAM URL and the MD5 the index publishes for
  the whole CRAM. `MANIFEST.tsv` holds the index and READMEs with sha256. Terms: IGSR data reuse,
  NYGC 30x.

## How the reads were fetched

Only chrM was fetched, never a whole genome: `samtools view -b -X <cram> <crai> chrM` with
samtools 1.19.2, reading the CRAM remotely through its `.crai`. `../../slice.sh` holds the
commands.

- **The CRAM decode reference.** htslib fetched it from EBI's CRAM reference registry by MD5
  (`c68f5267…755519`, GRCh38 chrM). It matches eveHap's bundled rCRS base for base.
- **EBI refused connections.** The first 16 slices came from `ftp.sra.ebi.ac.uk`. That host
  refused connections at both 14 and 4 parallel fetches, so the other 484 came from the IGSR AWS
  mirror of the same files, `https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/<run>/<sample>.final.cram`.
  The mirror's files match EBI's: equal sizes for the CRAM and the `.crai` (NA12718), and three
  people sliced from both have identical reads (the same MD5 over `samtools view` output).
- **`slices.tsv`.** For each person: the CRAM URL used, the `.crai` sha256, and the slice's size
  and sha256. A slice's sha256 depends on its `@PG` header line, which records the URL.

eveHap read each BAM with default options. `run.sh` holds the slicing and first-run commands,
`../rerun.sh` the re-run. Each results JSON records the full arguments.

## Results

Each cell gives n, %, and the 95% Wilson interval. "Ancestor" means the BAM call is less
specific than the reference; "descendant" means it is more specific. n = 500 in every row. No
sample failed, no expected name was missing from the tree, and no call was a no-call.

| Tree | Reference | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|
| rcrs | Haplogrep 3, FASTA | 452 (90.4%, 87.5–92.7) | 32 (6.4%, 4.6–8.9) | 15 (3.0%, 1.8–4.9) | 1 (0.2%, 0.0–1.1) |
| rsrs | Haplogrep 3, FASTA | 445 (89.0%, 86.0–91.5) | 35 (7.0%, 5.1–9.6) | 19 (3.8%, 2.4–5.9) | 1 (0.2%, 0.0–1.1) |
| rcrs | eveHap, FASTA | 485 (97.0%, 95.1–98.2) | 1 (0.2%, 0.0–1.1) | 14 (2.8%, 1.7–4.6) | 0 (0.0%, 0.0–0.8) |
| rsrs | eveHap, FASTA | 483 (96.6%, 94.6–97.9) | 2 (0.4%, 0.1–1.4) | 15 (3.0%, 1.8–4.9) | 0 (0.0%, 0.0–0.8) |

Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`).

Files:

- `bam.{rcrs,rsrs}.vs-{haplogrep3,evehap}-fasta.json`: the results.
- `haplogrep3.fasta.*.txt` and `evehap.fasta.*.tsv`: the expected files, restricted to these 500
  people.

### What the rows show

- **From reads, eveHap almost never calls less than from the finished sequence.** Exact or more
  specific in 499 of 500 (rcrs). The 14 more specific calls include `B4` where the FASTA
  gives `R+16189`, and `H1f1a` where it gives `H1f1` (2 people). The curated FASTA has no
  insertions, and its deletions are gaps, so it may lack mutations the reads show. Before A34
  they were 22: the FASTA of 8 people (`B4h`, `B4a`, `B4+16261`, `C1d2`, `L3e1e2`, `L3e1f*`
  from reads) was called an ancestor for want of a deletion the record shows as reference
  bases.
- **Against Haplogrep 3, the BAM disagrees in the same way as eveHap's FASTA calls do** (see
  `../1kg-phase3`). Most disagreements are eveHap calling less specifically (`R` vs `R32`,
  `M5a1b` vs `M5a1b*`, `D4b2` vs `D4b2b`). Other-lineage disagreement is 0.2% or less.
- **280 of 500 BAM rows warn `HETEROPLASMY`.** At chrM depths in the thousands, sites where the
  commonest base is under 90% of reads are reported and not scored.
