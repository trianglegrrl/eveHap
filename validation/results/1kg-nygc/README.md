# 1000 Genomes 30x (NYGC) chrM reads: eveHap's BAM path

This tests eveHap's BAM path on 500 people from the phase 3 set (`../1kg-phase3`). For each person
it compares eveHap's call on their chrM reads with two references:

- **Haplogrep 3 on the curated phase 3 FASTA.** This is **concordance, not accuracy.**
- **eveHap on the same FASTA.** This asks whether eveHap gives the same call from reads as from a
  finished sequence.

The reads were fetched on 2026-12-07 on the GCP VM (`popmix-fast`). eveHap was re-run on
2026-12-30 from the same slices, at commit `331e8ff15900e5b71e275b78a804892e21595e17`
(2.0.0rc2), with the reviewed harness, after the count rule on complete input (TASKS.md A42;
`../a42/README.md`; see `../1kg-phase3/README.md` for how eveHap was run). The slices had been
moved to a bucket; they were copied back to the VM's disk for the run, to
`~/evehap/a42-331e8ff/scratch/1kg-nygc`, which is the path the results JSON files record, and
`../rerun.sh` ran with that one path changed. Each BAM set was classified once per tree,
against Haplogrep 3.
The comparison with eveHap's FASTA calls (from the `../1kg-phase3` re-run at the same commit)
re-scores those same calls with `python -m validation.rescore --expected`. The commands are in
`../rerun.sh`. Haplogrep 3.3.2 and the trees are as in `../1kg-phase3/README.md`: eveHap's
bundled rcrs and rsrs trees and weights, byte for byte.

Against the run before it, at `20131fb91948e0836c34c640e6d42c20f03b3b5a` (2.0.0rc1,
2026-12-29, in this file's git history), 28 of the 500 BAM calls moved on rcrs and 23 on rsrs,
each to a descendant of the old call, and no other row differs in call, quality or warnings:
every one of these BAMs is complete input (`../a42/README.md` lists each with its coverage and
depth). Against Haplogrep 3, exact went 452 → 477 on rcrs and 445 → 467 on rsrs, ancestor
32 → 7 and 35 → 13: 25 and 22 of the moved calls now equal Haplogrep 3's, and the other 3 and
1 were not less specific than it before (HG00543 `B5a2` on rcrs, on another lineage as before;
NA18546 `B4a5` on rcrs and NA18549 `B4k` on both, more specific as before). Against eveHap's
FASTA calls, which moved too (34 of these 500 people's on rcrs and 28 on rsrs), exact went
485 → 491 and 483 → 488, descendant 14 → 8 and 15 → 10.

No BAM call had differed between that run and the one at
`b9cabb9938a51fa792f591f90daaf69e458c3c20` (2026-12-08). Between those two the rows against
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
| rcrs | Haplogrep 3, FASTA | 477 (95.4%, 93.2–96.9) | 7 (1.4%, 0.7–2.9) | 15 (3.0%, 1.8–4.9) | 1 (0.2%, 0.0–1.1) |
| rsrs | Haplogrep 3, FASTA | 467 (93.4%, 90.9–95.3) | 13 (2.6%, 1.5–4.4) | 19 (3.8%, 2.4–5.9) | 1 (0.2%, 0.0–1.1) |
| rcrs | eveHap, FASTA | 491 (98.2%, 96.6–99.1) | 1 (0.2%, 0.0–1.1) | 8 (1.6%, 0.8–3.1) | 0 (0.0%, 0.0–0.8) |
| rsrs | eveHap, FASTA | 488 (97.6%, 95.9–98.6) | 2 (0.4%, 0.1–1.4) | 10 (2.0%, 1.1–3.6) | 0 (0.0%, 0.0–0.8) |

Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`).

Files:

- `bam.{rcrs,rsrs}.vs-{haplogrep3,evehap}-fasta.json`: the results.
- `haplogrep3.fasta.*.txt` and `evehap.fasta.*.tsv`: the expected files, restricted to these 500
  people.

### What the rows show

- **From reads, eveHap almost never calls less than from the finished sequence.** Exact or more
  specific in 499 of 500 (rcrs). The 8 more specific calls include `B4` where the FASTA
  gives `R+16189`, and `H1f1a` where it gives `H1f1` (2 people). The curated FASTA has no
  insertions, and its deletions are gaps, so it may lack mutations the reads show. Before A42
  they were 14: the FASTA calls of 6 people (`R0a2`, `L2a1b+143*`, `L3b1a1a`, `L2b3a`,
  `L3b1a6`, `D5a2a1a` from reads) were held back and are now the calls the reads gave.
  Before A34 they were 22: the FASTA of 8 people (`B4h`, `B4a`, `B4+16261`, `C1d2`,
  `L3e1e2`, `L3e1f*` from reads) was called an ancestor for want of a deletion the record
  shows as reference bases.
- **Against Haplogrep 3, the BAM disagrees in the same way as eveHap's FASTA calls do** (see
  `../1kg-phase3`). On rcrs 15 BAM calls are more specific than Haplogrep 3's FASTA call and 7
  less specific (`D4b2` vs `D4b2b`, 2 people). Before A42 most disagreements were eveHap
  calling less specifically, among them `R` vs `R32` and `M5a1b` vs `M5a1b*`, which now agree.
  Other-lineage disagreement is 0.2% or less.
- **280 of 500 BAM rows warn `HETEROPLASMY`.** At chrM depths in the thousands, sites where the
  commonest base is under 90% of reads are reported and not scored.
