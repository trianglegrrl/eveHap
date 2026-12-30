# HGDP high-coverage chrM reads: eveHap against Haplogrep 3 on the same reads

This compares eveHap on the chrM reads of all 828 people in the HGDP high-coverage collection
with Haplogrep 3 on calls made from the same reads. **This is concordance, not accuracy.**
The HGDP collection publishes no mtDNA haplogroups.

The reads were fetched and Haplogrep 3 run on 2026-12-07 on the GCP VM (`popmix-fast`).
eveHap was re-run on 2026-12-30 from the same slices, at commit
`331e8ff15900e5b71e275b78a804892e21595e17` (2.0.0rc2), with the reviewed harness, after the
count rule on complete input (TASKS.md A42; `../a42/README.md`; see `../1kg-phase3/README.md`
for how eveHap was run; commands in `../rerun.sh`). The slices had been moved to a bucket; they
were copied back to the VM's disk for the run, to `~/evehap/a42-331e8ff/scratch/hgdp`, which
is the path the results JSON files record, and `../rerun.sh` ran with that one path changed.

Against the run before it, at `20131fb91948e0836c34c640e6d42c20f03b3b5a` (2.0.0rc1, 2026-12-29
and 30, in this file's git history), 29 of the 828 calls moved on rcrs and 24 on rsrs, each to
a descendant of the old call, and no other row differs in call, quality or warnings: every one
of these BAMs is complete input (`../a42/README.md` lists each with its coverage and depth).
On rcrs 28 of the 29 now equal Haplogrep 3's call, and HGDP00817 (`B4a` to `B4a5`) was
already more specific than it: exact 761 → 789, ancestor 42 → 14. On rsrs 22 of the 24 now
equal Haplogrep 3's call and 2 that equalled it are now more specific: HGDP01102 is
`D4b2b2b` where Haplogrep 3 has `D4b2b2` (on rcrs both tools call `D4b2b2b`), and HGDP01386
is `H3am` where Haplogrep 3 has `H`. Exact 740 → 760, ancestor 49 → 27, descendant 37 → 39.
That run did not differ in any call or figure from the one at
`b9cabb9938a51fa792f591f90daaf69e458c3c20` (2026-12-08), nor from the first run at `a4a6dff`;
one person's quality label differed on rcrs and three on rsrs. Each BAM set was classified
once per tree; the rcrs
comparison with Haplogrep 3's FASTA calls re-scores those calls (`python -m validation.rescore
--expected`). Haplogrep 3.3.2 and the trees are as in
`../1kg-phase3/README.md`: eveHap's bundled rcrs and rsrs trees and weights, byte for byte.

## Samples and reads

- **Index.** https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGDP/hgdp.high_coverage.GRCh38DH.alignment.index
  (454,922 bytes, sha256 `6815eb0c3816a3cf5de36da1884040ec431db303e65c651dc3ef0328794bc41d`) lists 828 GRCh38 CRAMs, each with a `.crai` and a
  published MD5. All 828 were used.
- **Files.** `samples.tsv` lists the CRAM URLs and MD5s. `MANIFEST.tsv` holds the index and
  READMEs with sha256.
- **Terms.** The Fort Lauderdale principles, under the WTSI data sharing policy
  (`README_HGDP_datareuse_statement.md`).
- **Fetching.** Only chrM was fetched, through each `.crai`: `samtools view -b -X <cram> <crai>
  chrM`, at 4 parallel fetches with retries (`../../slice.sh`). A slice averages 127 MB, so the
  828 came to about 105 GB of transfer and disk on the VM. `slices.tsv` gives each slice's size
  and sha256.
- **Reference.** The chrM of these CRAMs is GRCh38's, which is rCRS. It is identical to eveHap's
  bundled rCRS, base for base.

## Haplogrep 3's input, made from the same reads

Haplogrep 3 cannot read BAM. For each person:

```
bcftools mpileup -f chrM.fa -r chrM -d 1000000 -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP <bam> \
  | bcftools call -m --ploidy 1 -v | bcftools norm -f chrM.fa
bcftools consensus -f chrM.fa <vcf>     # FASTA, header renamed to the sample
```

- **Tools.** bcftools 1.19 (Ubuntu). `chrM.fa` is eveHap's bundled rCRS, renamed `chrM` (sha256
  `e0789448835397dc3f5c960f39ff0b3dbc0de90ca2f7f7796002592463e19695`).
- **Combined files.** The 828 VCFs were merged into one, `bcftools merge -0` (sha256
  `bc8e5be5cbcfc701753660aa5d76435655915a7c074b9252866242e8cdac37b0`). The consensus sequences were concatenated into one FASTA (sha256
  `a8135cc262da6fc9fb2d07a152afe67a799030d07fb848423fbd552f98c06f32`).
- **Haplogrep 3's runs.** It read the merged VCF on rcrs, and the FASTA on rcrs and rsrs. Haplogrep
  3 cannot read an rCRS VCF on the RSRS tree; see `../1kg-phase3`. On rcrs its VCF and FASTA calls
  agree for all 828.
- **Caveat.** The calls are haploid, so heteroplasmic sites take the majority base. Insertions and
  deletions are whatever bcftools calls and normalises.

eveHap read each BAM with default options. `run.sh` holds the slicing, calling and first-run
commands, `../rerun.sh` the re-run. The results JSON files record the full arguments.

## Results

Each cell gives n, %, and the 95% Wilson interval. "Ancestor" means eveHap is less specific than
Haplogrep 3; "descendant" means it is more specific. n = 828 in every row. No sample failed,
no expected name was missing from the tree, and no call was a no-call.

| Tree | Haplogrep 3 input | Exact | Ancestor | Descendant | Other lineage |
|---|---|---|---|---|---|
| rcrs | VCF | 789 (95.3%, 93.6–96.5) | 14 (1.7%, 1.0–2.8) | 23 (2.8%, 1.9–4.1) | 2 (0.2%, 0.1–0.9) |
| rcrs | consensus FASTA | 789 (95.3%, 93.6–96.5) | 14 (1.7%, 1.0–2.8) | 23 (2.8%, 1.9–4.1) | 2 (0.2%, 0.1–0.9) |
| rsrs | consensus FASTA | 760 (91.8%, 89.7–93.5) | 27 (3.3%, 2.3–4.7) | 39 (4.7%, 3.5–6.4) | 2 (0.2%, 0.1–0.9) |

Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`).

Files: `bam.{rcrs,rsrs}.vs-haplogrep3-{vcf,fasta}.json` hold the results.
`haplogrep3.*.txt` are Haplogrep 3's outputs, used as the expected files.

### What the rows show

- **More specific calls follow from mutations eveHap reads that the bcftools calls drop.**
  - `R0a+60.1T` where Haplogrep 3 gives `R0a` (7): an insertion eveHap reads from the reads.
  - `B4k` and `B4+16261` where it gives `R+16189`: the 9-bp deletion at 8281–8289 defines `B4'5`, B4's parent.
- **Less specific calls carry eveHap's warnings.** Of the 14 on rcrs, the warnings are
  `HOTSPOT_VARIANT` (14), `BACKED_OFF` (12) and `HETEROPLASMY` (8). The pattern is the one in
  `../1kg-phase3` and `../1kg-nygc`.
- **458 of 828 rows warn `HETEROPLASMY`.** At these depths, any site where the commonest base is
  under 90% of reads is reported and not scored.
