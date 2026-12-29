# A34: an insertion or deletion of several bases counts once

The proof lists for TASKS.md A34: what moved when a multi-base indel became one event in the
score and the back-off. Base `4481b05`; the change is three commits, on `evehapUpdate` as
`c3a6f02` (the count by event), `8a830fe` (the root's difference limit and kept sites) and
`364d33e` (a partly contradicted event is weak support). Run on the popmix-fast VM on
2026-12-29, the final run at `364d33e`.

Agreement with Haplogrep 3 is concordance, not accuracy.

## Files

- `moved_calls.tsv`: every real-data call that moved from `4481b05` to `364d33e`, with its
  set (`fasta` or `vcf`, and the tree), result file, sample, old and new call, score and
  quality label. 15,344 calls compared on every field but provenance: the 2,534 samples of
  the 1000 Genomes phase 3 chrMT FASTA and VCF on `rcrs`, `rsrs` and `rcrs17`, and 140 BAMs
  (100 AADR, 20 HGDP, 20 NYGC). 252 calls moved and 1,762 rows differ in some field. By
  set: fasta.rcrs 43, fasta.rcrs17 45, fasta.rsrs 40, vcf.rcrs 42, vcf.rcrs17 43,
  vcf.rsrs 39; no BAM call moved. All 252 moved with the first commit: the second and the
  third each moved 0 calls and changed 0 rows.
- `handcheck.tsv`: the 42 samples moved on the VCF on `rcrs`, checked by hand against the
  tree. `handcheck.py` reads each sample's genotypes straight from the VCF, not through
  eveHap's scorer, and compares them with the defining mutations on the branches between the
  old call and the new one. Every old call is an ancestor of the new one. The VCF calls
  the lineage's multi-base deletion (8281-8289d, 290-291d or 106-111d) reference for every
  one of the 42, with an explicit reference genotype, not a missing one. It does call the
  three deletions for most carriers: `8280 ACCCCCTCTA>A` in 175 samples, `289 AAA>A` in 33,
  `105 CGGAGCA>C` in 2. Samples at or below each lineage, and how many of them moved: C1 57
  and 22, B4 151 and 11, B4h 5 and 4, B6a 2 and 2, L3e1e2 5 and 3, A2d1a 2 and 2, L2a1m1a 1
  and 1, L3e1f 1 and 1. 37 carry every defining substitution between the two calls; 5 are
  without one or two (HG02164: 5894C; HG02374: 5894C and 150T; HG01341, HG01369 and
  HG02256: 194T). The script is as it was run, with its three paths made arguments; it was
  not run again after that edit.
- `bam30x_deletions.tsv`: the 30x reads of the same 42 samples. `bam30x_deletions.py`
  counts, at each of the three deletions, the reads that span it with 5 bases of margin at
  mapping quality 20 or more, with and without a deletion there. In all 42 the deletion the
  VCF calls reference is in essentially every spanning read (HG00729, the 9-bp deletion:
  13,705 with, 0 without; HG01341, 290-291d: 7,873 and 1; HG01326, 106-111d: 8,502 and 0;
  the most without, HG02164: 19,380 with, 34 without). So the phase 3 VCF's reference
  genotype at the deletion is wrong for all 42, and the deeper call is the individual's
  lineage. 8 of the 42 were among the NYGC BAMs already on the VM; the
  chrM reads of the other 34 were taken from the public NYGC 30x CRAMs with
  `validation/slice.sh`: `nygc34.tsv` lists each sample's CRAM and its published md5,
  `slices.tsv` each slice's URL, index sha256, size and sha256. The script is as it was
  run, with the BAM directory made an argument; it was not run again after that edit.
- `simulation_moved.tsv`: the 50 rows of the truth simulation (80,000 samples, seed
  20261206) that differ between `4481b05` and `364d33e`, before and after. All are BAM
  cells at 0.1x to 5x, with errors, damage or neither (the `cell` column); 24 change only
  their quality label and 26 their call. Totals: exact 54,964 to 54,965, ancestor 22,147
  to 22,146, NA 2,717 to 2,716, wrong 172 to 173, wrong and "high" 11 to 11, "high" 41,880
  to 41,866. The one new wrong call is L0a1a3 at 0.1x with 2% errors and 50-base reads: NA
  before, L0a2c ("low") now. The whole run is `tests/truth/simulation/results/`.

## Haplogrep 3.3.2's stored calls for the moved samples

| Set | Moved | Haplogrep 3 has the old call | the new call | neither |
|-----|-------|------------------------------|--------------|---------|
| FASTA, `rcrs` | 43 | 41 | 2 | 0 |
| VCF, `rcrs` | 42 | 40 | 2 | 0 |
| FASTA, `rsrs` | 40 | 24 | 6 | 10 |
| VCF, `rsrs` | 39 | 0 | 9 | 30 |

Haplogrep 3 weighs each deleted base on its own (DEVIATIONS.md D16), so on `rcrs` it stays
with the ancestor where the record has the reference bases at the deletion.

## Speed

One pinned core, the 2,534-sample VCF on `rcrs17`: 143.2 s at `4481b05`, 150.9 s at
`364d33e`; peak memory 192 MB at both.
