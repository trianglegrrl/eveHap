# A44: the `rsrs` tree's branch-count weights, the calls that moved

TASKS.md A44; the design is `docs/design/rsrs-weights.md`. The `rsrs` tree is scored with
`weights-rsrs-branch-counts.txt` (sha256 `4bfe3fc7...`): Haplogrep's `weights-rsrs.txt`
(`c58538f6...`) with eight lines replaced. BAM or CRAM reads below 5x mean depth keep
Haplogrep's file and carry `LOW_DEPTH_WEIGHTS`.

The files here hold no genotypes: sample ids (public 1000 Genomes, HGDP and AADR ids, and
nodes of the truth simulation), calls, scores and quality labels.

## The build, on a Mac, 2027-01-01

Base `3545be0` (`depth-cumulative`) against the change, `evehap classify --tree-type T
--output-format tsv`, one process, row by row on every column but `evehap_version`,
`tree_sha256`, `weights_sha256` and `options`. `moved.tsv` lists every moved call with its
old and new call, score and quality label and the columns that differ.

| Set | Rows | `rsrs`: calls moved (rows differing) | `rcrs` | `rcrs17` |
|---|---|---|---|---|
| 1000 Genomes phase 3 as FASTA, `kg2534.fasta` (sha256 `6df01302...`) | 2,534 | 20 (1,402) | 0 (0) | 0 (0) |
| The same as HSD, `kg2534.hsd` (`e2122cd4...`, not committed) | 2,534 | 20 (1,402) | 0 (0) | 0 (0) |
| Golden set, `tests/fixtures/golden` | 129 | 2 (74) | 0 (0) | 0 (0) |
| `tests/fixtures/synthetic_samples.hsd` | 4 | 1 (2) | 0 (0) | 0 (0) |
| Fixture reads, 4 BAM and 1 CRAM, 1x to 2x | 5 | 0 (5, the new warning alone) | 0 (0) | 0 (0) |

15,618 rows, 43 calls moved, all on `rsrs`; 10,412 rows on `rcrs` and `rcrs17`, 0 differ.

- The FASTA and the HSD lists are the same 20 samples with the same calls, scores and
  labels, and each equals the list measured before the build (`measured/`), row for row;
  so do the golden set's 2 (HG02419, HG03640) and the HSD fixture's 1 (Africa02).
- Every `rsrs` row of the FASTA, HSD and golden runs carries the new file's sha256. Every
  fixture-read row is below the floor: it carries Haplogrep's file's sha256 and
  `LOW_DEPTH_WEIGHTS`, and nothing else of it differs from the base.
- Of the 1,402 rows that differ, 1,396 differ in `score`, 51 in `quality`, 21 in
  `call_status` and `warnings`: the counts of the measurement.
- `EVEHAP_SCORER=python`, FASTA and HSD 2,534 and the fixture reads on `rsrs`: the same
  bytes as the default. `--workers 4` against 1, FASTA and HSD on `rsrs`: the same bytes.
- The truth simulation, `rsrs`, every 20th node of every cell (2,000 samples, base against
  the change), call, quality label and outcome compared: 2 calls moved, both VCF
  (`b1_hot` and `b3_hot`, node A: `A+16189!`, wrong, to A, exact), the 2 the measurement
  found on the same slice; 3 more VCF rows go from medium to high with the same call; of
  the 1,680 read rows, the 160 HSD and the 20 FASTA, 0 differ. Outcomes: exact 1,382 to
  1,384, ancestor 544, NA 69, wrong 5 to 3, wrong and high 0.

After the rebase onto `eeda120` (B21 and B23: HSD notation, its warnings, `--notation`),
2027-01-02, base `eeda120` against the rebased change: FASTA and HSD 2,534 on `rsrs`, the
same 20 each and the same 1,402 rows differing; with `--notation empop` and `--notation
phylotree`, the same 20; `rcrs` and `rcrs17`, 0 of 10,136 rows differ; the HSD warnings
and stderr are the same on both sides.

## Measured before the build, every input scored with the new file

What the floor was decided on; what the change does is the next section.

`measured/`, from the laptop (FASTA, HSD; eveHap at `c5479b7`, the same code as `3545be0`)
and the VM (the rest), 2027-01-01. Columns: the call, score, quality label and status with
Haplogrep's file (`bundled_`) and with the new one (`new_`).

| Set | Rows | Calls moved | File |
|---|---|---|---|
| 1000 Genomes phase 3 chrMT VCF | 2,534 | 20 | `measured/vcf-phase3.rsrs.moved.tsv` |
| The same people as FASTA | 2,534 | 20, the same | `measured/fasta2534.rsrs.moved.tsv` |
| and as HSD | 2,534 | 20, the same | `measured/hsd2534.rsrs.moved.tsv` |
| HGDP reads | 828 | 2 | `measured/hgdp828.rsrs.moved.tsv` |
| NYGC 30x reads | 500 | 3 | `measured/nygc500.rsrs.moved.tsv` |
| AADR reads | 100 | 1 | `measured/aadr.rsrs.moved.tsv` |
| AADR reads, `--damage-filter`, double-stranded | 74 | 1 | `measured/aadr-df-ds.rsrs.moved.tsv` |
| AADR reads, `--damage-filter`, single-stranded | 26 | 0 | `measured/aadr-df-ss.rsrs.moved.tsv` |
| Truth simulation, `rsrs` | 40,000 | 29 | `measured/sim.rsrs.moved.tsv` |

The simulation, by outcome (the truth is the node each sample was made from):

| | exact | ancestor | NA | wrong | wrong and high |
|---|---|---|---|---|---|
| Haplogrep's file, all 40,000 | 27,243 | 11,295 | 1,378 | 84 | 7 |
| The new file for every input | 27,250 | 11,295 | 1,379 | 76 | 7 |
| VCF, 2,800: Haplogrep's, then the new | 2,766, 2,778 | 23, 21 | 1, 1 | 10, 0 | 0, 0 |
| Reads, 33,600: Haplogrep's, then the new | 22,358, 22,353 | 10,026, 10,028 | 1,143, 1,144 | 73, 75 | 7, 7 |

The 12 VCF calls that moved went to the exact node (10 from wrong, 2 from an ancestor). The
17 read calls that moved are all in cells of nominal depth 0.1x (9), 0.5x (4), 1x (2) and 2x
(2): 1 from NA to exact, 2 from wrong to an ancestor, 3 from one ancestor to another, and
11 for the worse (5 exact to an ancestor, 1 exact to wrong, 3 ancestor to wrong, 2 ancestor
to NA). That is what the floor is for. FASTA (400) and HSD (3,200) cells: no call moved.

The 20 of the 2,534, by hand against the tree (the reading of the measurement's author, not
a truth): the new call is clearly better supported by the sample's own variants for 11,
narrowly for 5, 3 lose a level to the parent of two rival nodes (L3d2b to L3d2) and 1 is a
toss-up (HG03485). Against the old call on the tree: 7 an ancestor, 3 a descendant, 10 on
another branch. Against Haplogrep 3 (concordance, not accuracy; its stored calls, made with
its own weights file): 14 leave its `rsrs` call and 3 reach it, exact agreement 2,394 to
2,383; none leaves its `rcrs` call and 11 reach it, 2,061 to 2,072 by name.

## On the VM, with the floor in place, 2027-01-02

Base `3545be0` against `940b52f`, each built in its own venv on the VM (44 cores, 48
minutes), `--tree-type rsrs`, row by row on every column but `evehap_version`,
`tree_sha256`, `weights_sha256` and `options`. `vm/` lists every moved call. The base rows
of HGDP, NYGC and the simulation are the ones made at `c5479b7` on 2027-01-01 (the same
code: the two commits differ in `TASKS.md` and `validation/results/a42/rebase/` alone); the
base built at `3545be0` gave the same rows for the whole VCF, FASTA and three AADR runs and
for a sample of each of the three (42 HGDP and 42 NYGC read sets, 2,000 simulated samples).

| Set | Rows | Calls moved | Rows differing (in score) | Rows gaining `LOW_DEPTH_WEIGHTS` | File |
|---|---|---|---|---|---|
| 1000 Genomes phase 3 chrMT VCF | 2,534 | 20 | 1,402 (1,396) | 0 | `vm/vcf-phase3.rsrs.moved.tsv` |
| The same people as FASTA | 2,534 | 20, the same | 1,402 (1,396) | 0 | `vm/fasta2534.rsrs.moved.tsv` |
| HGDP reads | 828 | 2 | 447 (445) | 0 | `vm/hgdp828.rsrs.moved.tsv` |
| NYGC 30x reads | 500 | 3 | 286 (285) | 0 | `vm/nygc500.rsrs.moved.tsv` |
| AADR reads | 100 | 0 | 52 (25) | 27 | `vm/aadr.rsrs.moved.tsv` |
| AADR reads, `--damage-filter`, double-stranded | 74 | 0 | 47 (19) | 28 | `vm/aadr-df-ds.rsrs.moved.tsv` |
| AADR reads, `--damage-filter`, single-stranded | 26 | 0 | 9 (8) | 1 | `vm/aadr-df-ss.rsrs.moved.tsv` |
| Truth simulation, `rsrs` | 40,000 | 12, all VCF | | | `vm/sim.rsrs.moved.tsv` |

6,596 real rows, 45 calls moved (the VCF and FASTA 20 are the same people); no status but
`ok` on either side. Every row that gains the warning has a `depth` below 5, carries
Haplogrep's file's sha256 and differs from the base in the warning alone; every other head
row carries the new file's. The VCF, FASTA, HGDP and NYGC lists are the lists of
`measured/`, call for call.

The simulation, by outcome:

| | exact | ancestor | NA | wrong | wrong and high |
|---|---|---|---|---|---|
| Base, all 40,000 | 27,243 | 11,295 | 1,378 | 84 | 7 |
| Head | 27,255 | 11,293 | 1,378 | 74 | 7 |
| VCF, 2,800: base, then head | 2,766, 2,778 | 23, 21 | 1, 1 | 10, 0 | 0, 0 |
| Reads, 33,600: base, then head | 22,358, 22,358 | 10,026, 10,026 | 1,143, 1,143 | 73, 73 | 7, 7 |
| HSD, 3,200 and FASTA, 400 | the same on both sides | | | | |

The 12 VCF calls that moved went to the exact node (10 from wrong, 2 from an ancestor); they
are the 12 of `measured/sim.rsrs.moved.tsv`. No read call moved: the 17 of the measurement
are all below the floor. The quality label changed on 30 rows: 9 of the 12 moved VCF
calls, 20 VCF rows with the same call (16 up to high, 4 down from high) and the one read
row below.

### What was predicted, and what was not

Before the run this file predicted the moves from `measured/` and each sample's depth. The
VCF (20), FASTA (20), HGDP (HGDP00601, HGDP00688), NYGC (HG02031, HG02419, NA07051), the
single-stranded AADR run (0) and the simulation (the 12 VCF rows, none of the 17 read rows;
exact 27,255, ancestor 11,293, NA 1,378, wrong 74, wrong and high 7) came out as predicted.
Two things did not:

- **I1723 (AADR) does not move, with or without the damage filter.** Predicted to move
  (U5b2a1a+16311T! to U5b2a1), because AADR lists its mtDNA coverage as 21x. The prediction
  was wrong, not the code: the BAM eveHap reads has a mean depth of 2.74 over the positions
  it sees (2.67 with the filter; 58% of positions covered), which is below the floor. The
  row keeps Haplogrep's file, its call and its score (0.693; 0.784 with the filter) and
  gains `LOW_DEPTH_WEIGHTS`. AADR's figure is the individual's; the BAM read is one file
  of four libraries (`validation/results/aadr/` `slices.tsv`, `expected.tsv`), which may
  be why it is shallower; not looked into further. So no AADR call moves: 27 of
  the 100 rows are below 5x (28 of 74 and 1 of 26 with the filter), and the rows whose score
  differs are 25, 19 and 8 where the unfloored measurement had 31, 24 and 9.
- **One read row of the simulation differs, in its label alone.** Cell `d_e2_5x_50` (5x
  nominal, 2% error, 50-base reads), node X2d2: the call is X2d2 and exact on both sides,
  and the label goes from high to medium. Made again on the laptop: the sample's `depth` is
  5.08, just above the floor, so it is scored with the new file; X2d2's path has 195C,
  16189C and 16278T, which now weigh less. All 42 sites of the path are supported on both
  sides, so what the sample has off the path (read errors, at 2%) counts for more of its
  weight, and the score goes from 0.901 to 0.892, across the 0.9 line. The prediction said
  no read call at 5x and above moves, which holds; it did not count labels.

Agreement with Haplogrep 3.3.2's stored calls, base then head (concordance, not accuracy):
VCF 1,430 to 1,434 on its `rsrs` calls and 2,058 to 2,069 on its `rcrs` calls; FASTA 2,394
to 2,383 and 2,061 to 2,072; HGDP 761 to 761 (1 leaves, 1 reaches) and 676 to 678; NYGC 467
to 465 and 409 to 410; AADR's published column 54, 39 and 20, unchanged.

Not done: the stored results of `validation/results/` and
`tests/truth/simulation/results/` on `rsrs` have not been made again with the new weights;
`rcrs` and `rcrs17` were not run on the VM (on the laptop, 0 of 10,412 rows differ).
