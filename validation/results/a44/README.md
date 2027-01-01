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

## Measured before the build, every input scored with the new file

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

## Still to run, on the VM, with the floor in place

The reads and the simulation were measured with the new file scoring every input. With the
floor, predicted from `measured/` and each sample's depth:

- **Phase 3 VCF, 2,534:** the 20 of `measured/vcf-phase3.rsrs.moved.tsv`, no other. A VCF
  is never below the floor.
- **HGDP, 828:** HGDP00601 (H4b to H4b1) and HGDP00688 (D4+195T! to D4i). Both are
  high-coverage genomes, far above 5x on the mtDNA. HGDP01386 stays H.
- **NYGC, 500:** HG02031, HG02419 and NA07051, as measured; 30x genomes.
- **AADR, 100:** I1723 (U5b2a1a+16311T! to U5b2a1), with and without the filter; AADR lists
  its mtDNA coverage as 21x. Of the 53 individuals whose mtDNA coverage AADR lists, 7 are
  below 5x; those and any other row whose `depth` is below 5 keep Haplogrep's file, so
  at most the measured 31, 24 and 9 rows will differ in score, and each such row gains
  `LOW_DEPTH_WEIGHTS`. Which rows those are was not measured.
- **Simulation, 40,000 on `rsrs`:** the 12 VCF rows of `measured/sim.rsrs.moved.tsv` and
  none of its 17 read rows: every one is in a cell of nominal depth 2x or less, and the
  row's `depth` there (a mean over the positions seen) is below 5. Outcomes predicted:
  exact 27,255, ancestor 11,293, NA 1,378, wrong 74, wrong and high 7. The cells at 5x and
  above, which are scored with the new file, moved no call in the measurement.
- `rcrs` and `rcrs17`: no row differs.
- The stored results of `validation/results/` and `tests/truth/simulation/results/` on
  `rsrs`, made again.
