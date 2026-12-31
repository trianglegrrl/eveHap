# A35, A37: calls moved by the mitoLeaf tree's derived weights

What moved when a mitoLeaf tree stopped being scored with every mutation weighing the same and
got weights derived from its own branch counts (TASKS.md A35 and A37,
`docs/design/mitoleaf-weights.md`). **Agreement with mitoLeaf's placement is concordance, not
accuracy**: mitoLeaf placed these records with its own caller on its own tree, and no record
here has a known true haplogroup.

Run on 2026-12-29 on one laptop: base `f1f312c` against the change, each as
`evehap classify -q --tree mitoleaf_tree.json --tree-type mitoleaf FASTA`, compared row by row
on every field but provenance.

## The data

- **Tree.** The pinned mitoLeaf tree, `docs/data/tree.json` at mitoLeaf commit `25b6076`,
  sha256 `bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452`
  (`evehap download` fetches and checks it). Its derived weights table has sha256
  `9a7af58cd51ef60de9b186d63ce05b7a387a2169546c71c32a627231376c2acc`, which every row of the
  run records as `weights_sha256`.
- **Records.** 3,000 public GenBank mitochondrial genomes, listed in `sample.tsv` by accession
  and version. They were drawn for the diagnosis of A37 (2026-12-29) from the 71,046 records
  the pinned tree lists under its nodes; the draw was seeded, and the seed and its script were
  not kept with the files, so the list here is the record of it. The sequences are not in the
  repository: each is `https://www.ncbi.nlm.nih.gov/nuccore/<record>`. The FASTA classified held
  the 3,000 in the order drawn, 49,742,903 bytes, sha256
  `454baeaf2c6d59115559c5bcb9e1db99d955acf649d28b547dde55e0af1f395e`.
- **mitoLeaf's placement** of a record is the node whose `profiles` list in the tree file names
  it. Each record is listed under one node; all 3,000 were checked against the pinned tree.

## The test

`tests/test_integration/test_mitoleaf_weights.py` classifies the eight records of the report
that A35 and A37 name and checks each call. It skips unless two files are in a `data` directory
beside the repository (`tests/external_data.py`): `data/mitoleaf/mitoleaf_tree.json`, the
pinned tree, and `data/mitoleaf/a35_records.fasta`, the records DQ282418.1, MZ386932.1,
JN655806.1, JQ702358.1, MZ387429.1, MZ387642.1, MZ920407.1 and JQ044839.1 from GenBank, each
named by its accession and version.

## What moved

3,000 rows; 70 calls moved; 2,999 rows differ in some field, because the scores and the
alternatives listed change with the weights (score 2,309 rows; quality 181: 156 medium to high,
23 high to medium, 1 low to medium, 1 medium to low).

| Class | Calls | Meaning |
|---|---|---|
| `to` | 55 | the new call is mitoLeaf's placement |
| `away` | 7 | the old call was mitoLeaf's placement |
| `other` | 8 | neither is |

Calls that are mitoLeaf's placement: 2,768 before, 2,816 after.

`moved.tsv` lists the 70: `record`, `old_call`, `old_quality`, `new_call`, `new_quality`,
`mitoleaf_placement`, `class`.

## The seven that moved away

Read from each record's mutations against the nodes' own polys. The rule was not adjusted
for them.

| Record | Old, mitoLeaf's | New | Which is better supported |
|---|---|---|---|
| FJ748724.1 | A8a | A | Close. It has A8a's 64T and 146C, both among the tree's most repeated, and lacks A8's 16242T. A is their ancestor: a less specific call, not another branch. |
| JX171088.1 | H11a2 | H24 | mitoLeaf's. It has 13759A, 14587G, 16311C, 195C and 16293G of the H11a2 path and lacks 961G and 8448C, each written once in the tree and so weighing 10. H24 explains 16293G alone. The record also has 16092C, but H11a2's own `16092Y` is an ambiguity code, which eveHap does not score (TASKS.md A9); Haplogrep 3's adaptation of the tree writes it `16092C` and keeps H11a2. |
| KY408465.1, KY408539.1 | H1+152 | H23 | Even. Each has H1's 3010A with 152C, and H23's 10211T, and lacks nothing of either. 3010A is written on 20 branches and 10211T on 2, so the rule takes 10211T; by count H1+152 explains one more. |
| KY670916.1 | N1b1a+195 | N1b1a | mitoLeaf's. N1b1a5 scores best with 4967C found and 12007A lacking, one for and one against, so the call backs off to N1b1a, the parent of both. It has 195C and lacks nothing of N1b1a+195. |
| PV621636.1 | H1+152 | H | mitoLeaf's. H1+152 (3010A 5.2, 152C 1.0) and H71 (6164T 6.2) tie exactly, and a tie reports the common ancestor. It has all three mutations; weights of one decimal make such a tie possible. |
| PX366801.1 | A5b1b | A5 | mitoLeaf's. It has 1709A, 16235G and 16234T of A5b1 and A5b1b and lacks A5b's 960.1C with 961C and A5b1's 16126C. A5 is their ancestor. |

In four of the seven the new call is an ancestor of mitoLeaf's placement.

## The eight others

- KJ445894.1, KY408223.1, KY409169.1, KY409480.1, KY409486.1 and KY409512.1: J1c (medium) to
  J1c2 (high), where mitoLeaf has J1c3. Each has both J1c2's 188G and J1c3's 13934T and lacks
  nothing of either; 188G is written on 8 branches (weight 6.7) and 13934T on 12 (6.0), so
  J1c2 scores about 0.0015 above J1c3. Before, the two tied and the call was their parent.
  See the next section: these are probably wrong calls.
- HQ012049.1: A+152+16362 to `A2+(64)+@153`, where mitoLeaf has `A2+(64)+@16111`. It lacks
  both 153G and 16111T.
- MW389261.1: H1 to H1+16239, where mitoLeaf has H1e. It has both 16239T and 5460A.

## High-quality calls on another branch

Of the 3,000, by where the call stands to mitoLeaf's placement, high quality only:

| Call is | High before | High after |
|---|---|---|
| the placement | 2,087 | 2,219 |
| an ancestor of it | 37 | 28 |
| a descendant of it | 0 | 0 |
| on another branch | 2 | 12 |

The 2 before were HQ012090.1, now A2d and at its placement, and MG660534.1 (B4b1a3a; mitoLeaf
B4b1a2g), which remains. Eleven are new, each of medium quality before:

- KY409512.1, KY408223.1, KY409480.1, KY409486.1, KY409169.1 and KJ445894.1: J1c to J1c2,
  placed J1c3.
- KY408465.1 and KY408539.1: H1+152 to H23, placed H1+152.
- HQ012049.1: A+152+16362 to `A2+(64)+@153`, placed `A2+(64)+@16111`.
- OM489695.1 and OM489720.1: `M65a+@16311` before and after, 0.897 medium to 0.921 high,
  placed M65a1. They are not in `moved.tsv`, because the call did not move: only its label
  rose.

**The six J1c2 calls are probably wrong.** J1c3 records that also carry 188G are now called
J1c2 at high where they were J1c at medium. All six carry both 188G, J1c2's one mutation, and
13934T, J1c3's one. The reviewer of this change read the sequences and the tree (2026-12-29):
188G recurs inside J1c3 (records in J1c3g, J1c3h and J1c3k carry it), while none of the 329
records under J1c2's subclades carries 13934T, so J1c3 is the better-supported placement. In
the reviewer's GenBank cache 40 J1c3 records carry 188G, about 10% of the J1c3 records
there, and 35 of them are now J1c2 at high.

This is how the weighted score behaves, not something new to the mitoLeaf tree: the bundled
trees give these 11 records the same calls at high, rcrs 11 of 11, rcrs17 10 of 11 and rsrs
8 of 11. Haplogrep 3 on its adaptation of the mitoLeaf tree says J1c2 too, with the same two
weights (6.7 against 6.0) and a score of the same form, so its agreement is not independent
support.

## The 23 records of the report

The 19 records of the mtDNA diversity session's report with a placement, and its 4 no-calls,
on the same tree: 23 rows; 6 calls moved; 19 rows differ in some field.

| Record | mitoLeaf's placement | Before | After |
|---|---|---|---|
| DQ282418.1 | A2d | `A2+(64)+@16111` high | A2d high |
| MZ386932.1 | A2d | `A2+(64)+@16111` high | A2d high |
| JN655806.1 | L3b1a2 | `L3b1a+@16124` high | L3b1a2 high |
| JQ702358.1 | W9 | W4a high | W9 high |
| MZ387429.1 | W9 | W4a high | W9 high |
| MZ387642.1 | K1a36 | K1a26 high | K1a+195 medium |

MZ387642.1 now scores K1a36 best; its branch has 1187C and 6357T for it and 6182A against, and
one conflict needs three supports, so the call is K1a+195, the parent of K1a36. Not moved:
MZ920407.1 (X2m'n; mitoLeaf X2c2: it has X2m'n's 226C, and of the X2c2 path 16255A and 15314A
but not 227G), JQ044839.1 (`L2a1+143+@16309`; TASKS.md A38), KF540810.1 (B4b1a2b, the parent of
mitoLeaf's B4b1a2b2), the ten records A34 moved to mitoLeaf's placement, and the four no-calls
(A36).

## The golden set

The 129 records of `tests/fixtures/golden` (1000 Genomes phase 3):

- On the three bundled trees: 387 rows, 0 calls moved, 0 rows differ in any field, provenance
  included.
- On the mitoLeaf tree: 129 rows, 3 calls moved, 129 rows differ in some field (score 104 rows;
  quality 9, each medium to high). HG01746: U5b to U5b3a2. NA11893: V (backed off from V23) to
  `V+@72`. NA18566: C5+16093 to C. No placement by mitoLeaf exists for these records. For
  comparison, on another tree: Haplogrep 3 on the bundled rcrs tree calls them U5b, V23 and C.

## The truth simulation and the read-depth floor

The 3,000 records above are finished sequences. For reads, the truth simulation
(`tests/truth/`) was run on the pinned mitoLeaf tree on 2026-12-29, on a VM (40 workers, 23.2
minutes), with the harness of branch `sim-margin` on `9cee2b4`: 400 nodes in 100 cells, each
of the 40,000 samples scored with the derived weights and with every mutation weighing the
same. Here the true haplogroup is known, so these are accuracy figures.

| Scoring | Exact | Ancestor | NA | Wrong | Wrong and high |
|---|---|---|---|---|---|
| Every mutation weighing the same | 27,969 | 10,678 | 1,310 | 43 | 1 |
| Derived weights | 27,999 | 10,624 | 1,304 | 73 | 4 |

By the cell's input, with the derived weights and then without (exact / ancestor / NA / wrong /
wrong and high):

| Input | Samples | Derived weights | Every mutation the same |
|---|---|---|---|
| Reads, 0.1x | 5,600 | 501 / 4,017 / 1,054 / 28 / 0 | 500 / 4,025 / 1,060 / 15 / 0 |
| Reads, 0.5x | 5,600 | 2,645 / 2,918 / 15 / 22 / 0 | 2,645 / 2,929 / 15 / 11 / 0 |
| Reads, 1x | 5,600 | 4,015 / 1,564 / 6 / 15 / 2 | 4,012 / 1,572 / 6 / 10 / 0 |
| Reads, 2x | 5,600 | 5,039 / 555 / 3 / 3 / 1 | 5,036 / 561 / 3 / 0 / 0 |
| Reads, 5x | 5,600 | 5,545 / 54 / 1 / 0 / 0 | 5,544 / 55 / 1 / 0 / 0 |
| Reads, 10x | 2,000 | 1,989 / 11 / 0 / 0 / 0 | 1,989 / 11 / 0 / 0 / 0 |
| Reads, 20x | 2,800 | 2,529 / 271 / 0 / 0 / 0 | 2,529 / 271 / 0 / 0 / 0 |
| Reads, 30x | 800 | 800 / 0 / 0 / 0 / 0 | 800 / 0 / 0 / 0 / 0 |
| Whole input that is not reads (FASTA, VCF, HSD; clean and perturbed) | 3,600 | 3,569 / 24 / 3 / 4 / 1 | 3,547 / 44 / 3 / 6 / 1 |
| Partial input that is not reads (HSD ranges, an array's sites) | 2,800 | 1,367 / 1,210 / 222 / 1 / 0 | 1,367 / 1,210 / 222 / 1 / 0 |

So eveHap scores reads below a mean depth of 5 with every mutation weighing the same, and
everything else with the derived weights (TASKS.md A35, `docs/design/mitoleaf-weights.md`).
Taking each cell's nominal depth for the sample's, that gives 27,992 exact, 10,657 ancestor,
1,310 NA, 41 wrong and 1 wrong and high.

A slice of the simulation was run with the floor in place, on one laptop (25 nodes in the
same 100 cells; each of the 2,500 samples scored three ways: as eveHap now does, with the
derived weights at every depth, and unweighted):

- Reads in cells of nominal depth below 5x: 1,400 samples, all 1,400 scored unweighted, each
  row equal to the unweighted run's in call, quality, outcome and depth.
- Input that is not reads: 400 samples, each row equal to the derived-weights run's.
- Reads in cells of nominal depth 5x and above: 700 samples. 611 have a measured depth of 5 or
  more and equal the derived-weights run's rows; 89 have a measured depth below 5, were
  scored unweighted and equal the unweighted run's rows. All 89 are in the four 5x cells read
  with `--damage-filter`, which ignores damage-like bases at the read ends (89 of their 100
  samples; depths 4.81 to 4.99). No sample of a nominal depth below 5x measured 5 or more.
- The measured depth is a mean over the positions observed, so it is above the nominal depth
  where the genome is partly covered (minimum, median, maximum): 0.1x 1.00, 1.03, 1.29;
  0.5x 1.14, 1.26, 1.37; 1x 1.42, 1.57, 1.72; 2x 2.18, 2.30, 2.49; 5x 4.81, 5.03, 5.16;
  10x 9.50, 9.97, 10.01; 20x 19.02, 20.00, 20.04; 30x 29.99, 30.01, 30.04.
- In the slice the three scorings differ little (exact 1,884 as eveHap now does, 1,885 with
  derived weights everywhere, 1,883 unweighted; 4 wrong each): 2,500 samples are too few to
  show the difference in wrong calls. The full run is for the VM.
