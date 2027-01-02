# A39: a FASTA's length-variant regions read as the published alignment

The moved-call list for TASKS.md A38, A39 and B23's gap 6 (`docs/design/fasta-alignment.md`).
Base is `eeda120`; the build is the commit that adds `evehap/core/length_variants.py`. Run
on 2027-01-02 on a shared Linux box (razorback, 16 cores, loaded by other runs), not on a
laptop.

## The data

All 73,165 public complete mtDNA sequences of GenBank that mitoLeaf's tree is built from
(the 37 shards of the mitoLeaf enrichment run). Public data; only the accession and
eveHap's calls are here, no sequence. Each record was read once by the FASTA reader and
classified twice by the build, with `Classifier.read_length_variants` switched off (base)
and on. On one shard of 2,000 records the two were checked against the CLI at `eeda120`
and at the build, row by row.

## `moved_calls.tsv`

One row for each record whose haplogroup differs, on each tree: `rcrs`, `rsrs`, `rcrs17`
and mitoLeaf (the pinned tree of `EVEHAP_DATA_DIR`). `haplogrep3` is filled for the four
records of the fourth group below. `mitoleaf_haplogroup` is the
haplogroup mitoLeaf publishes for the accession (71,050 of the records have one). The
verdict compares the two calls by their distance to it in mitoLeaf's tree, so it is
concordance with mitoLeaf, which follows the same notation (Huber 2018), not accuracy.

| Tree | Listed differently | Calls moved | Better | Same distance | Worse | Not judged |
|---|---|---|---|---|---|---|
| `rcrs` | 26,224 | 185 | 128 | 2 | 36 | 19 |
| `rsrs` | 26,222 | 176 | 101 | 0 | 37 | 38 |
| `rcrs17` | 26,222 | 130 | 81 | 0 | 35 | 14 |
| mitoLeaf | 26,149 | 155 | 111 | 3 | 35 | 6 |

No record loses `16189C` on any tree, and no record failed to read.

## The calls that are worse

- **Near-reference back-off** (27, 33, 26, 27; on `rsrs` 8 more and 4 from H to
  H1+16311T! are among the not judged): H2a2a1 or H2a2a to R, N, L3 and the like at 0.5 to
  0.65. The misread `310C` was a private variant that held the call. TASKS.md A45.
- **`16188.1C` read as SWGDAM's example 14** (8, 0, 8, 7; on `rsrs` 9 among the not
  judged): `16189C 16190T 16193.1C`, and the call goes to a "+16189" node where mitoLeaf
  has its parent. The published example requires the spelling.
**The published spelling exposes a scorer tie or back-off** (1, 4, 1, 1): four records
whose old call rested on the misreading. The deciding fact is the HSD column: at the base
commit the same sequence as an HSD line in the published spelling already got the new
call, with the new score, so the FASTA now agrees with the other inputs and the move is
the scorer's, not the speller's. Each was run: FASTA and HSD line at `eeda120`, FASTA at
the build, Haplogrep 3.3.2 on the FASTA (`phylotree-fu-rcrs@1.3`, `phylotree-rsrs@17.0`).

| Record, tree | Before | After | mitoLeaf | Haplogrep 3.3.2 | Its HSD line in the published spelling, at `eeda120` | The spelling | What the sequence has and lacks |
|---|---|---|---|---|---|---|---|
| JX128061.1, all four (`rcrs` shown) | H5a 0.920 | H5a1a 0.953 | H5a | H5a1a | H5a1a 0.953 | `309.1CT 310C` to `309.1C 315.1C` | has H5a1a's `721C`, lacks H5a1's `15833T`: one step either way |
| MT554219.1, `rsrs` | T 0.731 | T2d1b 0.743 | T | T | T2d1b 0.743 | `309.1CT 310C` to `309.1C 315.1C` | has `194T`, `200G`, `5747G` and `7295G` of the path to T2d1b, lacks 11 of its mutations, 4 of them lacking at T already (`13368A`, `14905A`, `15452A`, `15607G`) |
| OL505327.1, `rsrs` | F2 0.676 | F 0.687 | F2 | F2 | F 0.687 | `247d 249G` to `247A 248G 249d` | has F2's `1005C`, `7828G`, `10586A` and `12338C`, lacks its `1824C`, `10535C` and `13708A`; F's `249d` is now matched |
| PX366965.1, `rsrs` | B4'5 0.834 | R 0.815 | B4'5 | B4'5 | R 0.815 | `308T 310d` to `308d 309d 315.1C` (Bandelt 2008's own) | has B4'5's 9-bp deletion, lacks its `16189C`; the private `309d` now weighs 8.8 where `308T 310d` weighed nothing listed, so B4'5 explains less of the sample than R |

Haplogrep 3 agrees with the new call for JX128061.1 and with the old call for the three on
`rsrs`, which are therefore losses: two of depth (F2 to F, B4'5 to R) and one call deeper
than the sequence supports (T to T2d1b). On `rcrs` those three keep their call (T 0.773,
F2 0.739, B4'5 0.839). They are named cases of TASKS.md A45. The guard is not bent for
any of the four.

EU482386.1, which the design's review named as a loss, does not move: D4e4a1 before and
after (0.995 to 0.984; its tract is 10 C, T, 7 C, so D4e4a1's `310C` is not there).

## Not judged

Not in mitoLeaf's list (9, 7, 7, 6), or a haplogroup name mitoLeaf's tree does not have
(10, 31, 7, 0). On `rcrs` the 10 are mitoLeaf's L0a1a2a and the like, which the tree names
L0a1a2*1. On `rsrs` 21 of the 31 belong to the groups above and the other 10 are the
`rsrs` tree's name for mitoLeaf's own haplogroup (V6, M45, H+152, G2a1+16189,
L2a1+143+16189+(16192) and JQ044839.1, the record of A38). EF657336.1, not in the list,
loses its `8277C` to the spelling `8276.1CC 8279C 8279.1C`: L1c1b1 to L1c1b on `rsrs` and
`rcrs17`, and deeper on the other two.
