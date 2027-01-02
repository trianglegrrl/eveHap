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

## Quality and warnings where the call did not move

`moved_calls.tsv` holds only the records whose haplogroup differs. Among the others the
score is computed on the new listing, and the quality and the warnings change for these
many:

| Calls not moved | `rcrs` | `rsrs` | `rcrs17` | mitoLeaf |
|---|---|---|---|---|
| `medium` to `high` | 866 | 1,271 | 920 | 1,013 |
| `high` to `medium` | 53 | 71 | 47 | 41 |
| `low` to `medium` | 28 | 31 | 29 | 28 |
| `high` to `low` | 2 | 2 | 2 | 2 |
| `medium` to `low` | 1 | 1 | 1 | 1 |
| `HOTSPOT_VARIANT` gained / lost | 5,974 / 56 | 6,075 / 56 | 6,077 / 56 | 5,984 / 57 |

Of the 53 from `high` to `medium` on `rcrs`, 47 end at 0.890 to 0.899, 39 fall by 0.03 or
less and the lowest ends at 0.839. Nearly all are a misreading replaced by a published
form (`309T 310C` to `309d 315.1C`, `310d` to `310C 315d`, `16188d` to `16188T 16189C
16193d`). Two are not a published form and keep their call: EF657339.1 (`8283d 8284d` to
a five-base deletion and three more changes, 0.898) and PP084197.1 (`16191.1T` to `16192T
16192.1C`, 0.899).

The two from `high` to `low` are MZ459839.1 and MZ460087.1: six C inserted after 16195
(`16195.1CCCCCC`) are listed `16191.1CCA 16192T 16193.1CCC 16194C 16195C`, and the score
goes from 1.000 to 0.500 on every tree; the call is H2a2a1 before and after, which is
mitoLeaf's. They are two of the 50 records with an insertion of four or more bases that
comes out in more pieces than it went in (no call of the 50 moves). A known issue, not
fixed in this version (TASKS.md A45); only an insertion of more than 18 bases is left
whole.

## The record's own bases

The review of the build found that the step could write over an insertion the record has
at the position before a region (the rCRS with `301.1G 303.1A` came out `301.1C 309d`).
A spelling is now taken only if it gives the region's bases back. No record of the 73,165
had lost a base. The whole set was run again with the fix, and one row differs on each
tree, OM489674.1: it has a C inserted after 16174, the position before the 16175-16197
region, which the first build listed `16174.1C 16182C 16193d` for the reader's six
changes at 16175-16180 (the same bases). The reader's are now kept there. Its call, M2b,
and its quality (`high`) do not move; the score is 0.926 for 0.924 on `rcrs`, 0.910 for
0.920 on `rsrs`, 0.927 for 0.924 on `rcrs17` and 0.914 for 0.924 on mitoLeaf. Every other
row of the 26,224, 26,222, 26,222 and 26,149 is the same on every field, so every count
above and every row of `moved_calls.tsv` is as before.
