# A43: calls moved by reading a mitoLeaf motif's ambiguous symbol as either state

What moved when an ambiguous symbol in a mitoLeaf motif (`16093Y`, `965c`) stopped being read
as nothing and was read as either of the states it contains (TASKS.md A43,
`docs/design/motif-ambiguity.md`). **Agreement with Haplogrep 3, or with eveHap on another
tree, is concordance, not accuracy**: no sample here has a known true haplogroup.

Run on 2027-01-02 (UTC) on one Mac laptop: base `3545be0` against the change, each as
`evehap classify INPUT --tree-type mitoleaf --workers 1 -q -o X.tsv --json-output X.json`
with `EVEHAP_DATA_DIR` naming the directory of the pinned tree, compared row by row on every
field of the JSON rows but provenance (`input`, `tree`, `provenance`).

## The data

- **Tree.** The pinned mitoLeaf tree, sha256
  `bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452` (`evehap download`
  fetches and checks it). Its derived weights table is not changed by A43: sha256
  `9a7af58cd51ef60de9b186d63ce05b7a387a2169546c71c32a627231376c2acc` in every row, before
  and after.
- **1000 Genomes phase 3, 2,534 complete sequences**, as a FASTA (sha256 `6df01302...07e4`)
  and as the same sequences written as one HSD file (sha256 `e2122cd4...f7eb`, one token for each
  difference from the rCRS). Public; not in the repository.
- **The golden set**, `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz`, 129 of those
  sequences.

## What moved

| Input | Rows | Calls moved | Same call, score moved | Same call, quality moved | Only `expected_mutations` differs |
|---|---|---|---|---|---|
| phase 3 FASTA, `mitoleaf` | 2,534 | 27 | 446 (438 up, 8 down) | 13 (12 up, 1 down) | 1,753 |
| phase 3 HSD, `mitoleaf` | 2,534 | 27, the same 27 | 446 | 13 | 1,753 |
| golden set, `mitoleaf` | 129 | 1 (one of the 27) | 22 (21 up, 1 down) | 1 (up) | 95 |
| each of the three inputs on `rcrs`, `rsrs` and `rcrs17` | 2,534, 2,534, 129 | 0 | 0 | 0 | 0: TSV and JSON the same bytes |

Every `mitoleaf` row differs in `expected_mutations`, which now lists the symbols on the
call's path, the top node's `16181M 16182M 16183M 16519Y` among them.

FASTA and HSD give the same call, score, quality and lists for all 2,534, before and after.
The Python scorer (`EVEHAP_SCORER=python`) gives the same bytes as the compiled one, TSV and
JSON, on both phase 3 inputs; so do `--workers 4` and `--workers 1`.

### The 27 moved calls (`moved.tsv`)

| From | To | Calls | What the tree says |
|---|---|---|---|
| `A2` | `A2+(64)` | 12 | The branch is `64Y`; each sample has 64T |
| `M7b1a1` | `M7b1a1+(16192)` | 11 | The branch is `16192Y`; each sample has 16192T |
| `L1b1a` | `L1b1a4` | 2 | The branch is `8790A 16114R` after `16114A`; each sample has 8790A and 16114G |
| `D4j` | `D4j+(16286)` | 1 | The branch is `16286Y`; the sample has 16286T |
| `HV13` | `HV13a` | 1 | The branch is `72Y` and six firm states; the sample has 72C and three of the six |

Judged from the tree, all 27 are **better**; none is a toss-up or worse:

- 24 move from a parent to its one-symbol child on the state the symbol adds, which the
  old reading listed as private. For all 24 the `rcrs` tree, whose file writes that state
  firmly (`64T`, `16192T`, `16286T`), gives the same node, in eveHap at the base and in
  Haplogrep 3.3.2.
- The two `L1b1a4` carry every state of the branch. At `L1b1a` both states were listed as
  private. The `rcrs` tree writes L1b1a4 as `8790A` under `16114A` and does not allow
  16114G, so eveHap and Haplogrep 3 call `L1b1a` there: the symbol is what mitoLeaf adds.
- `HV13a` was already the best-scoring node and the call had backed off from it, its
  branch at three sites for and three against. With `72Y` carried it is four to three,
  which the count test for complete input accepts (TASKS.md A42). It is the narrowest of
  the 27; the `rcrs` tree gives `HV13a` too.

**21 of the 27 go from `high` to `medium`** (all but the three that were `medium`, and
`D4j+(16286)` and the two `L1b1a4`, which stay `high`): a call whose own branch is
supported only at a state the tree changes on 20 branches or more is capped at 0.899
(`docs/thresholds.md`), and 64T and 16192T are such states. The `rcrs` tree gives these
samples the same 0.899 `medium`. The call is deeper and its label says what it rests on.

### Rows whose call did not move

- 438 scores rise (by at most 0.087): a state the symbol adds is now found and expected
  and no longer private (473 rows list fewer `extra_mutations`). The 12 that become `high`
  are 8 `L3e2a1b1` (`499R`), 2 `M30b` (`13980R`), and `T2g` and `R6a2a`, whose scores
  cross 0.9.
- 8 scores fall (by at most 0.021; one `H1b1` goes from 0.920 `high` to 0.899 `medium`):
  each has a variant that no node expects as a firm state but some symbol contains, which
  now counts in the sample's informative weight at every node.
- One call keeps its node and changes `call_status`: HG02016, `M23'75`, was `called` and
  is now `resolved_to_ancestor` from `M23`, which carries `8188R` and so outscores it but
  has 7 of its 18 branch states.

## Time

The same interpreter and compiled module, base and change alternating, one process,
`--tree-type mitoleaf`, user CPU seconds (the laptop was shared and loaded, load average
about 40, so wall-clock time is not given):

| Input | Base | Change |
|---|---|---|
| phase 3 HSD, 4 rounds | 10.40, 10.61, 10.76, 10.49 | 11.02, 11.26, 10.82, 10.90 |
| phase 3 FASTA, 2 rounds | 27.29, 27.30 | 27.76, 27.80 |

About 0.45 s more for 2,534 samples on either input (4% of the HSD run, under 2% of the
FASTA run), 0.07 s of it at start-up: every node has one more state (`16181M`) in the
scorer's loop. To be timed on a quiet machine.

## Not run here

The truth simulation, the 3,000 GenBank records of A35, VCF and read input, and the fast
tier and whole suite: left for the VM.
