# A FASTA record read as the published alignment in the length-variant regions: design

Built on 2027-01-02 UTC (`evehap/core/length_variants.py`); "What moves on real data" and
"Speed" hold the build's own measurements. Draft 2 of the same day is the rest. Draft 1
(569b881) was reviewed and the review challenged
(`/tmp/fasta-alignment-review/report.md`, `/tmp/fasta-alignment-challenge/report.md`: 2
findings held, 4 corrected, 2 added). The verdict: the event model stands, the guard
changes, and the real-data evidence of draft 1 was the wrong data. This draft makes the
ten changes of the challenge's list, summed up at the end, and is what is built. For
`TASKS.md` A38, A39 and B23's gap 6 (99 expected failures), on `fasta-alignment` at eeda120
(`empop-notation`).

The numbers were measured with prototypes kept in scratch (mine,
`/tmp/fasta-alignment/scratch/respell.py`; the reviewer's changed guard,
`/tmp/fasta-alignment-review/s/alt/respell.py`). They are evidence for this note, not the
implementation, and are not committed. Numbers quoted as the challenge's were measured by
the challenge on all 73,165 public complete sequences with the reviewer's prototype, on
the branch before it was rebased; the build measured them again on `eeda120`.

## What is true today

**The reader.** A record is aligned to the rCRS in pieces by Biopython's `PairwiseAligner`
(match 2, mismatch -1, gap open -10, extend -0.5; `evehap/adapters/region_alleles.py`) and
the first optimal alignment is taken. A deletion is then moved 3'
(`evehap/adapters/deletions.py`) and an insertion stored at its 3'-most anchor
(`AlleleProfile.add_insertion`). The reader is all Python at this commit, the fast engine
(`evehap/adapters/fasta_profile.py`) and the reference engine (`evehap/adapters/fasta.py`,
`EVEHAP_FASTA=reference`) alike; `crates/` holds the scorer only. The reader does not know
the tree.

**At classify time**, for every input format (`evehap/core/classifier.py`): deletions are
placed, `read_in_tree_notation` (`evehap/core/tree_spellings.py`) re-spells a cluster of the
tree (an indel and the tree's states within 3 bases) when the sample's bases there equal
exactly one combination of tree states, and the hotspot list is taken out of the score.

**So three things go wrong**, shown by the CLI on a sequence built from the published
tokens (`tests/empop_notation_forms.py`, `tests/empop_notation_examples.py`, bundled tree):

| Published | Read today (`extra_mutations`) | Call today | Cause |
|---|---|---|---|
| M30a with `523d 524d` | `513d 514d` | M30 | affine gap takes the 5' end of the AC repeat; M30a's `513A` is lost |
| U4a2 with `315d` | `310d` | U4a | the T is deleted, not a C; `310C` is never written |
| J2a1a1a with `315.1C` | `310.1T` | J2a1a1 | `311T 315.1C` is two events, one insertion is cheaper |
| H with `309.1C 315.1C` (A39) | `309.1CT 310C` | H, 0.949 | one insertion and a substitution beat two insertions |
| H1+16189 with `16193.1C` | `16188.1C` | H1+16189 | the insertion lands in the wrong tract (16184-16188) |
| X2b+226+16192 with `16191.1C` | `16192.1T` | X2b+226 | `16192T` is never written |
| SWGDAM 18: `55.1T 59d 60d 65.1T 66T` | `56T 57A 60C 61G 62T 63C 64T 66T` | | gap open -10: eight substitutions are cheaper than four indels |
| SWGDAM 12: `16183C 16189C 16193.1C 16195d` | `16194C 16195A` | | the same, two transversions for an insertion and a deletion |
| H5'36 with `455.1T` | `456.1T` beside `456T` | H5'36 | the bases are right; the insertion is named 3' of the substitution |

Of SWGDAM's 36 examples the reader's own spelling differs from the published one in 29 (on
the bare rCRS), in 29 different shapes; `read_in_tree_notation` repairs those that are one
cluster of the tree (`16189d` for `16189C 16193d`, `247d`, `8270-8278d`), leaving 23.

**The 99 gap 6 failures, by cause** (all three notation files at the base: 763 pass, 105
expected failures, 99 of gap 6 and 6 of gap 7):

| Cause | Tests | Which |
|---|---|---|
| A length change of the C tract 16184-16193 placed or shaped otherwise | 39 | examples 1, 2, 6, 8, 9, 10, 12, 13, 14, 15 (30 listings, 1 call); 5 records (8) |
| The same at 303-315 | 34 | examples 27 to 33 (21 listings, 5 calls); 5 records (8) |
| 50-70 read as substitutions or one wrong indel | 18 | examples 16, 17, 18, 20, 22, 23 (14 listings, 4 calls) |
| 568-573 (`574d` for `573d 574C`) | 4 | example 35 (3 listings, 1 call) |
| The AC repeat (`513d 514d`) | 2 | M30a with `523d 524d` |
| The name of an insertion beside a substitution (`456.1T`) | 2 | H5'36 with `455.1T` |

(68 are `test_the_sequence_lists_the_published_variants`, 11
`test_the_sequence_and_the_line_get_one_call`, 20 in `tests/test_empop_notation.py`. A
listing is counted on each background it fails on.)

**On real data.** Of the 2,534 phase 3 records (`/tmp/hsd-speed/kg2534.fasta`, sha256
6df01302...07e4) 31 windows are in a spelling nobody publishes: `309T 310C`
for `309d 315.1C` (7 records), `56d 57d` beside M39's `58d` (6), `5894d` (3), `513d 514d`
(HG01842), `310d 311T` beside `309d` for `309d 315d` (HG03015), `16189d` beside `16185T` or
`16186T` (2), `8277d` (HG00513), `56d` (NA19654), and `247d` and `8270-8278d`, which the
cluster step already repairs (9).

## What the sources say, and what they do not

Read in the original (`~/projects/haplotyping-papers`; no PDF is copied here):

- **Bandelt and Parson 2008**, p. 18, three rules: (1) the phylogenetic alignment, by
  weighted parsimony; (2) the long C tracts are always scored with `16189C` and `310C`,
  later interruptions as transitions, and length variation of the A tract as transversions
  (`16183C`, `16182C`); (3) indels 3' unless the phylogeny says otherwise.
- **Parson et al. 2014** (ISFG), 3.2: the same three, and the AC repeat 514-524 at its 3' end.
- **Huber et al. 2018** (SAM 2): the only published *procedure*. 2.3: a sequence differs
  by point mutations, block indels and **run-length changes at listed hotspots** (Table 2:
  16193 C, 291 A, 309 and 315 C, 455 T, 463 C, 524 AC, 573 C, 960 C, 5899 C, 8276 C, 8285 C,
  8289 the 9-base repeat). 2.4: each event costs the log of how rare it is in EMPOP, about
  1.0 for a common event, capped at 2.0 for a transition never seen and 2.667 for a
  transversion or indel never seen; a run-length step about 0.4 to 0.5. 2.5: among equal
  costs, fewest events, then indels 3'. 3.1: named conventions (`60.1T` in 50-70; `310.1T`
  is `311T 315.1C`; indels at the rCRS junction, `455.1T 456T`, `960.1C 961C`; `16183d
  16189C` is `16183C 16189C 16193d`; `16258d` is `16262d`).
- **SWGDAM 2024** supplement: the 36 examples are "the phylogenetic alignment ... as
  verified using EMPOP" and "could change depending on the length of the sequence
  searched". 4.4, where the phylogeny is silent: least differences, substitutions before
  indels, transitions before transversions, indels together, 3'.

Three limits follow, and the design is built around them:

1. **The alignment is not decidable from the sequence alone.** It is defined by a
   database's rates. EMPOP's are not published, so EMPOP's output cannot be reimplemented,
   only approximated with rates from a tree.
2. **The sources disagree.** Bandelt's Table 1 writes `16183C 16189C 16191T 16193.1C`
   where SWGDAM's example 10 writes the same tract shape `16189C 16191d 16192T 16193.1CC`.
   The tree eveHap scores against decides: it has `16192T` on 35 branches and no `16191T`.
3. **The examples are outputs, not rules.** 36 points do not fix a procedure; a rule tuned
   only to pass them can be wrong everywhere else. The prototype showed it: see the guard.

## Approaches compared

**(a) Rewrite rules on the aligner's output** (`310d` to `310C 315d`, and so on). The 29
misread examples come out in 29 shapes, three of them as six to eight substitutions. A
rule for each shape is a list of the examples. Rejected.

**(b) Equality with a combination of the tree's states, as `tree_spellings` does, widened.**
It cannot spell a private variant (`309T`, `312T`, `313T` and `16191.1C` are in no tree)
nor a hotspot length the tree leaves out (`315.1C`, `16193.1C`), and it flips with the
background (examples 17, 18, 23 with and without `73G`). It stays as it is, for what it
does well: the tree's own multi-token motifs. Rejected as the fix.

**(c) Other aligner scores.** The published spelling is often a superset of the cheapest
one (`310C 315d` for `310d`; `311T 315.1C` for `310.1T`), so no affine scoring with a
mismatch penalty prefers it, whatever the numbers. Rejected.

**(d) Re-spell a window by SAM 2's event model, with rates from the tree. Recommended.**
For each of eleven windows, the sample's bases there are spelled again as the cheapest
series of events. With every planted variant below measured:

| Reading of the rule | Examples wrong (of 108) | Records wrong (of 36) |
|---|---|---|
| as designed | 0 | 0 |
| a run-length step costs 0.2, or 0.6 | 0 | 0 |
| a run-length step costs 0.8 | 15 (10, 28, 30, 31, 33) | 0 |
| a run-length step costs as any indel, or no listed runs | 54 | 7, 8 |
| the tree's substitutions not known | 48 | 4 |
| the tree's indels not known | 9 (18, 23, 25) | 3 |
| every known event costs 1.0 (no rates) | 12 (1, 2, 13, 24) | 1 |
| no convention for `16181C 16182C 16183C` | 15 (3, 6, 7, 9, 15) | 0 |
| a transversion capped as a transition | 21 | 1 |
| a transition never seen costs 1.0 | 3 (10) | 0 |

So the examples are reproduced over a threefold range of the one free number (0.2 to 0.6),
and each other part of the model is needed by some example. An earlier version with ordered
criteria and no numbers (fewest unknown indels, then fewest unknown substitutions, ...)
got 30 of 108 wrong: examples 12 and 24 need a trade between kinds that only a cost makes.

## The rule

A pure function in a new `evehap/core/length_variants.py`:
`spell(window, bases, known) -> (alleles, insertions)`.

**Windows** (rCRS; the listed runs are Huber's Table 2 hotspots with their junctions):

| Window | Runs whose length may change | Convention substitutions |
|---|---|---|
| 53-73 | T 57-60 | |
| 246-250 | | |
| 302-318 | C 303-309, C 311-315 | |
| 451-464 | T 452-455, C 461-463 | |
| 512-526 | AC 515-524 | |
| 566-577 | C 568-573 | |
| 954-967 | C 956-960 | |
| 5893-5901 | C 5895-5899 | |
| 8268-8291 | C 8272-8276, C 8281-8285, CCCCCTCTA 8272-8289 | |
| 16175-16197 | C 16190-16193 | `16181C`, `16182C`, `16183C` (Bandelt rule 2) |
| 16257-16264 | C 16259-16262 | |

291 (Huber's, example 26) reads rightly today and is left out; 3107 is not an alignment
matter (the placeholder N; R26). The last control-region window starts at 16175, not 16179
as in draft 1: a window whose first base is changed is not spelled, and Bandelt's
USA.AFR.000458 has `16179T`. A window with an unread base has its own rule, below.

**Events and costs** (in units of SAM 2's log-likelihood ratio):

- a substitution the tree writes at that position, or an insertion or deletion the tree
  writes there: `log10((1 - r) / r) / 3`, r the share of the tree's branches that write it
  (on `rsrs`: `16189C` on 110 of 5,436, 0.56; `16192T` 0.78; `16193T` 0.87; `310C` 0.93;
  `59d 60d`, on one, 1.25), never more than the cap below;
- a substitution the tree does not write: 2.0 a transition, 2.667 a transversion;
- one unit added to or taken from the 3' end of a listed run: 0.4; a convention
  substitution: 0.4;
- any other inserted or deleted base: 2.667 each.

The cheapest series is found by dynamic programming over the window (at most 24 by about
40 cells). Ties: fewest events, then indels 3'. The tree's counts are made once a
classifier, as the clusters are; the prototype's table takes 0.3 s, and it can be filled
in the pass that already builds the clusters.

**The guard: least differences.** Run without one, the model rewrites readings that are
already the plainest: `456T 460C` to `455.1T 460C 463d` (NA18613), `309T` to `309d 310.1T`,
`568T` to `568d 569T 573.1C`. Each trades a substitution for a pair of cheap length
changes. No source asks for these, and EMPOP's rates, far denser than a tree's, may well
not make them. So the model's spelling replaces the reader's only if all of these hold:

1. **`16189C` is not dropped.** If the reader's spelling has `16189C`, the new one has it.
   Bandelt's rule 2 scores the tract with it always. Draft 1 had no such check and dropped
   it from 121 real records on mitoLeaf's tree, moving 3 calls wrongly (the challenge).
2. **`310C` goes only to `310C` or back to the reference T.** Not "never dropped": the
   reader invents `310C` in `309.1CT 310C`, which is A39 itself, and a rule that kept it
   would fail 9 of the 108 examples and A39's own record. What is refused is `310C` turned
   into a deleted 310 or another base.
3. **Least differences**, by steps: the reader's spelling has an indel that is neither
   whole units of a listed run nor an indel the tree writes (a spelling no source
   publishes); or the new one has fewer steps; or as many, in one of the two C tracts of
   Bandelt's rule 2 (302-318 and the 16189 window), where the rule fixes the T and scores
   length at `309`, `315` and `16193`.

**A step** is a substitution, an indel, or *each unit* of a length change of a listed run:
nine inserted C are nine steps. Draft 1 counted a run of units as one event, so `8277C
8279C 8280C` (three steps) became `8276.1CCCCCCCCC 8281-8289d` (two events) on EF660935.1
and lost HV1a2. Counting units is **eveHap's choice for this guard, not Huber's**: Huber
counts a length change as one difference (section 3) and makes its *cost* grow with each
unit (2.4).

**No "no more steps than the reader's" rule.** The review proposed one; 69 of the 108
examples fail under it, `310C 315d` for `310d` being two steps for one. So where the
reader wrote an unpublished indel the model's spelling is taken whatever its length, and
one inserted base can become three tokens: `16188.1C` becomes `16189C 16190T 16193.1C`,
which is SWGDAM's example 14 to the letter, and `454.1A` becomes `452.1TT 453A 455d`,
which no source asks for. The second kind is listed as a known limit; on real data 43
records go from one inserted base to three tokens and 33 of them are example 14.

**Named conventions do not beat the tree's rates.** The review proposed that too. `310.1T`
is J2a1a1a's own mutation on `rsrs`; forcing Huber's `311T 315.1C` there moves KF162800.1
from J2a1a1a, right by mitoLeaf, to J2a1a1 (the challenge). So the listing depends on the
tree in use, and `docs/notation.md` says so.

**A limit on inserted length.** A window that is longer than the rCRS by more than a set
number of bases is left as the reader wrote it: the model broke one 80-base insertion at
72 into scattered pieces (76 records with an insertion of four bases or more were so
broken, the challenge). The number is 18, the trees' own longest insertion in a window
(`8289.1`, two units of nine), which keeps example 31 (eight bases).

**Placed 3'.** A deletion the model writes is moved 3' as the reader's are: `310C 315d
316d 317d` came out `314d 315d 316d` (Bandelt's USA.HIS.000204), the model having made
it of two units and one base.

The examples do not test the guard. Its tests are real readings, each held or moved as
above: the three of the first paragraph, EF660935.1's, CHN.ASN.000303's tract (`16182C
16183T 16188T 16189C`, right today, kept), `309T 310C` (moved to `309d 315.1C`).

**Where the tree's own spelling decides.** `read_in_tree_notation` runs after, unchanged,
so where the window's bases are exactly a combination of tree states the tree's spelling
wins (C1f's `247A 249d`, M39's motif). The rates make the spelling depend on the tree in
use: `rsrs` writes `310.1T` on one branch, `rcrs` does not. On the 2,534 records the same
windows were re-spelled the same way on `rcrs`, `rsrs`, `rcrs17` and mitoLeaf; they differed
only in which windows the guard left.

**Where it runs.** At classify time, beside `read_in_tree_notation`, on the profile: the
reader has no tree. Both FASTA engines then stay in step without being touched, and
`tests/test_fasta_engines.py` keeps proving it. Wired **for a profile read from a FASTA
only** in this task. The function is blind to the format, and the prototype, which ran it
on every profile, turned 4 of the 6 gap 7 failures green (`513d 514d` and `310.1T` as HSD
lines): turning it on for HSD is B25's one line, after the owner's ruling R-306 (warn only
in 2.0.0).

**What it does not do.**

- It is blind to the lineage. NA19654 has five T at 55-60 where B2*1 has `TTATT` (`55.1T
  59d 60d`); the nearest reading in B2*1's terms is `55.1T 56T 59d 60d`, the model writes
  `56T 60d`. SAM 2 aligns to the nearest neighbours in its database; that is a larger
  design and not proposed.
- A window with an unread base (N, an ambiguity code) is A38's case, JQ044839.1
  (`CCCCCCCNC`), and not one record: 523 windows of a 2,522-record sample were skipped for
  it, fragments included (the review). It is built, as its own step: a window that is read
  but for one or two bases is spelled once for each base they may be (4 or 16 readings);
  a position whose state is the same in every reading gets that state, any other position
  is left unread, and if the readings disagree about an insertion the window is left as
  the reader wrote it. So an uninterrupted tract carries `16189C` and claims nothing of the
  bases the N may sit on. A window with more unread bases, or not covered, is left alone.
- `H5'36` with `455.1T` is the right bases today; what differs is the name, `456.1T`
  beside `456T`, because an insertion is stored at its 3'-most anchor and the tree itself
  writes R8b2 as `456T 456.1T`. Huber 3.1 names it at the rCRS junction, `455.1T 456T`.
  That is a change to what `extra_mutations` prints for every format (B23 gap 10's ground)
  and no mutation is lost, so it is its own step, last.

## What moves on real data

**The 2,534 phase 3 records carry no insertion** (longest 16,569 bases; the file's own
README says so), so they cannot show what this change does, and draft 1's "20 rows, 1 to
2 calls" is not its size. They stay as the check on sequences without insertions. Base
(`eeda120`) against the build, by the CLI, row by row on every field but provenance: 20,
18, 18 and 20 rows differ on `rcrs`, `rsrs`, `rcrs17` and mitoLeaf, and 2, 3, 3 and 1
calls move: NA19654 from B2 to B2*1, and to B2z on mitoLeaf, which is where mitoLeaf's
own list has it; HG04209 from M39'70 to M39c on the three PhyloTree trees (`56d 57d 58d`
is read `56T 58d 59d 60d`, M39c's `59d 60d`, and five more of M39c's mutations are then
found); HG03787 and HG03963 from M39'70 to M39b on `rsrs` and `rcrs17`.

**The size is the 73,165 public complete sequences**, each read once and classified by
the build with the step off and on (razorback; checked against the CLI at `eeda120` and
at the build on one shard), each moved call judged against mitoLeaf's published haplogroup
for the accession (71,050 have one), "better" meaning nearer it in mitoLeaf's tree.
mitoLeaf is a strong referee, not a neutral one: it follows the same notation family
(SAM 2). Every moved call is in `validation/results/a39/moved_calls.tsv`.

| 73,165 records, the build | `rcrs` | `rsrs` | `rcrs17` | mitoLeaf |
|---|---|---|---|---|
| Records re-spelled | 26,224 (36%) | 26,222 | 26,222 | 26,149 |
| Calls moved | 185 | 176 | 130 | 155 |
| Better | 128 | 101 | 81 | 111 |
| Same distance | 2 | 0 | 0 | 3 |
| Worse: near-reference back-off (below) | 27 | 33 | 26 | 27 |
| Worse or disputed: `16188.1C` read as SWGDAM example 14 | 8 | 0 | 8 | 7 |
| Worse: the published spelling exposes a scorer tie or back-off | 1 | 4 | 1 | 1 |
| Not judged | 19 | 38 | 14 | 6 |
| Records that lose `16189C` | 0 | 0 | 0 | 0 |

- **Fewer calls move than the challenge measured** (214 on `rcrs`) because the base
  moved, not the rule: the challenge ran before the rebase, 870 of its base calls differ
  from `eeda120`'s (the depth rule), and 29 of its moves are calls `eeda120` already
  gets. 176 moves are common to both.
- **About a third of complete sequences list differently**, and scores mostly rise
  (20,023 up, 1,963 down on `rcrs`): for 21,049 of the 26,224 the only change is
  `309.1CT 310C` (or with more C) to `309.1C 315.1C`, two hotspots.
- **The 27 near-reference losses are an older fault that this uncovers.** They go from
  H2a2a1 or H2a2a to R, N, L3 and the like at scores of 0.5 to 0.65. For 26 of the 27 the
  same sequence with 302-318 set to the reference got that call before (the challenge):
  the misread `310C` was hiding it. Of the 2,182 sequences mitoLeaf calls H2a2a1, 634
  already got another call on `rcrs`. It is `TASKS.md` A45, not fixed here, and named in
  the notes. On `rsrs` 8 more, and 4 from H to H1+16311T!, are among the not judged.
- **The 8 disputed** are `16188.1C` records that move to a "+16189" node against mitoLeaf.
  SWGDAM's example 14 requires the spelling, so they are listed, not blocked (9 on `rsrs`,
  among the not judged).
- **EU482386.1 does not move in the build.** The challenge's prototype took it from
  D4e4a1 to D4e4a. The build reads `309.1CCCTC 310C` as `309.1CCC 315.1CC` too (the tract
  is 10 C, T, 7 C: the sequence has no `310C`), and the call stays D4e4a1, 0.995 to 0.984
  with `310C` missing. Nothing to fix in the guard.
- **A fourth group, outside those the challenge named** (decided by the lead,
  2027-01-02), in the table under this list.
- **Not judged** (19 on `rcrs`): 10 have a mitoLeaf haplogroup the `rcrs` tree names
  otherwise (L0a1a2a against L0a1a2*1), 9 are not in mitoLeaf's list; each is in the
  file. EF657336.1, not in the list, loses its `8277C` to `8276.1CC 8279C 8279.1C`:
  L1c1b1 to L1c1b on `rsrs` and `rcrs17`, deeper on the other two.
- **Insertions in pieces.** No record with more than 18 bases inserted in a window is
  touched. Under the limit, 50 records have an insertion of four or more bases that comes
  out as at least two more insertion tokens (`8280.1GCAC 8284A` as `8280.1G 8281.1A
  8285.1AC`, `309.1CCCTCCCCTC` in six pieces); none of their calls moves.
  For two of the 50 the score falls: MZ459839.1 and MZ460087.1 (`16195.1CCCCCC` as
  `16191.1CCA 16192T 16193.1CCC 16194C 16195C`) go from 1.000 high to 0.500 low on every
  tree, H2a2a1 either way; the first notes' "none of their calls moves" left that out
  (the review of the build). A known issue, `TASKS.md` A45. One inserted
  base becomes three tokens in 32 records, 23 of them example 14's, 8 `16182.1C` as
  `16183C 16184A 16193.1C`, and `961.1T` as `958.1CC 959T 960d` (OP718245.1, M2a3 either
  way).
- **An unread base** (A38): 89 records on `rcrs` have a window with one or two `N` that
  is read anew, 39 of them `514d 515d` with 514 unread, now `523d 524d`.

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

## FASTA and HSD agree

A published HSD line is already in the target spelling, so a window of it is "already as
spelled" and is not touched: agreement needs only the FASTA side to change. The build
measured it on `rcrs` and `rsrs`, each complete record against an HSD line of what the
step writes for it: the 2,533 complete phase 3 records, 0 rows differ but 51 in the order
of `extra_mutations`; 2,289 complete GenBank records (`sample3000.fasta`), 0 calls differ
and no list differs in content, 96 rows list `extra_mutations` in another order, and 17
of the HSD rows (15 on `rsrs`) carry `HSD_UNALIGNED_INDEL` (below).

The test is `tests/test_empop_notation_examples.py::test_the_sequence_and_the_line_get_one_call`,
11 of whose cases fail today, and on real data the 2,534 records as FASTA against the same
samples' HSD file.

This does **not** cover an HSD file written by an aligner, which has the reader's
spelling and not the published one: `kg2534.hsd` against its FASTA goes from 0 rows
differing to 20 on `rcrs` (2 calls) and 18 on `rsrs` (3 calls), because the FASTA side is
now re-spelled and the HSD side is not until B25. `HSD_UNALIGNED_INDEL` is what tells the
user so meanwhile. It also fires on a line in the published spelling: the 17 above are 12
C at 303-315 written `310C 315d` (SWGDAM's example 27), told that "the tree writes the
same bases as 309d". That is the warning's to settle, in B25.

## The warning and the guidance sentence

`HSD_UNALIGNED_INDEL` (branch `hsd-unaligned-warning`, `evehap/core/unaligned.py` there)
says of an HSD line that the tree writes the same bases another way and that eveHap does
not re-align it. It is found by equality with the tree's motifs and is for HSD only. This
design does not change it, and needs nothing from it. They meet twice:

- **G5**, the sentence B23 deferred here ("a moved indel"): for a FASTA, none. Aligning a
  sequence is the reader's work, not a notation the user chose, and a line on stderr for 20
  records in 2,534 teaches nobody anything. What the reader does goes in `docs/notation.md`
  instead. G5 stays the HSD sentence of that branch.
- **B25**: when this function is turned on for HSD, a line it re-spells no longer needs
  the warning, and G5's "eveHap does not re-align" becomes false for it. B25 should then
  give the warning only where this function leaves the line and the tree still writes it
  otherwise. HG01842 as an HSD line is the case to hold: warned today, re-spelled then.

## Speed

Python, in `evehap/core`, not Rust: the search runs once for each distinct (window, bases,
reader's spelling) and is kept, and a run of 2,534 records has 4,490 windows that differ
from the rCRS, most of them the same few (`315.1C`, `16183C 16189C`, `523d 524d`). A window
is read out of the profile only if the profile differs from the rCRS inside it: R20 keeps
nothing on the profile that says so (draft 1 was wrong there; the review), but the
positions of a window are compared by identity with the reference's shared observations.
The tree's rates are made once a classifier, from the scorer's expected states; a node's
indels are worked out only on the branches where an indel state changes (0.27 s to 0.11 s
on `rcrs`, the rates equal).

**Measured** (2027-01-02). The step's own CPU time, timed inside a run that reads and
classifies the 2,534 records on `rcrs`, on razorback: 0.87, 0.99 and 1.23 s of 60 to 62 s
(1.4 to 2.0%), of which 0.46 to 0.81 s is the first call. Most of the first call is the
scorer's first-use setup, which the first record pays with or without the step: on a
laptop the first classification takes 0.57 to 0.60 s without the step and 0.59 to 0.63 s
with it, and a one-record CLI run 0.94 s at `eeda120` and at the build (median of five
pairs). On mitoLeaf 1.9 s of 94 s; on 3,000 GenBank records, which have insertions, 2.8 s
of 108 s (2.6%, under a millisecond a record).

**End to end**, timed by the lead on the VM by the speed gate's method (`kg2534.fasta`,
`rcrs`, 1 worker, one core, 5 interleaved pairs, load 1.4 to 2.0): base `eeda120` median
52.59 s, head `7620cdf` 53.42 s (+0.83 s, +1.6%), peak 171 and 173 MB. Haplogrep 3's
recorded 73.95 s was not timed again that day. (On razorback, shared with other runs,
the same command took 78 to 137 s, base and build alike: no figure from there.) The target of draft 2, under 0.3 s on the 2,534, is not met: the
step itself is about 0.4 s there beside its first call.

## Tests and steps

Each step: the failing test first, seen failing for its reason; then the row comparison.

1. **`spell`, the windows, the guard, the length limit**, a pure function. New tests: the
   36 examples as bases in and tokens out, on three backgrounds; the guard's real readings;
   the three acceptance sets below. Nothing is wired; 0 calls differ.
2. **A window with an unread base** (A38), in the same function.
3. **Wired for a FASTA profile.** 97 of the 99 go green and their markers go. The moved
   calls on the 73,165, the 2,534 on four trees and the golden set; FASTA against HSD; both
   scorers; one worker against four; the speed. CHANGELOG under `### Results change`.

The last 2 of the 99 (`455.1T` named at the rCRS junction) stay expected failures with
B25, as do the 6 of gap 7: they change what is printed for every format and lose nothing.

**Three acceptance sets, as tests, each miss named with its reason:**

| Set | Source | Pass mark | Known misses |
|---|---|---|---|
| Huber 3.1's realignments, 17 | the paper | 14 on `rcrs`, 10 on `rsrs`; built: 15 and 11 | `56.1A` and `56.1A 57G` (no branch has `57A`); `456T 456.1T` (the name, B25); on `rsrs` four more where that tree's own states win (`310.1T`, J2a1a1a's) |
| Bandelt 2008 Table 1, all 46 profiles (the first build tested 30 and called them the whole table; pass marks then 27, 27 and 26 of 30) | the paper | 90%; none right today may break; built: 44 on `rcrs`, 45 on `rsrs` and `rcrs17`, 42 on mitoLeaf (USA.AFR.000213 and USA.AFR.000537 too, `16183C 16187.1T 16189C`, by that tree's rates) | USA.AFR.000831 (contradicts SWGDAM example 10); USA.CAU000445 on `rcrs` and mitoLeaf (`310.1T 315.1C` read `311T 315.1CC`, Huber 2018's realignment) |
| `evehap/data/phylotree/rules.csv`, the 42 base-preserving rules inside the windows | Haplogrep's alignment rules | 41 on `rcrs`; built: 41 | `56.1TT 63d 64d`, read `60.1TT 64d 65d` |

And on the 73,165: 0 records lose `16189C`.

**The pass mark on moved calls, as decided** (lead, 2027-01-02). Every moved call on the
73,165, on each of the four trees, is in `validation/results/a39/moved_calls.tsv` beside
mitoLeaf's haplogroup, and every worse or unjudged move carries its group there. No worse
call may lie outside four named groups: the near-reference back-off; `16188.1C` read as
SWGDAM's example 14; the H to H1+16311T! back-off on `rsrs`; and "the published spelling
exposes a scorer tie or back-off", which holds JX128061.1 (defended: Haplogrep 3 and the
base's own HSD line have the new call) and the three `rsrs`-only losses MT554219.1,
OL505327.1 and PX366965.1 (not defended; named as losses in the changelog, the a39 README
and `TASKS.md` A45). The guard stays unbent. The owner ruled on the three (R-336,
2027-01-02, board topic evehap-fasta-alignment; to the lead's question, her words: "Go
with your recommendations."): they are accepted as named losses in the changelog, the
cause being the `rsrs` scorer (A45). As built:

| Moved calls | `rcrs` | `rsrs` | `rcrs17` | mitoLeaf |
|---|---|---|---|---|
| All | 185 | 176 | 130 | 155 |
| Better | 128 | 101 | 81 | 111 |
| Same distance | 2 | 0 | 0 | 3 |
| Near-reference back-off | 27 | 41 (33 judged, 8 by name) | 26 | 27 |
| H to H1+16311T! | 0 | 4 | 0 | 0 |
| `16188.1C` as example 14 | 8 | 9 (by name) | 8 | 7 |
| The published spelling exposes a scorer tie or back-off ("other worse") | 1 | 4 | 1 | 1 |
| Not in mitoLeaf's list | 9 | 7 | 7 | 6 |
| Named otherwise by the tree, mitoLeaf's own haplogroup or nearer it | 10 | 10 | 7 | 0 |

**Discriminating tests on the real tree**, each reading with its own result:

| Reading | Case | Right | This reading gives |
|---|---|---|---|
| a length step is any indel | H with `308d 309d 315.1C` | as published | `308T 310C` (seen) |
| the tree's substitutions not known | X2b+226+16192 with `16191.1C` | `16191.1C 16192T` | `16193.1C 16193T` (seen) |
| the tree's indels not known | H with `459d` | `459d` | `455d 456T` (seen) |
| no rates, every known event 1.0 | the same X2b record; examples 1, 2, 13, 24 | as published | `16193.1C 16193T` (seen) |
| no A-tract convention | examples 3, 6, 7, 9, 15 | as published | another spelling (seen to fail) |
| a transversion as cheap as a transition | examples 8, 14, 24, 28, 30, 31, 33 | as published | another spelling (seen to fail) |
| no guard | NA18613's tract (`456T 460C`) | kept | `455.1T 460C 463d` (seen) |
| units counted as one event | EF660935.1's `8277C 8279C 8280C` | kept | `8276.1CCCCCCCCC 8281-8289d` (seen, review) |
| `16189C` may be dropped | CHN.ASN.000303's tract | kept | `16182C 16183d 16184T 16193.1C` (seen, review) |
| `310C` may become anything | a reading with `310C` the model deletes | kept | `310d` kin |
| `310C` may never change | A39's `309.1CT 310C` | `309.1C 315.1C` | kept (9 examples fail, challenge) |
| rule 2 not special | example 12; `309T 310C` | `309d 315.1C` | kept (example 12 seen to fail) |
| no length limit | an 80-base insertion at 72 | kept whole | scattered pieces (seen, review) |
| deletions not moved 3' | USA.HIS.000204 | `315d 316d 317d` | `314d 315d 316d` (seen) |
| window from 16179 | USA.AFR.000458 | as published | left as read (seen) |
| an unread base stops the window | a tract `CCCCCCCNC` | `16189C` | `16189d` (today) |
| an unread base read as the cheapest base | the same | 16191-16193 unread | `16193d` claimed |
| wired for every format | HSD line `513d 514d` | unchanged row (until B25) | re-spelled (seen) |
| the reference engine not covered | `EVEHAP_FASTA=reference` on example 27 | as fast | `310d` |

**Planted faults** for `tests/planted_faults.json` (run by `scripts/planted_faults.py`):
each row of the table as one edit. Of the review's six, four are planted as named (units
as one event; the `16189C` and `310C` checks removed; insertions 5'; no length limit). Two
are not rules of this design after the challenge, so their opposite is planted: "clause 1
accepting any spelling" is the design, and the plant is clause 1 removed; "a tree rate
overriding a named convention" is the design, and the plant is the rates removed.

## What the review changed

1. The guard: steps count each repeat unit (eveHap's choice); `16189C` is never dropped;
   `310C` goes only to `310C` or the reference T.
2. Not added: "never drop `310C`", "no more steps than the reader's", "conventions beat
   rates", each with the evidence against it above.
3. A limit on inserted length.
4. The last control-region window starts at 16175; deletions are moved 3'.
5. Huber 3.1, Bandelt Table 1 and `rules.csv` as tests, each miss named.
6. The real-data section is the 73,165; the 2,534 are the check without insertions.
7. Owner question 1 of draft 1 is answered: NA19654 is B2z in mitoLeaf's list.
8. `docs/notation.md` and the 2.0.0 notes say that about 36% of complete sequences list
   differently, that the listing depends on the tree, and which calls get worse.
9. The planted faults above.
10. A task of its own for the near-reference back-off.

Also decided by the lead after the review: FASTA only, HSD at B25; the unread-base step is
in; the `455.1T` name stays with B25. No question is left for the owner in this design.

## What the review of the build changed

The build (`7620cdf`) was reviewed and the review challenged (2027-01-02). As built after
them:

1. **The record's own bases are kept.** The model spells a window's bases and may put an
   insertion at the position before the window; the reader may have one of the record's
   there, and the model's was written over it (the rCRS with `301.1G 303.1A` came out
   `301.1C 309d`, H2a2a1 1.000 high to R 0.515 low). `_decided` now takes a spelling only
   if `local_sequence` of it over the window is the window's bases, whatever the guard
   says; else the reader's stands. This is the challenge's fix. The review's (refuse a new
   spelling with an insertion before the window) refuses a subset of it. Measured by the
   challenge: 0.0036 ms against 1.19 ms to spell one reading, once for each distinct
   reading. Planted fault V24; `tests/test_length_variant_bases.py` rebuilds each profile
   into a sequence with no eveHap code.
2. **Bandelt's Table 1 is tested whole**, 46 profiles, not 30 (the table above).
3. **Disclosed:** the quality and warning changes of records whose call stays
   (`CHANGELOG.md`; `validation/results/a39/README.md`).
4. **Not done, known issues:** a long insertion cut into pieces, with the two records
   whose score falls (`TASKS.md` A45: the review's rule to keep an insertion of four or
   more bases whole is a constant tuned to two records whose call is right);
   `HSD_UNALIGNED_INDEL` on an HSD line already in the published spelling (B25).
5. **Every acceptance figure has its tree.** "108 of 108" for SWGDAM's examples and "15 of
   17" for Huber's were `rcrs` figures given with no tree (the challenge):

   | As published | `rcrs` | `rsrs` | `rcrs17` | mitoLeaf |
   |---|---|---|---|---|
   | SWGDAM's 36 examples on three backgrounds, of 108 | 108 | 105 | 105 | 102 |
   | Huber 2018 section 3.1, of 17 | 15 | 11 | 11 | 14 |
   | Bandelt 2008's Table 1, of 46, an unread base aside | 44 | 45 | 45 | 42 |
   | Haplogrep's `rules.csv`, of 42 | 41 | 41 | 41 | 41 |

   SWGDAM's misses: example 32 on `rsrs` and `rcrs17` (`310.1T 315.1C` for `311T
   315.1CC`); examples 9 and 15 on mitoLeaf (`16183C 16187.1T 16189C`; `16183d 16189C
   16194C 16195C`). The `rules.csv` figures off `rcrs` are the challenge's; the rest were run here.
6. **Follow-up:** the guard's `310C` clause (planted fault V4) decides no real record;
   seven C, G, six C reaches it (`309.1G 310C`, and `310G 315.1C` without it), and no
   source publishes that sequence (`TASKS.md` A39).
