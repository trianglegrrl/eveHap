# A FASTA record read as the published alignment in the length-variant regions: design

Draft 1, 2027-01-02 UTC, for review; nothing is built. For `TASKS.md` A38, A39 and B23's
gap 6 (99 expected failures), written on `fasta-alignment` at 2937688 (`empop-notation`).

The numbers were measured on a laptop with a prototype kept in scratch
(`/tmp/fasta-alignment/scratch/respell.py`, about 330 lines, patched into the classifier by
`run_cli.py`). It is evidence for this note, not the implementation, and is not committed.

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
| 16179-16197 | C 16190-16193 | `16181C`, `16182C`, `16183C` (Bandelt rule 2) |
| 16257-16264 | C 16259-16262 | |

291 (Huber's, example 26) reads rightly today and is left out; 3107 is not an alignment
matter (the placeholder N; R26). A window is only spelled when every base of it is read.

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

**The guard: least differences.** Run without one, the model also rewrote readings that
were already the plainest, on the 2,534 records: `456T 460C` to `455.1T 460C 463d`
(NA18613), `454C 455C 460C` to `454d 455d 460C 463.1CC` (HG01079), `310C 316C` to `310C
315.1C 316d` (NA21113), and on other trees `309T` to `309d 310.1T`, `568T` to `568d 569T
573.1C`, `16187A` to `16183d 16188A`. Each trades a substitution for a pair of cheap length
changes. No source asks for these and EMPOP's own rates, far denser than a tree's, may well
not make them. So the model's spelling replaces the reader's only if:

1. the reader's has an indel that is neither whole units of a listed run nor an indel the
   tree writes (a spelling no source publishes), or
2. it has fewer events, or
3. it has as many, in one of the two C tracts of Bandelt's rule 2 (302-318, 16179-16197),
   where the rule fixes the T and scores length at `309`, `315` and `16193` (`309T 310C`
   becomes `309d 315.1C`; example 12).

Otherwise the reader's spelling stands. This is SWGDAM 4.4's order: least differences,
unless a named convention says otherwise. The guard changes none of the 108 examples and
leaves 3 or 4 windows alone on each tree. **The examples do not test it**: its tests are
the six readings above, as sequences, each held to the spelling of least differences.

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
- A window with an unread base (N, an ambiguity code) is left as the reader wrote it. That
  is A38's record, JQ044839.1 (`CCCCCCCNC`). Proposed as its own step and not prototyped:
  spell the window once for each base the N may be (at most two unread bases, 16 readings)
  and keep the tokens all readings share, so that an uninterrupted tract carries `16189C`.
- `H5'36` with `455.1T` is the right bases today; what differs is the name, `456.1T`
  beside `456T`, because an insertion is stored at its 3'-most anchor and the tree itself
  writes R8b2 as `456T 456.1T`. Huber 3.1 names it at the rCRS junction, `455.1T 456T`.
  That is a change to what `extra_mutations` prints for every format (B23 gap 10's ground)
  and no mutation is lost, so it is its own step, last.

## What moves on the 2,534 records

Base against the prototype with the guard, by the CLI, row by row on every field but
provenance (`/tmp/fasta-alignment/runs/`):

| Tree | Rows | Rows that differ | Calls that move | Score up / down | Quality |
|---|---|---|---|---|---|
| `rcrs` | 2,534 | 20 | 1 | 5 / 15 | 1 medium to high |
| `rsrs` | 2,534 | 18 | 2 | 5 / 13 | 1 high to medium |
| `rcrs17` | 2,534 | 18 | 2 | 4 / 14 | 1 high to medium |
| mitoLeaf | 2,534 | 20 | 1 | 5 / 9 | none |

Every call that moves, with Haplogrep 3's stored call
(`validation/results/1kg-phase3/haplogrep3.fasta.rcrs.txt`, `haplogrep3.fasta.rsrs.txt`;
none is stored for the other two trees):

| Tree | Sample | Before | After | Haplogrep 3 | Verdict |
|---|---|---|---|---|---|
| `rcrs` | NA19654 | B2, 0.923 | B2*1, 0.914 | B2 | toss-up, deeper |
| mitoLeaf | NA19654 | B2, 0.923 | B2z, 0.914 | | toss-up, deeper |
| `rsrs` | HG03787 | M39'70, 0.882 | M39b, 0.871 | M39'70 | better |
| `rsrs` | HG03963 | M39'70, 0.874 | M39b, 0.863 | M39'70 | better |
| `rcrs17` | HG03787 | M39'70, 0.900 | M39b, 0.890 | | better |
| `rcrs17` | HG03963 | M39'70, 0.894 | M39b, 0.883 | | better |

- **NA19654** (`56d` read as `56T 60d`): B2*1's `60d` is now found, with its `143A`, `152C`
  and `9221T`, which the sample carried before as unexplained extras; `55.1T` and `59d` are
  missing and `56T` is extra. Three substitutions support the deeper call and the 50-60
  pattern is carried in part under any spelling. Not obviously wrong, not proven right.
- **HG03787, HG03963** (`56d 57d` beside `58d` read as `56T 58d 59d 60d`): M39's `59d 60d`
  is found, and `153G`, `485C`, `1811G`, `15938T` stop being extras. The call now agrees
  with eveHap's and Haplogrep 3's call for the same records on `rcrs` (M39b*) and with
  mitoLeaf's (M39b3). Haplogrep 3 on `rsrs` stays at M39'70.

Rows that change without the call moving: the seven `309T 310C` records lose about 0.005
(two gain `HOTSPOT_VARIANT`: `315.1C` is a hotspot, `309d` is not); HG00513, the three
`5894d` records, NA11894 and the M39 records gain a found mutation of their own haplogroup
(`8277C`, `5894C`, `16189C`, `59d 60d`); HG01842 (`513d 514d` to `513A 523d 524d`) loses
0.009, since `513A` is not F1a1a's; HG04209 (M39'70) gains `BACKED_OFF` on three trees;
HG03838 goes from medium to high on `rcrs`. The row that looks worse: NA19654 on `rsrs`
and `rcrs17`, where no node has B2*1's pattern, stays B2 and loses 0.04 (0.933 high to
0.892 medium on `rsrs`), `56T 60d` being two private events where `56d` was one. The build
lists every row, by tree.

Haplogrep 3.3.2's own FASTA reader could not be run on the laptop to read these records
again (its bwa library is x86-64 only); the stored calls are from the validation run.

## FASTA and HSD agree

A published HSD line is already in the target spelling, so a window of it is "already as
spelled" and is not touched: agreement needs only the FASTA side to change. The test is
`tests/test_empop_notation_examples.py::test_the_sequence_and_the_line_get_one_call`, 11 of
whose cases fail today and pass in the prototype, widened from the call to the whole row
but provenance and the input's name. On real data: the 2,534 records as FASTA against the
same samples' HSD file, rows compared before and after, with the count that differ.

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

Python, in `evehap/core`, not Rust: the search runs once for each distinct (window, bases)
and is kept, and a run of 2,534 records has 4,490 windows that differ from the rCRS, most
of them the same few (`315.1C`, `16183C 16189C`, `523d 524d`). The prototype costs 0.94 s
of 28.11 s user time on `rcrs` (3 percent; 1.03 s, 0.84 s and 0.92 s on the other trees;
one run each, two at a time, on a laptop in use, so a rough figure), by its shape nearly
all of it reading each window out of the profile for all eleven windows of every
record. The build reads a window only if the profile differs from the rCRS inside it, which
the differs-only profile (R20) knows without a scan. Target: under 0.3 s on the 2,534, so
that the 51.7 s against Haplogrep 3's 73.95 s does not move by 1 percent; measured as that
run is, one core, seven runs in turn, base against branch, median user time, on the VM.

## Tests and steps

Each step: the failing test first, seen failing for its reason; then the row comparison.

1. **`spell` and the windows**, a pure function. New `tests/test_core/test_length_variants.py`:
   the 36 examples as bases in and tokens out (the published alignment is the independent
   source), each window's empty case, and the tree's counts against a hand count of five
   states. Nothing is wired; 0 calls differ.
2. **The guard.** The six readings above, each held; `309T 310C` (rule 2, hand-worked) and
   example 12 moved. These discriminate where the examples cannot.
3. **Wired for FASTA.** 97 of the 99 go green (68, 11, and 18 of the 20 records) and their
   markers go. Row comparison on four trees; the moved calls listed as above; the FASTA and
   HSD rows compared. CHANGELOG under `### Results change` with the counts.
4. **A window with an unread base** (A38): JQ044839.1's tract, expected from mitoLeaf's own
   placement; its own row comparison on the AADR and GenBank sets, which have such records.
5. **The name of an insertion beside a substitution** (`455.1T 456T`): the last 2 of the 99.

The 6 of gap 7 stay expected failures, naming B25.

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
| rule 2 not special | example 12; `309T 310C` | `309d 315.1C` | kept (example 12 seen to fail) |
| indels 5' | M30a with `523d 524d` | M30a | to be seen failing in the build |
| wired for every format | HSD line `513d 514d` | unchanged row (until B25) | re-spelled (seen) |
| the reference engine not covered | `EVEHAP_FASTA=reference` on example 27 | as fast | to be seen failing in the build |

"Seen" is the prototype with that reading planted (`/tmp/fasta-alignment/scratch/faults.py`).

**Planted faults** for `tests/planted_faults.json` (run by `scripts/planted_faults.py`):
each row of the table above as one edit (the unit cost set to the indel cap; the tree's
substitution counts emptied; its indel counts emptied; the rate replaced by 1.0; the
convention set emptied; the transversion cap set to 2.0; the guard returning true; the
rule 2 windows emptied; the traceback preferring 5'; the FASTA condition dropped), and two
more: a window one base narrower at its 3' end (8268-8290), and the step run after
`read_in_tree_notation` rather than before.

## For the owner

1. **May the two deeper calls stand?** NA19654 goes from B2 to B2*1 (B2z on mitoLeaf) on a
   partly carried indel pattern and three carried substitutions, where Haplogrep 3 says B2.
   Recommended: yes. It is the owner's rule (deeper unless very obviously wrong), and the
   row shows `55.1T 59d` as missing.
2. **Rates from the tree in use, so a spelling may differ between trees?** Recommended:
   yes, as scoring already differs by tree; the alternative, one fixed table from PhyloTree
   17, keeps spellings the same on every tree but scores mitoLeaf's records by another
   tree's counts.
3. **FASTA only now, HSD at B25?** Recommended: yes, as R-306 ruled for HSD. The cost is
   that a FASTA and a non-phylogenetic HSD line of one sample differ until B25, and the HSD
   row says so by its warning.
4. **Steps 4 and 5 (A38's N, the `455.1T` name) in 2.0.0 or after?** Recommended: step 4 in,
   since A38 is a wrong call; step 5 after, with B25, since it changes printed names on
   every format and loses nothing today.
