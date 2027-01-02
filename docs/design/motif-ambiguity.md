# A43: an ambiguous symbol in a mitoLeaf motif is "either state"

2027-01-02. TASKS.md A43 (owner, 2026-12-30, R-162). Written before the code. The owner
ruled for it the same day (R-318, "Dür 2022's rule"): the state a symbol contains that is
not the reference's supports the node, the reference base it also contains is no answer, a
state outside it does not count for the node, and the derived weights table is unchanged.

## The fault

mitoLEAF writes its motifs in EMPOP's notation. A symbol that names more than one state
(`16093Y`, `16114R`, lower-case `965c`) replaces the motif's state at the position, and a
sample with any state the symbol contains costs nothing there: "for an ambiguous symbol in
the haplogroup motif the LLR is chosen as the minimal LLR of all unique symbols contained
in the motif symbol" (Dür et al. 2022, section 3.2, doi:10.1016/j.csbj.2022.06.053); the
symbols stand for PhyloTree's optional mutations, "16092Y for the optional transition
16092C" (Dür et al. 2021, section 3.2, doi:10.3390/ijms22115747); a lower-case letter
also contains the gap (Dür 2022, section 2.1; Huber et al. 2025, p. 4,
doi:10.1093/nargab/lqaf079).

eveHap read such a poly as nothing: the state set earlier on the path stayed in force and
neither state was credited.

The pinned tree (6,409 nodes, 18,114 polys) has 469 such polys on 393 nodes:

| Form | Polys | Read until now | Read from now |
|---|---|---|---|
| Upper-case two- or three-base code (Y 265, R 171, M 11, W 5, K 4, V 1) | 457 | unscored | either state |
| Lower-case base at a position (`965c`, `16193c`, `16195t`) | 3 | unscored | either state: the base or a deletion |
| Lower-case inserted base (`315.1c` at the top node, `315.2c`, `573.1c`, `960.1c`, `5899.1c`, `60.1t`, `745.1t`, `3167.1t`, `2232.1a`) | 9 | unscored | unscored, as before (below) |

Of the 457, the reference base is one of the symbol's states in 454 (one other state in
453, two in `V`), and is not in 3, each after a firm state on the path (`16266R` after
`16266G`, `16114R` after `16114A`, `16286R` after `16286G`; the rCRS has C at all three).
84 of the 469 follow an earlier event at the position on the path.

One node where the old reading lost information: `H10+(16093)`, whose whole branch is
`16093Y`, with three children. No sample could be called it; a sample of H10 with 16093C
was `H10`, with `16093C` listed as private.

## The rule

A node whose replayed path ends in an ambiguous symbol at a position expects **either
state** there. Its score is the best of the scores it would have with each state the
symbol contains, which is the papers' minimum of the costs. Worked out state by state,
against the rCRS the sample is read against:

| The sample shows | Answer | Expected weight | Found weight | The sample's variant |
|---|---|---|---|---|
| a state of the symbol that is not the rCRS's | carried | + w | + w | explained, not private |
| the rCRS's base, and the symbol contains it | no answer | 0 | 0 | none |
| any other state, and the symbol contains the rCRS's base | no answer | 0 | 0 | private, as at any node |
| any state, and the symbol does not contain the rCRS's base | not carried | + w | 0 | private |
| nothing (unobserved, a mixed site, a hotspot poly left out) | no answer | 0 | 0 | none |

"No answer" is what an unobserved state gives today: the state is not evaluated, so it
adds to neither count, and a branch that is only such a state is unobserved. So:

- `H10+(16093)` with 16093C carries its branch and outscores `H10`, which leaves 16093C
  unexplained. With 16093T the two score the same to the bit and evaluate the same
  states; the tie goes to the ancestor (`score_all`, TASKS.md A22), and the back-off
  would not report a node whose branch is unobserved. That is the papers' reading too: a
  tie between a node and its parent is the parent.
- `L1b1a4` (`8790A 16114R`, after 16114A) with 16114G carries the state, as with 16114A.
- `w` is the weight of the state the symbol adds (`16093C`'s weight for `16093Y`), from
  the same table the sample's own variant is weighed with; for a symbol with two states
  other than the rCRS's, the mean of the two. The found and expected counts of the row
  (`path_` and `branch_`) count an either state as one state, observed only when carried
  or contradicted.
- `expected_mutations` lists the poly as the tree writes it (`16093Y`); `found_mutations`
  lists it when carried; a variant the symbol contains is not in `extra_mutations`.

### On a branch, in the count of differences, and at the root

Three places read a state outside the score. Each follows from the same sentence of Dür
2022 (section 3.2: the cost at a symbol is the least of the costs of the states it
contains), and each was added after the review of the build.

- **A branch between a symbol and a state it contains.** A state that fits both a node and
  its parent costs nothing at either, so it cannot tell them apart: it is no answer on the
  branch between them, whichever of the two writes the symbol. D4h1 has `10398G` and D4h1b
  writes `10398R 11092G 13708A`: a sample with 10398G, 11092G and the rCRS's 13708G is one
  site for the branch and one against, and stays D4h1. F1f has `16172Y` and F1f1 writes
  `16172C` with four firm states: 16172C is no site for F1f1. The branch is supported at
  the position only by a state the node's fits, the parent's does not, and that is not
  the rCRS's base: 16093C for `H10+(16093)` (the parent has the rCRS's T), 16114G for
  L1b1a4's `16114R` after `16114A`. The rCRS's base is left out because it gets no answer
  at a symbol that contains it (the table above), and because written beside another
  token in an HSD line it counts for nothing (B23, R-286): `13485A 13485G` at L1c2a3a's
  `13485R`, after L1c2a3's 13485G, is read as 13485G is.
  The node scores are as above: both nodes are credited with the state. The pinned tree
  has 33 symbols written after a firm state they contain, on 32 nodes, and 12 firm states
  written after a symbol that contains them (`branch_evidence.branch_outcomes`).
- **A state outside the symbol is a difference from the node.** Where the symbol contains
  the rCRS's base the state gets no answer, so it is not one of the node's states seen to
  be missing; it is the sample's own, as at a node with no state there, and is counted so
  in the differences that say a sample is too far from the root and which of two nodes is
  nearer the reference (`backoff.differences_from`). `H10` with 16181G differs from H10 at
  one site; the root with 33 transitions and 16181G is 34 from it and refused
  (`ROOT_TOO_DISTANT`).
- **A change between a symbol and a state it contains confirms no root.** The root is
  confirmed by sites of the branches just below it seen in the root's state. The branch
  from `mt-MRCA` to the written top node takes the four symbols back to the rCRS's bases,
  which they contain, so no sample can be seen on either side of it there: those four are
  left out, as hotspot polys are (`kept_sites.branch_keeping`). The root is confirmed at
  49 sites, as before A43, and the bundled RSRS sequence is `mt-MRCA`, 1.0, high.

### The two scorers

An either state is one more informative state, keyed by its symbol: (16093, `Y`). What
differs is the sample's answer for it, which Python works out once a sample
(`state_answers`), as it does every answer. The compiled scorer takes answers and
weights by place and is not changed; it cannot tell an either state from any other.
Both engines therefore score it alike by construction, and `scorer_engines.comparing`
checks it.

The either states are placed after the firm ones. The node that expects nothing (the
rCRS's own haplogroup) and the count of informative sites read the firm states only, as
before: an either state that contains the rCRS's base is no place where the reference
could have been contradicted.

### The top node's symbols, and the reference's own haplogroup

The top node (`mt-MRCA`) writes `16181M 16182M 16183M 16519Y`, which every node below
inherits unless its path sets the position (6,396 of 6,409 motifs carry `16181M`).
`16182C`, `16183C` and `16519C` are hotspot polys, so those three never get an answer. A
sample's `16181C` is now carried at every node that has `16181M`: found, and no longer
listed as private. Among the nodes that have `16181M` it changes no ranking, since each
gains the same. H2a2a1 is the exception, below.

H2a2a1, the rCRS's own haplogroup, is left with those four states and no firm one. Each
contains the rCRS's base, so the node still expects nothing: it is the reference's
haplogroup for the fallback of A36 and for the check that the tree replays to the rCRS,
and it is scored on the reference evidence as before, with an empty table, in both
engines. Its either states are in `expected_mutations` and explain a variant in
`extra_mutations` as at any node, but do not enter its score. The alternative, to score
them there, needs a third kind of node in the compiled scorer (states, but scored on the
reference evidence when none is answered) for one node.

### Derived weights (A35)

Not changed. The table still counts each poly as written, `16093Y` under its own text,
and `weights_sha256` is the same. An either state takes the weight of the firm state it
adds.

### Hotspots

No special case. A hotspot poly (`16183C`) is left out of every sample before it is
scored, so the position is unobserved and `16183M` gets no answer: it can never support
a node, as before. How often the tree changes to an either state, which caps a call
resting only on hotspot states and says which conflicts are stable, is counted as the
branches that write the symbol plus those that write a state it adds: `H10+(16093)`
rests on 16093, a site the tree changes many times, and is capped as a call resting on
`16093C` would be.

### A state written beside another in an HSD line (B23)

B23 makes the **sample** say either state: an observation keeps the other states its
line wrote (`AlleleObservation.other_states`), and a firm state is carried if it is the
called one or one of those. This change makes the **tree** say it. They meet in one place,
what the sample shows at a position, and compose: an either state is carried if any state
the sample shows there, its own or one written beside it, is one the symbol adds
(`either.carried_of`, in `state_answers._read_either` and `scorer._carries_state`). On a
branch such a line counts for the node if one of its states is one the node's fits, the
parent's does not, and that is not the rCRS's base: the rCRS's base beside another token
counts for nothing (R-286, `docs/outputs.md` under `HSD_TWO_BASES`), so the line is
called as the other token alone is.

## Alternatives

1. **A wildcard: the position is dropped from the node and nothing is credited.** The
   sample's 16093C would still be private and `H10+(16093)` still uncallable; only the 35
   symbols after a firm state would change. It does not do what the papers say (cost
   nothing is not the same as say nothing, when the parent charges for the state).
2. **Carried for either state, the rCRS's included.** Every `H10` sample would add
   `16093Y` to the found and expected weight of `H10+(16093)`, which raises its score
   above its parent's and evaluates one state more: every sample of a clade would be
   called its one-symbol twig.
3. **Count the symbol with the firm state in the derived weights** (`16093Y` as one more
   branch of `16093C`, as Haplogrep's `rcrs` file in effect does by writing `16093C`).
   Defensible, but it changes the weight of every state a symbol adds and so moves calls
   for a second reason, in one step with the first. Considered and not chosen (R-318).
4. **Score the lower-case insertions too** (`573.1c`: a C inserted or not). They are all
   length variants of homopolymer runs, the insertion machinery keys and weighs an
   insertion by its bases and shares it across an event, and `315.1c` is a hotspot poly
   that no sample keeps. Left unscored; nine polys.

## Known limits

- **The rCRS's base alone, where the parent has a firm state and the node's symbol
  contains that state and the rCRS's base** (30 branches of the pinned tree; D4h1b's
  `10398R` after `10398G`). Read strictly, the rCRS's base there is against the parent and
  fits the node. It gets no answer on the branch, as at every symbol that contains it,
  which errs towards the parent.
- **The rCRS with a state a top-node symbol adds.** A sample that is the rCRS but for
  16181C was `H2a2a1`, 1.000 high, and is `H2a2a1`, 0.833 medium, backed off from
  H2a2a1g, on a mitoLeaf tree. Before A43 no node expected 16181C, so it had no weight in
  the sample; `16181M` gives it weight. H2a2a1 is scored with an empty table and cannot
  claim that weight, while every node below it can, so a child outscores it and the call
  backs off to it. 16093C or 16181G beside the rCRS already did this before A43, on every
  tree. The label errs low. With one other state of the tree beside 16181C, the review's
  4,968 made samples (2027-01-02) had 543 calls move, 510 of them to H2a2a1, mostly from
  an ancestor of it, every one `low` or `medium` before and after. The bundled trees are
  not changed. Scoring H2a2a1's explained variants would need a third kind of node in
  both scorers for one node, and was not done.

Left unscored, by R-318, with their counts:

| What | Where | Polys |
|---|---|---|
| A lower-case inserted base (`315.1c`, `573.1c`) | the pinned mitoLeaf tree | 9 |
| An IUPAC code (`16172Y`) | the bundled `rcrs` XML tree (DEVIATIONS D7) | 15 |
| An IUPAC code | the bundled `rsrs` and `rcrs17` XML trees | 0 |
| `N` | the pinned mitoLeaf tree | 0 |


- The bundled XML trees' polys are read as before: 0 rows move on `rcrs`, `rcrs17` and
  `rsrs`.
- `N`, and a lower-case letter other than `a c g t`, in a mitoLeaf tree: none in the
  pinned tree; `N` stays unscored.
- The derived weights' counts (alternative 3), and the lower-case insertions
  (alternative 4).

## Prediction

- Calls move to the nine one-symbol nodes and their subtrees (34 nodes below
  `A2+(64)`), from the parent or from a sister; and to nodes like `L1b1a4` for samples
  with the symbol's other state. Nothing else should change its call.
- Every row changes `expected_mutations`, which now lists the top node's four symbols
  and any other on the call's path; rows change
  `found_mutations` or `extra_mutations` where the sample shows the added state; scores
  there move a little, since the state is now found and expected.
- The score of a row with a variant that no node expects as a firm state but a symbol
  contains falls slightly at nodes without the symbol: the variant now counts in the
  sample's informative weight.
- `rcrs`, `rsrs`, `rcrs17`: 0 rows differ.

## What happened

Base `3545be0` against the build, 2,534 complete 1000 Genomes phase 3 sequences
(`validation/results/a43/`): 27 calls moved, 24 of them into three of the nine
one-symbol nodes (`A2+(64)` 12, `M7b1a1+(16192)` 11, `D4j+(16286)` 1), 2 to `L1b1a4`, and
1 the prediction did not name: `HV13` to `HV13a`, whose branch has `72Y` among six firm
states and was one site short. `rcrs`, `rsrs`, `rcrs17`: 0 rows.

Two things the first draft of this note had wrong, found in the build:

- It said the top node's symbols were not in the tree's branch polys. They are, which is
  why every row's `expected_mutations` changed and why H2a2a1 needed the section above.
- It did not count the time. Every node has one more state (`16181M`) in the scorer's
  loop, and 2,534 samples take about 0.45 s more CPU. The three top-node symbols whose added state
  is a hotspot poly (`16182M`, `16183M`, `16519Y`) can never get an answer and are left
  out of the scored tables.

## After the review (2027-01-02)

The review of the build and its challenge found the three rules of "On a branch, in the
count of differences, and at the root" missing, each with a sample that showed it:

- D4h1's motif with 11092G and without 13708A was `D4h1b`, 0.993 high; it is `D4h1`.
- The root's sequence with 33 transitions and 16181G was `mt-MRCA`, 0.899; it is refused,
  as before A43.
- The bundled RSRS sequence was `mt-MRCA`, 0.899 medium, with `ROOT_PARTLY_SHOWN`: the top
  node's four symbols had become four of 53 sites that confirm the root, which a sample
  with the rCRS's base there could not show. It is 1.0 high again.

The guard that keeps one damaged read from calling a one-symbol node had no test and has
one. None of these changed a call, score or quality label of the 2,534 phase 3 sequences
or the 3,000 GenBank records (`validation/results/a43/`).

## After the review of the fixes (2027-01-02)

A second review, of the three rules, found one line to change. The branch rule counted
any state the node's fits and the parent's does not, the rCRS's base among them. An HSD
line that wrote the rCRS's base beside the parent's state (`13485A 13485G` on L1c2a3's
motif with half of L1c2a3a's branch) was then `L1c2a3a`, 0.990 high, where each token
alone gave `L1c2a3`, 0.899 medium; at 8 of the 30 such branches a made sample changed its
call, and at L0k1a1a and L3i1a a right call went from 0.899 medium to 1.000 high. R-286
says the rCRS's base beside another token counts for nothing, so it is left out of the
states that decide. No row of the 2,534 phase 3 sequences, the golden set or the 3,000
GenBank records differs for it: none writes two tokens at such a position.
