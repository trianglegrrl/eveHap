# HSD notation: lower case, `D`, two tokens at one position, `--notation`: design

Draft 2, 2027-01-01. Draft 1 (78f0081) was reviewed and the review challenged
(`/tmp/hsd-design-review/report.md`, `/tmp/hsd-design-challenge/report.md`: 1 finding held,
4 corrected, 1 added); this draft makes the 16 changes that survived, listed at the end,
and is what is built. For `TASKS.md` B23 and B21 (its lower case, and its spellings).
Written against `differs-only` at 21e6e63, so with
R22 (the HSD reader shares the reference's observations), R20 (a profile is read where it
differs) and R27/R28 (`--workers` for HSD rows) in place.

The numbers below were measured on a laptop with a prototype kept in scratch
(`/tmp/empop-notation/proto`, a copy of the tree with a patch of about 700 lines). The
prototype is evidence for this note, not the implementation: it is not committed and is
not the code to merge. The challenge ran a corrected copy of it
(`/tmp/hsd-design-challenge/corrections.patch`, evidence too); its numbers are quoted as
the challenge's.

## Scope

In:

1. Lower case in an HSD token (owner, R-284).
2. `d` and `D` (R-285): the reading and the warning.
3. Two different tokens at one position (R-286, R-293).
4. Tokens that are misread in silence today: a base before the position that is not the
   rCRS base (`A3010A`, `A3010G`), and an insertion not numbered from 1 (`5752.2A` alone).
5. `--notation phylotree|empop` (R-292).
6. An insertion written 5' of a substitution the line lists (B23 gap 10).
7. The guidance in the output (R-285, plan step 11), which stays in 2.0.0 (owner, R-298:
   "Export and wheel move; guidance stays").

R-299 makes EMPOP compliance a requirement of 2.0.0 for "that whole scope": this note, the
length-variant alignment fix for FASTA and the notation page; the EMPOP export (B24) is
excluded and moves to a point release (R-298).

8. B21's spellings, refused aloud today: `249-`, `A249-`, `249delA`, `A249del`, `-315.1C`,
   `315+C`, `309+CC`, `490insT`, `T152` (gaps 1, 2 and 4). `--notation empop` is released
   only together with them (lead's decision from the review; told to the owner,
   2027-01-01, she may reverse), so they are rows of the same table.

Out, each its own design or task: the alignment of the length-variant regions (gap 6 with
A38 and A39, and gap 7, an HSD line re-aligned: B25, a point release, R-306). What 2.0.0
does for gap 7 is the warning of the last section, "An indel the tree writes another way".

## The readings

`ref` is the rCRS base at the position. "Unclear" means the position is not observed and
nothing is scored there, as for an IUPAC code or `N` today.

| Token | No option (the decided defaults) | `--notation phylotree` | `--notation empop` |
|---|---|---|---|
| `152c`, `3010a`: lower case, a transition from `ref` | unclear, `HSD_LOWER_CASE` | firm `152C`, `3010A` | a mixed site, the base and a deletion; not scored |
| `249a`: lower case, `ref` itself | unclear, `HSD_LOWER_CASE` | `ref`: nothing | a mixed site, `ref` and a deletion; not scored |
| `c299`: `ref` in lower case before the position | as `249a` | as `249a` | as `249a` |
| `4763a`: lower case, a transversion | firm `4763A`, `HSD_LOWER_CASE` | firm `4763A` | a mixed site, the base and a deletion; not scored |
| `5752.1a`, `315.1c`: an inserted base in lower case | the insertion unknown, its anchor observed, `HSD_LOWER_CASE` | firm `5752.1A` | the insertion unknown, its anchor observed, no code (as an inserted `N` today) |
| `249d` | a deletion | a deletion | the code D in lower case: a mixed site of A, G, T and a deletion, not scored |
| `8281-8289d` | a deletion of the range | the same | refused aloud: a range with `d` is not EMPOP's notation, and nothing is guessed (R-292). Every position of the range is unobserved |
| `152r`: a code in lower case | a mixed site of A and G, `AMBIGUOUS_BASE` (today's reading; unchanged) | the same | a mixed site of A, G and a deletion (Dür 2022, 2.1; ISFG recommendation 8), not scored |
| `249D` | a deletion, `HSD_CAPITAL_D` | a deletion | A, G or T: a mixed site (249: A, G, T), not scored |
| `249DEL`, `249del` | a deletion | a deletion | a deletion |
| `152C 152T`, `152C 152A` in either order | both kept (below), `HSD_TWO_BASES` | the same | the same |
| `152C 152d` in either order | both kept, `HSD_TWO_BASES` | the same | the mixture it spells: a mixed site, `C` and a deletion, not scored |
| `152C 152Y` | a mixed site, `AMBIGUOUS_BASE` (today's rule, `_beside_calls`; unchanged) | the same | the same |
| `152C 152c`, `152c 152a`, `3010R 3010a`: a firm token beside an unclear one that is not `N`, or two unclear ones | the position is unclear. The alleles of every unclear token there are joined (`3010R 3010a`: A and G, `AMBIGUOUS_BASE`). No `HSD_TWO_BASES`: nothing is kept, and the unclear token's own code warns | the lower-case token is firm, so the pair is two tokens: both kept, `HSD_TWO_BASES` | unclear, the alleles joined, and the bases written beside a `d` joined too (`16183g 16183t 16183d`: G, T and a deletion, in any order) |
| `152C 152N` | `N` beside a base: today's rule, unchanged | the same | the same |
| `A3010A`, `A3010G`: the base before the position is not `ref` | refused aloud (`HSD_SKIPPED_POLYS`), the position not observed | the same | the same |
| `G3010G`: `ref` before the position, `ref` after | `ref` (today's reading; unchanged) | the same | the same |
| `5752.2A` with no `5752.1`: not numbered from 1, or with a gap | refused aloud, the anchor not observed | the same | the same |
| `5752.1A 5752.1C`, `5752.1A 5752.1AA`, `309.1CC 309.2C`: two firm insertion tokens that give different bases for one index, or overlap | every insertion token at the anchor refused aloud, the anchor not observed, in either order (told to the owner, 2027-01-01, she may reverse) | the same | the same |
| `5752.1A 5752.1A`: the same insertion token twice | one insertion, no warning | the same | the same |
| `249-`, `A249-`, `249delA`, `A249del`: B21's deletion spellings | a deletion (`ref` checked where a base is written: `C249-` is refused as `A3010G` is) | the same | the same |
| `8281- 8289d`: a dash with no base before it, directly followed by a deletion written with `d` or `del` more than 1 and fewer than 9 positions on (added after the build's review) | both refused aloud, "a dash before a later deletion may be a range with a space in it"; every position from the first to the last unobserved. 9 is the tree's longest deleted run: `249- 290d` (C1) and `523- 524d` are read as before, and a split range longer than 9 is not detected | the same | not met: `8289d` is a mixed site there, taken out before this rule; `8281- 8289del` is refused as under the others |
| `-315.1C`, `315+C`, `309+CC`, `490insT`: B21's insertion spellings | the insertion (`315.1C`; `309.1C 309.2C`; `490.1T`) | the same | the same |
| `T152`: the rCRS base before the position and nothing after (ISFG 3.2) | `ref`: no difference, the position observed. Another base there (`C152`) is refused aloud | the same | the same |

Under `phylotree` the convention warnings (`HSD_LOWER_CASE`, `HSD_CAPITAL_D`) are silent;
`HSD_TWO_BASES` stays, since a contradicting pair is not a matter of convention (lead,
2027-01-01, following from R-292 and R-293). Under `phylotree` a lower-case transition and
insertion are firm too, which follows from R-292 as the lead put it to the owner ("the
PhyloTree reading applies throughout, with no warning"), not from words of hers.

A lower-case base that is unclear by default is marked unobserved, as `N` is, and is not
reported as a mixed site: by default eveHap does not know that a mixture was meant. Under
`--notation empop` it is a mixed site with its alleles and `AMBIGUOUS_BASE`, as an IUPAC
code is (R-284: "unclear ... as an IUPAC code is"; R-292).

Haplogrep 3.3.2 gives no reading to copy for two insertion tokens at one place: it stops
with `StringIndexOutOfBoundsException` and writes nothing for the whole file. Today eveHap
takes the last token in silence (`5752.1A 5752.1C` is H40, the other order H40a).

**The note for a refused token says why.** `HSD_SKIPPED_POLYS` and its note stay; a token
refused for one of these reasons is named with it, in the same note: "the base before the
position is not the rCRS's" (`A3010G`, `C152`, `C249-`), "the insertion is not numbered
from 1" (`5752.2A`), "two insertions at one place" (`5752.1A 5752.1C`), "a range with d is
not EMPOP notation" (under `empop`). Today's note says only "cannot be read".

## Two tokens at one position

### What is pinned

Haplogrep 3.3.2 keeps every token of the line. The one the tree knows is scored, the other
is listed as a private mutation, and the order does not matter (`TASKS.md` B23, "Two tokens
at one position, measured"). The tests pin `H+152` for `152C` beside `152T`, `152A` or
`152d` in both orders, the warning, and the other token in `extra_mutations`.

### How it is held

A profile has one observation a position, and the reader does not know the tree. So the
reader does not choose. It keeps both, and the tree chooses when the sample is scored:

- `AlleleObservation.other_states: tuple[str, ...]`, default `()`: the states written at
  the position beside the observation's own. It is on the observation, not on the profile
  (draft 1 had a dictionary on the profile, which went out of step with the observations:
  whatever dropped, moved or replaced an observation left its other states behind, and
  rows crashed). Whatever copies, drops or moves an observation now takes both. The
  observation's own state is the first of the written states by a fixed rank, and
  `other_states` holds the rest in rank order. The rank is: a base before a deletion, a
  base that is not `ref` before `ref`, then A, C, G, T. It decides only which state is the
  observation, so that the profile is the same whatever the order of the tokens; it does
  not decide the score.
- **Scoring reads a set.** A state the tree expects at that position is carried if it is
  the observation's or one of its `other_states`: in `state_answers._read_observations`
  and `_read_apart`, where the observation is already in hand, and the same test in
  `KulczynskiScorer._carries_state` for the back-off, which asks a state at a time.
- **The sample's variants** (`AlleleProfile.get_variants`, `profile_facts`) include each
  other state that is not `ref`. So it has its weight in the sample, and it is listed in
  `extra_mutations` when the call does not expect it, by the code that lists any private
  variant.
- **A deletion run that touches a contradicted position is not moved**, by the reader or
  later. A contradicted position has two local sequences, so there is no one sequence to
  re-spell. Two places move deletions:
  - the reader (`_with_deletions`): the contradicted positions are added to the positions
    a run may not be moved over, so a run that holds or adjoins one stays as written
    (`290-291d 291A` on C1 keeps `290d`; `523A 523d 524d` lists no `525d`);
  - `read_in_tree_notation` (`evehap/core/tree_spellings.py`): `_allele` returns None for
    an observation with other states, as it does for a heteroplasmic one, so no spelling
    of the tree is read over it (`5752G 5752-5754d` lists `5752G 5752d 5753d 5754d`).
  Any `dataclasses.replace` of an observation that sets new alleles clears the field.
  The cost: `8272-8280d 8275C` on B4 falls from 1.0 to 0.978 and stays B4 (the
  challenge's run; Haplogrep 3.3.2, which moves no deletion, calls it R+16189).

What follows, measured with the prototype on the bundled rCRS tree:

| Line (on the node's motif) | Call | Score | `extra_mutations` |
|---|---|---|---|
| H with `152C` | `H+152` | 0.899 | none |
| H with `152C 152T`, either order | `H+152` | 0.899 | none |
| H with `152C 152A`, either order | `H+152` | 0.899 | `152A` |
| H with `152C 152d`, either order | `H+152` | 0.899 | `152d` |
| H2a5b with `249d` | `H2a5b1` | 1.0 | none |
| H2a5b with `249d 249G`, either order (the tree knows both: `249G` is U5a1b3a1's) | `H2a5b1` | 0.944 | `249G` |
| H2a5b with `249d 249C` (the tree knows `249d` only) | `H2a5b1` | 1.0 | `249C` |
| H with `3010C 3010T`, either order (the tree knows neither) | `H` | 1.0 | `3010C`, `3010T` |

The review ran 9,854 pairs of states at one position (every state the tree has there and
the rCRS base), both orders: 0 differ by order, 0 score above both single tokens, 0 give a
call neither token gives, and 9,852 have Haplogrep 3.3.2's call. The other two are
`16194G 16194C`, where Haplogrep goes one node deeper; on one of them it lists the deeper
node's own `16195C` as not found, and on the other both nodes fit with one token left over.

- **The tree knows one:** it is found on the path of the node that expects it. The other
  has no weight, so score and quality are those of the line without it.
- **The tree knows both:** each is found by the nodes that expect it, and counts against
  every other node as any private variant with a weight does. The score falls (1.0 to
  0.944 above), as it does for Haplogrep when the other token is a "local private
  mutation". No tie-break is added: the candidates are ranked as they are today.
- **The tree knows neither:** both are private and weigh nothing. The call is the line's
  without them.
- **The rCRS base beside a variant** (`152C 152T`): the variant is scored. The rCRS base is
  kept in `other_states`, so a node that expects a back mutation to it finds it, but it is
  not listed in `extra_mutations`: the rCRS base is no difference, as `3010G` alone is
  none. The note names the token (lead's decision from the review; told to the owner,
  2027-01-01, she may reverse).
- **The same token twice** (`152C 152C`): one observation, no warning. Haplogrep lowers its
  quality to 0.9916 for it; that is not copied.
- **Three states** at one position are held the same way.

### What else reads a profile

- An observation is frozen and is shared between a profile and its copies
  (`AlleleProfile.copy_with`), so a filtered or translated profile keeps the other states
  with no entry of its own. The readers' comparators compare observations whole, and need
  no entry either.
- **The hotspot rule** (`exclude_hotspots`) removes a hotspot poly, "not its position". Two
  rows of a real file write `16183C 16183d`: the hotspot `16183C` is removed and `16183d`
  stays as the position's observation, which is what the row gives today. Haplogrep does
  the same.
- **The placeholder at 3107** (`read_placeholder_base`) drops the observation, and the
  other states go with it (`3107C 3107T` and `3107A 3107d` raised `KeyError` in the
  prototype).
- No other reader sets it: FASTA, VCF, BAM and array profiles have one state a position.

### Tests added for the storage, each line in both orders

`3107C 3107T` and `3107A 3107d` on H (a row, no error); `290-291d 291A` on C1 (C1 with no
missing mutation); `523A 523d 524d` on H (no `525d` listed); `5752G 5752-5754d` on H
(`5752G`, `5752d`, `5753d`, `5754d` listed, each once).

## Tokens misread in silence today

- **A base before the position** must be the rCRS base. `A3010G` (rCRS `G`) is refused
  aloud and 3010 is not observed; today the `A` is taken as the reference and `3010G` is
  listed as a variant. The check runs only for a token that has a base before the
  position. A line written against another reference is then refused token by token, with
  the existing note naming each token, where today it is misread (decision 2).
- **An insertion is numbered from 1 without a gap.** `5752.2A` alone is refused aloud and
  5752 is not observed; today it is read as `5752.1A`, and H40's motif with it is called
  `H40a`. The check is one dictionary test for a row whose insertions are each a single
  `.1` token, and a sort of the indices otherwise.

Both use `HSD_SKIPPED_POLYS` and its note, which now gives the reason ("The readings").
No new code.

## An insertion beside a listed substitution (gap 10)

Today `_by_stored_anchor` (`evehap/adapters/hsd.py`) and `AlleleProfile.add_insertion`
(`evehap/core/profile.py`) each move an insertion to its 3'-most anchor along the rCRS. The
sample is not the rCRS at a position the line lists, so the move can cross a substitution
and store another sequence: `16191.1C 16192T` is stored at 16193, and H40 with `5748.1A
5750G` is called `H40a`.

The rule: **an insertion is moved 3' along the rCRS up to, and not past, the first position
the line lists** (a substitution, a deletion, a code, a token that cannot be read). A
deletion already stops at a listed position. `5748.1A 5750G` is stored as `5749.1A`; the
tree's `5752.1A` does not match it, and the call is `H40`.

- `_by_stored_anchor` takes the listed positions and bounds the move; it looks at them only
  when the insertion moved at all.
- `add_insertion` gains `placed: bool = False`: the HSD reader has placed the insertion and
  the profile must not move it again. Every other caller is unchanged, so the FASTA record
  `X2b+226+16192+16191.1C`, which stores through the same function, stays a strict xfail
  until the alignment design (gap 6).
- **Not done here:** moving an insertion further 3' along the sample where a listed
  substitution makes the run longer (`16188.1C 16189C`). That is re-alignment, gap 7
  (decision 7).
- **The tree side is safe.** Of the 6,381 nodes of the bundled rCRS tree, 32 have a path
  with an insertion in a run that a substitution of the same path interrupts (29 are
  `60.1T` or `60.1TT` with a substitution at 58; the others are `60.1T` with 57, `1719.1G`
  with 1719 and `15946.1C` with 15945). In all 32 the substitution is at or 5' of the anchor
  the tree writes, and in none is it 3' of it, so a line written as the tree writes it is
  stored where it is today.

## `--notation phylotree|empop`

- `click.Choice(["phylotree", "empop"])`, default none, on `classify`. Carried in
  `ClassifyOptions.notation`, and so by `evehap.classify` too (`TASKS.md` I1), and in the
  adapter's arguments to `HSDAdapter(sample_id, notation)`, which the worker processes of
  R28 receive as they receive `sample_id`.
- **Not HSD: a usage error, exit 2**, by `check_options` as `--include-filtered` is refused
  for an input that is not a VCF (`refuse_include_filtered`), before a tree is loaded:

  `--notation says how an HSD file's polymorphisms are read; FILE is FORMAT, which is not
  written in either notation, so it would do nothing; leave --notation out`, with the
  existing hint to run the other files apart.
- **Provenance:** `notation=phylotree` or `notation=empop` is added to the `options` column
  when the option is given, and nothing when it is not, as `root` and `callable_bed` are
  recorded. Rows of runs with and without it differ visibly.
- `--help`, `README.md`, `docs/cli.md`, `docs/inputs.md` and the skill's `classify.md` say
  what the three readings are. Tests already hold the help and the skill to the program.

## Warnings: the codes and the text

The names are proposals (the tests assert them from three constants).

| Code | Meaning in `QC_WARNINGS`, `docs/outputs.md` and the skill |
|---|---|
| `HSD_LOWER_CASE` | A lower-case base in the HSD line was read by eveHap's default: unclear and not scored unless it is a transversion; --notation phylotree or empop reads one way |
| `HSD_CAPITAL_D` | A capital D in the HSD line was read as a deletion; ISFG and EMPOP mean A, G or T by it; --notation phylotree or empop reads one way |
| `HSD_TWO_BASES` | Two different tokens at one position of the HSD line were both kept: a state the called haplogroup expects counts for it; any other is listed as private, unless it is the rCRS base or an excluded hotspot |

## The guidance in the output

Where eveHap's reading depends on the convention, the output says what was read, what the
other convention means by it, and where to read more.

**Where.** Three places, and only the second is new text at run time:

1. The code, in the `warnings` column of each row that earns it (TSV and JSON). This is
   the machine-readable part. No column, no JSON key and no prose is added to a row.
2. A sentence on stderr, as `  Warning: FILE: SENTENCE`. G1, G2 and G4 are said once a
   file, never once a row. G3 is said once a sample, as the note of `HSD_SKIPPED_POLYS`
   is, because it must name the tokens: for `152C 152T` nothing else in the output says
   where the contradiction is. stdout and the files written are the same bytes with and
   without the sentences.
3. `docs/notation.md`, one section for each case, which holds the sentence word for word
   (for G3, with the sample and tokens of its example). Each sentence ends with the link
   to its section.

**The link.** `https://github.com/trianglegrrl/eveHap/blob/vVERSION/docs/notation.md#ANCHOR`,
where VERSION is the package's own (`evehap.__version__`), so the link is built at run
time and names the tag of the version that printed it.

- A release, and a release candidate, print a link that resolves as soon as their tag
  exists, and that shows the page as it was for that version: the text a user reads is
  the text of the program that wrote the sentence. A link to `main` would be dead in a
  release candidate until the merge, and after it would show a later version's page.
- A checkout between tags prints the link of the version it carries; the page is in the
  checkout, and in the installed package as the skill's copy.
- A test checks that the file the link names is in the repository at that version (the
  working tree whose `__version__` it is) and that each anchor is a heading of it, with
  GitHub's rule for heading ids (lower case, spaces to `-`).
- The anchors are `#lower-case`, `#d-and-d`, `#two-tokens` and `#empop`, and are never
  renamed once released (a test lists them).
- The page quotes each sentence without its link, so no version is written in the page
  or in the skill's copy, which is generated from the page (plan step 11 in `TASKS.md`).

**The sentences.** PAGE stands for the link above without its anchor.

| Case | Code | When it is said | Anchor |
|---|---|---|---|
| G1 | `HSD_LOWER_CASE` | no `--notation`; a line has a lower-case base; once a file | `#lower-case` |
| G2 | `HSD_CAPITAL_D` | no `--notation`; a line has a capital `D` after a position; once a file | `#d-and-d` |
| G3 | `HSD_TWO_BASES` | always; a line writes two different tokens at one position (under `empop` not a base beside a deletion, which is a mixture there, R-293); once a sample | `#two-tokens` |
| G4 | none | `--notation empop`; once a file | `#empop` |

- G1: "a lower-case base is read by eveHap's default: the rCRS base or a transition from
  it in lower case is unclear and not scored (EMPOP writes a mixture with a deletion so),
  and so is an inserted base (with and without the insertion); a lower-case transversion
  is read as the firm base PhyloTree writes so (as 4763a is 4763A), where EMPOP means a
  mixture with a deletion. --notation phylotree or --notation empop reads the whole file
  one way. See PAGE#lower-case"
- G2: "a capital D after a position is read as a deletion, as Haplogrep reads it; in ISFG
  and EMPOP notation D is A, G or T. --notation phylotree or --notation empop reads the
  whole file one way. See PAGE#d-and-d"
- G3: "sample S: two different tokens at one position (152C 152T): both are kept, as
  Haplogrep 3 keeps them. A state the called haplogroup expects counts for it; any other
  is listed as private, unless it is the rCRS base or an excluded hotspot. Write one token
  a position, or an IUPAC code for a mixture; --notation empop reads a base beside a
  deletion as a mixture. See PAGE#two-tokens". The tokens are the sample's own, by
  position; the first five positions are named, then how many more, as the note of
  `HSD_SKIPPED_POLYS` does.
- G3 at 3107 (added after the build's review, which found G3 false there): "sample S: two
  different tokens at 3107 (3107C 3107T): neither is read. 3107 is the rCRS's placeholder,
  where no sequence has a base, so nothing written there is scored or listed. See
  PAGE#two-tokens". The row carries `HSD_TWO_BASES` as anywhere; G3 itself names the
  tokens of the other positions only, and is not said for a line whose only such position
  is 3107.
- G4: "read as ISFG and EMPOP notation: a lower-case base is a mixture with a deletion, D
  is A, G or T, and d is that or a deletion: each a mixed site that is not scored. An
  inserted base in lower case is not scored. The output is written as Haplogrep writes it
  and is not an EMPOP profile: its lists leave out hotspots such as 16519C, 309.1C and
  315.1C. How to write one: PAGE#empop"

Under `--notation phylotree` G1 and G2 are not said (R-292: "no warning") and nothing
replaces them: the `options` column records the notation.

"The output is not an EMPOP profile" is said at run time only by G4, when the user has
named EMPOP, and G4 points to how to write one (R-287). Otherwise it is in `--help` of
`--notation`, `docs/outputs.md` and the page. Saying it on every run would be a warning
every file earns.

The sentence for an indel stored at another place than the line writes it (G5 of draft 1)
was taken out of drafts 1 and 2: its text was false. R-306 asks for a warning in 2.0.0, and
the last section designs one whose every clause is decided from the line, the rCRS and the
tree.

**Each clause of a sentence is tied to a test and to the page.** The sentences live in one
table in `evehap/adapters/hsd_notation.py`: code, sentence, anchor, and the claims as data,
one for each clause (a token, a node of the bundled tree, and the field and value the
clause promises). The tests, in `tests/test_notation_guidance.py`, written first:

| Test | Asserts | A wrong build it rejects |
|---|---|---|
| the sentence is said | the whole sentence, on one stderr line after `  Warning: FILE: ` | a text that has the words and says something else |
| each claim holds | every claim of the table below, run through the CLI | a reader that stops doing what the text says |
| every sentence has its claims | no entry of the table is without one | a sentence nothing checks |
| once a file | 3 rows that earn G1 in a file of many: one line on stderr; G3 one line a sample | a line a row |
| the same on any worker count | `--workers 1` and `2`: stdout, the TSV, the JSON and stderr are the same bytes | a note said in a worker |
| machine output is stable | the TSV header and the JSON keys are those of the base; rows differ only in `warnings` | a new column or key |
| the page has the sentence | under the entry's anchor, `docs/notation.md` holds the sentence word for word | page and program drifting apart |
| the link names this version's page | the link holds `v` and `__version__`; the file and each anchor exist in the working tree | a dead link in a release |
| the anchors are the released ones | the set of anchors equals a list in the test | a renamed anchor breaking old links |
| the skill copy is the page | the generated `evehap/skill/empop-notation.md` is what the script writes from the page | two texts |
| `-q` | the sentences are printed under `-q`, as every warning is | |

The claims, each with a value from the tree or from Haplogrep 3.3.2's recorded calls, not
from the program's own output:

| Sentence | Clause | Claim |
|---|---|---|
| G1 | the rCRS base in lower case is unclear | `249a` on H: `H`, 249 not covered |
| G1 | a transition in lower case is unclear | `152c` on H: `H`, 152 not covered, no `152C` listed |
| G1 | an inserted base in lower case is unclear | `5752.1a` on H40: `H40`, no `5752.1A` listed |
| G1 | a transversion in lower case is firm | `4763a` on H1: `H1am` |
| G1 | `--notation` reads one way | `152c` on H under `phylotree`: `H+152`; under `empop`: `H`, a mixed site |
| G2 | `D` is a deletion | `249D` on H2a5b: `H2a5b1` |
| G2 | `--notation empop` reads A, G or T | `249D` on H2a5b under `empop`: `H2a5b`, 249 a mixed site of A, G, T |
| G3 | the expected state counts | `152C 152A` on H: `H+152` |
| G3 | any other is private | `152C 152A` on H: `152A` in `extra_mutations` |
| G3 | both expected by the tree | `249d 249G` on H2a5b: `H2a5b1`, `249G` in `extra_mutations` |
| G3 | neither expected | `3010C 3010T` on H: `H`, both in `extra_mutations` |
| G3 | unless the rCRS base | `152C 152T` on H: `H+152`, no `152T` in any list; the note names `152C 152T` |
| G3 | unless an excluded hotspot | `16183C 16183d` on H: `HOTSPOT_VARIANT`, `16183d` in `extra_mutations`, no `16183C` |
| G3 | `empop` reads a mixture | `152C 152d` on H under `empop`: `H`, a mixed site, no `HSD_TWO_BASES` |
| G4 | `d` is that or a deletion | `249d` on H2a5b under `empop`: `H2a5b`, a mixed site of A, G, T and a deletion |
| G4 | `D` is A, G or T | as G2's |
| G4 | a lower-case base is a mixture with a deletion | `152c` on H under `empop`: a mixed site of C and a deletion |
| G4 | an inserted lower-case base is not scored | `5752.1a` on H40 under `empop`: `H40`, no mixed site |
| G4 | the lists leave out hotspots | `315.1C` on H: not in any list; `573.1C` on H: listed (a length variant that is no hotspot) |

## With R22, R20 and R28

- **R22, the shared reference observations.** Nothing of the shared dictionary is touched.
  A row's own observations are, as now, its listed variants. A position made unclear is
  left out of the row's dictionary; a refused anchor likewise.
- **R20, reading a profile where it differs.** `differences` finds a row's own positions by
  identity against the shared dictionary, and that stays right:
  - a position with two tokens has an observation of the row's own, so it is among `own`,
    and its other states are on that observation, which both paths have in hand;
  - an unclear position is absent from the row, so it is among `absent`;
  - a firm lower-case transversion is an ordinary variant;
  - a lower-case or refused insertion changes no observation.

  **No token makes a row leave the short path.** The rows read in full are the ones read
  in full today (a fragment, a row with no range). `other_states` is not a record of where
  the profile differs, which R20 decided not to keep: it is what the line says at a
  position, and is read from the observation whichever path is taken. The proof set of
  `tests/test_core/test_differing_paths.py` gains a row of each token kind, so the two
  paths are compared on them.
- **R28, row batches.** The option travels in the adapter's arguments. The notes travel
  with each sample and are printed by the parent. Nothing is said or counted in a worker.

## Where the checks sit, and the cost

In the row loop (`HSDAdapter._profile`), for every row:

1. One search of the row's polymorphism text with a compiled pattern: a lower-case letter
   other than the `d`, `e`, `l` of a deletion, or a capital `D` not followed by `E`. Under
   `--notation empop` the pattern takes `d` in too. Only a row that matches goes through
   the token pass that applies the table above. 511 of the 2,534 rows of the 1000 Genomes
   file have a `d` deletion, and none of them matches.
2. One dictionary lookup for each substitution (is the position written already?).
3. One test for a row with deletions (does a deleted position hold a base?).
4. One test for each anchor with an insertion (a single `.1`?), and the listed positions
   looked at only for an insertion that moved.
5. One test of `other_states` for each state the tree expects at a position where the
   sample does not carry it by its own state (`called == key or key in obs.other_states`).

Measured on the laptop, `/tmp/hsd-speed/kg2534.hsd`, 2,534 rows, one core:

| | Base (21e6e63 with the tests) | Prototype |
|---|---|---|
| Reading the rows only, median of 7, three runs | 1.100, 1.111, 1.117 s | 1.129, 1.147, 1.127 s |
| The whole `classify` run, five runs | 10.4, 9.9, 9.8, 10.1, 10.1 s | 10.5, 10.0, 10.0, 10.1, 9.9 s |

Reading is about 0.02 to 0.03 s slower for the file, some 10 microseconds a row; the whole
run differs by less than its own spread. With the states on the observation (the
challenge's corrected copy): reading 1.119 and 1.125 s against the base's 1.112 s, the
whole run 9.79 and 9.75 s against 9.73 s. The VM figure (19.88 s on one core against
Haplogrep 3's 23.39 s) is to be measured again on the VM before the merge; the laptop says
it will not move by a tenth of a second.

## Which calls move

Base against prototype, every row compared on every field but provenance:

| Set | Rows | Rows with a token in scope | Rows that differ |
|---|---|---|---|
| `/tmp/hsd-speed/kg2534.hsd` (1000 Genomes) | 2,534 | 0 | 0 |
| `/tmp/hsd-speed/kg2534.no3107.hsd` | 2,534 | 0 | 0 |
| `tests/fixtures/synthetic_samples.hsd` | 4 | 0 | 0 |
| Haplogrep 3.3.2's `data/examples/evaluation-data.hsd` | 120 | 0 | 0 |
| `mitoleaf-enrichment/data/test/all_samples.hsd` (the owner's other project, local) | 130 | 2 | 2, in `warnings` only |

- 1000 Genomes: no lower case, no `D`, no position written twice, no base before a
  position, no insertion out of order, no insertion moved past a listed position.
  Confirmed by a count of the tokens and by the run.
- The two rows that differ (lines 70 and 130 of that file) write `16183C` and `16183d`.
  Their call, score and lists are the same; each gains `HSD_TWO_BASES`.
- The 2,534-row and the 130-row files hold no insertion token at all. So only the 120-row
  file, with 217 of them, tests the insertion rules on lines nobody here made; none of its
  tokens is a pair at one place, out of order, or moved past a listed position.
- The repository has no other HSD set: the validation sets are FASTA, VCF and BAM. The
  fast tier, run on the prototype, has 8,796 tests that pass unchanged and 23 that fail.
  Five of the 23 are a change of behaviour (next section); 18 are the documents, the help
  and the inventories the new codes and the option must be added to.
- **Calls that move by design**, none met in those sets: a line with a lower-case
  transition or insertion (today firm); a pair at one position where the last token or the
  deletion won; `5752.2A`-like and `A3010G`-like tokens; two insertion tokens at one
  place; an insertion moved past a listed substitution; B21's spellings, refused today.
  Each has its test in `tests/test_empop_notation.py`.
- **At the end of the build**, base (21e6e63) against the head, row by row on every field
  but provenance: the 2,534 rows on rcrs, rsrs, rcrs17 and mitoLeaf, the no-3107 file, the
  fixture, the 120 and the 130 rows. Expected: only the two `16183C 16183d` rows change,
  in `warnings`. Anything else is a finding.

## Existing tests that change

- `tests/test_adapters/test_hsd_shared_reference.py`, the row "lower case" (`73g a263g`),
  five tests: R22 pinned today's firm reading of two lower-case transitions. Under R-284
  they are unclear. The row becomes a firm one under `--notation phylotree` and an unclear
  one by default, both asserted.
- `tests/test_adapters/test_hsd.py::test_the_hsd_adapter_reads_no_reference_file` lists the
  adapter's parameters: `notation` is added.
- Documents and inventories held by tests: the warning tables of `README.md`,
  `docs/outputs.md` and the skill, the copied `--help`, the skill's parameters and adapter
  keywords, `tests/test_error_sites.py`, `tests/test_code_size.py` (the token pass goes in
  its own module, `evehap/adapters/hsd_notation.py`; `hsd.py` is 766 lines today).

## Order of commits

Each is one task-sized commit with its tests first; the xfails named are the strict xfails
of `tests/test_empop_notation.py` (N), `tests/test_empop_notation_option.py` (O) and
`tests/test_empop_notation_examples.py` (E) it turns green. Under the prototype the 106 of
commits 1 to 6 pass together, 607 passing tests stay green, and 127 xfails stay red; the
22 of commit 7 were not prototyped.

| # | Commit | Turns green |
|---|---|---|
| 0 | `docs/notation.md` with its anchors; the skill's page generated from it; the tests of the page | none (documents) |
| 1 | Tokens misread in silence: a base before the position, an insertion not numbered from 1, two insertion tokens at one place; the note gives the reason | N: `an_unreadable_form_*` for `A3010A`, `A3010G`, `5752.2A` (8) |
| 2 | An insertion is not moved past a listed position | N: `an_insertion_beside_a_substitution_*` (2); E: `the_line_lists_the_published_variants` for examples 1, 2, 13 on three backgrounds (9) |
| 3 | `AlleleObservation.other_states`: two tokens at one position, `HSD_TWO_BASES`, sentence G3, the hotspot rule, the unmoved deletion run | N: `two_bases_at_one_position_keep_the_variant` (4), `..._carry_a_warning` (6), `two_tokens_at_one_position_list_the_other` (1) |
| 4 | Lower case by the split rule, `HSD_LOWER_CASE`, sentence G1, a firm token beside an unclear one | N: `an_unclear_base_*` for `3010a`, `152c`, `5752.1a`, `249a` (13), `a_lower_case_transversion_carries_a_warning` (1), the two text tests (2) |
| 5 | `HSD_CAPITAL_D` and sentence G2 | N: `a_capital_d_carries_a_warning` (1) |
| 6 | `--notation`: the option, the two readings (with lower-case codes and the refused `d` range), provenance, the usage error, the documents, sentence G4 | O: all 59 |
| 7 | B21's spellings in the same table: `249-`, `A249-`, `249delA`, `A249del`, `-315.1C`, `315+C`, `309+CC`, `490insT`, `T152` | N: the rows of gaps 1, 2 and 4 (22) |

Commit 7 is B21's and is named for it. It comes before any release that has `--notation`
(the lead's decision from the review), and in this build it is the last commit, so the
branch never offers `--notation empop` to a release without it.

Commits 1 to 5 and 7 move calls only on the lines named above; each commit's message
states "N rows, M differ" for the sets of the table. Commit 6 changes no row of a run
without the option.

## What each xfail asserts, where no planted fault turns it green today

So that an implementation that is wrong cannot satisfy it:

| Test | Exact value | A wrong reading it rejects |
|---|---|---|
| `an_unclear_base_warns_as_the_source_says` for `3010a`, `152c`, `249a` | `warnings == ['HSD_LOWER_CASE']` | a mixed site by default (adds `AMBIGUOUS_BASE`: the challenger's plant left these three red for that reason) |
| the two text tests of `4763a` | today `'4763A' in` and `'EMPOP' in` the CLI's text. **To be tightened in commit 4, test first:** the whole sentence above, on one stderr line, once | a text that names the words and says something else |
| `the_warning_with_no_option_names_the_option` | today `'--notation' in` the text. **To be tightened in commit 6:** each of the three sentences ends as written above | as above |
| `the_option_is_refused_for_an_input_that_is_not_hsd` | today `'HSD' in` the message. **To be tightened in commit 6:** exit code 2 and the message above | a refusal after the tree is loaded, or with another exit code |
| the 59 `--notation` tests | the table in `TASKS.md` B23, "What each xfail that nothing in today's reader turns green will assert" | thirteen wrong variants of a stand-in, each leaving at least one red |

**To be added, test first, in the commit named; none exists yet:**

- commit 1: `5752.1A 5752.1C`, `5752.1A 5752.1AA` and `309.1CC 309.2C` in both orders
  (refused, the anchor unobserved, the same call in both orders, which is the motif's
  without the insertion); the reason in the note for each kind of refusal.
- commit 3: the five storage lines of "Tests added for the storage"; the claims of G3;
  the score when the tree knows both tokens, from a hand-worked weight (H2a5b
  with `249d 249G`, measured 0.944 here; the expected value is to be worked by hand from
  the weights file, not taken from this run); `152C 152T` lists no `152T`; three states at
  one position; `16183C 16183d` beside the hotspot rule; a profile with `other_states`
  read by the short path and in full gives the same answers.
- commit 4: `c299`; `309.1Cc`; a lower-case token outside 1-16569; `152C 152c`,
  `152c 152a` and `3010R 3010a` in both orders (unclear, the alleles joined).
- commit 6: what `--notation empop` reports for a lower-case base, for `d` and for a
  lower-case code (`152r`: A, G and a deletion); `16183g 16183t 16183d` in every order
  (one set of alleles); a range with `d` under `empop` (refused, every position
  unobserved); one and two workers give the same bytes with the option.
- at the end: 3,000 random contradictory lines in both orders under no option, `empop` and
  `phylotree`, on rcrs and mitoLeaf: 0 differ by order, no error row.

## Decisions from the review

None of draft 1's eleven questions goes to the owner. These are the lead's decisions from
the review and its challenge (2027-01-01), each with what settles it. They are not the
owner's words.

| # | Question | Decision | What settles it |
|---|---|---|---|
| 1 | Under `empop`, a lower-case base, `d` or `D` is a mixed site? | Yes | R-284 and R-292: unclear, as an IUPAC code is |
| 2 | Refuse `A3010G`? | Yes; the note gives the true reason | R-299 puts malformed tokens in scope; Haplogrep refuses it |
| 3 | List `152T` beside `152C`? | No; the note names it | What the owner chose was put to her as "score the variant token and ignore the contradiction, with a warning"; the rCRS base is no difference |
| 4 | Warn of the same token twice? | No | Not a contradiction |
| 5 | Exclude the hotspot only? | Yes | The existing rule; Haplogrep does the same |
| 6 | Sentences printed under `-q`? | Yes | The existing rule for warnings |
| 7 | Stop the insertion at a listed position? | Yes | R-299 puts this fix in scope; moving further is the alignment task |
| 8 | `notation=` in `options` only when given? | Yes | As `root` and `callable_bed` |
| 9 | Refuse a `d` range under `empop`? | Yes, every position unobserved | R-292: nothing guessed |
| 10 | A sentence for a moved indel? | Not now | It belongs to the alignment task; no code is right |
| 11 | "Not an EMPOP profile" at run time under `empop` only? | Yes, and G4 points to how to write one | R-287 |
| 12 | Ship `empop` while B21's spellings are refused? | No: they are built in the same table | B21 is "For 2.0.0 final" (R-153, R-162) |

**Told to the owner, 2027-01-01; she may reverse each:**

- Two different inserted bases at one place are refused aloud (Haplogrep 3.3.2 crashes on
  the file, so there is no call of its to match).
- `152C 152T` scores `152C`, and the warning names `152T`, which is not listed as a
  mutation: the rCRS base is no difference.
- `--notation empop` ships only together with B21's spellings (`249-`, `-315.1C`, `T152`),
  so B21's token forms are part of this build's table.

## Changes from draft 1

The 16 changes of the challenge, in its order, and one the lead added:

1. The other states are a field of `AlleleObservation`, not a dictionary on the profile;
   no comparator entry.
2. A deletion run that touches a contradicted position is not moved, in the reader and in
   `tree_spellings._allele`; a replaced observation with new alleles clears the field.
3. Tests for 1 and 2 ("Tests added for the storage").
4. Two firm insertion tokens at one index, or overlapping, are refused aloud.
5. A firm token beside an unclear one leaves the position unclear, the alleles joined.
6. Lower-case codes (`152r`) have a row; under `empop` their alleles include the deletion.
7. G3 is corrected, names the sample and its tokens, and is said once a sample; the
   meaning of `HSD_TWO_BASES` is corrected the same way; five claims.
8. G1 says what an inserted lower-case base means.
9. G4 names `d` and the inserted base, says what the lists leave out, and points to how
   to write an EMPOP profile; four claims.
10. G5 is taken out and left to the alignment task.
11. The anchor is `#d-and-d`.
12. The note for a refused token gives the reason.
13. A `d` range under `empop` is refused, with its test.
14. B21's spellings are commit 7, before any release with `--notation`.
15. The questions are replaced by the decisions above.
16. "Which calls move" says which files hold insertion tokens.
17. The guidance link names the tagged version's page, not `main` (the lead, with the
    challenge's finding that a link to `main` is dead in a release candidate).

## An indel the tree writes another way: the warning (gap 7, R-306)

Added 2027-01-01, after draft 2, for the owner's ruling R-306, "Warn only in 2.0.0": no
re-alignment in 2.0.0, but eveHap warns when an HSD line has a deletion or insertion in a
repeat region that the tree writes elsewhere; re-alignment is B25, a point release.

### What is and is not the case today

The reader already moves each deletion and insertion to its 3'-most place along the rCRS
(`248d` is read as `249d`, `5746.1A` as `5752.1A`), and `read_in_tree_notation` already
reads a sample's sequence in the tree's spelling where one cluster of the tree (an indel
and the tree states within 3 bases of it) spells it (`247d` as C1f's `247A 249d`). So an
indel that only slides along the rCRS loses nothing, and needs no warning. What is left is
a line whose tokens and the tree's are different events for the same bases, further apart
than a cluster: Bandelt 2008's `513d 514d` for M30a's `513A 523d 524d`, `310.1T` for
J2a1a1a's `311T 315.1C`, `151d 152.1C` for `151T 152C`, `16183d 16189C 16193.1C` for
`16183C 16189C`. No list of such pairs is kept: they are found from the sequence.

### The rule

It is decided when the sample is classified, where the tree is known, on the profile as
`read_in_tree_notation` leaves it, so that what is already read in the tree's spelling is
not warned of. Three things are known of a tree, and are made once a run:

- **its states:** every (position, state) some node carries, a deletion and an insertion
  included, from the states that spell each node's sequence and the keys it is scored by;
- **its local motifs:** for a window of positions, the set of states each node carries
  there (the reference's, none, is one of them);
- **its hotspots:** the polys the tree file leaves out (`315.1C`, `523d`, `16183C`, ...).

A line is looked at only if it has an **unknown indel**: a deleted position at which no
node and no hotspot has a deletion, or bases inserted after a position at which no node
and no hotspot has those bases inserted. A poly the tree writes without a definite state
counts as the tree's: `965.XC` (the rsrs tree's, for the default tree's `960.1C`) is any
number of C inserted after 965, and a bare position is any state there. A line written the
tree's way has none, so it is never looked at further, and most lines cost a set lookup
for each indel.

For each run of unknown indels, the **window** is 12 positions either side (the tree's
spelling of the AC repeat, `513A` with `523d 524d`, is 11 from `513d`; measured below).
The line's tokens in the window are X and the bases they give there are S. A **tree
spelling** Y of S is a set of tokens in the window that gives exactly S and is made of:

1. every state one node of the tree carries in the window (its local motif, whole), and
2. any of the tree's hotspots there, and
3. any of the line's own substitutions there (a private substitution stays what it is).

The warning is given when all of these hold:

- the window is one known sequence: every position of it is observed with one state, no
  insertion is unknown, and it does not hold the placeholder 3107. A position written with
  two tokens, an ambiguity code, a lower-case base that is unclear, a position outside the
  range: no warning;
- some Y exists, and **one** Y has the fewest differences (a substituted or deleted
  position and an inserted base each count one). Two spellings with the same count: no
  warning, since neither is "the tree's";
- Y keeps every token of X that is a state of the tree. So nothing the line gives the
  tree is given up by Y, and reading X can only have missed states, never gained them;
- Y is a spelling a tree would write: it holds a deletion of the hotspot list whole or
  not at all (`523d` with `524d`; the reader stores `524d` written alone as `525d`, and
  half a hotspot would make the sentence name `524d` to the line that wrote it), and no
  deleted position and inserted bases of it make one shorter indel together (`523d
  524.1AC` is the bases of `522.1C`, and nobody writes it so).

A node's states are kept at their 3'-most place in the rCRS, as the reader's are, so a
spelling of the tree is one the reader keeps: written on the line, it is read as itself.
(A check that read Y back through the reader was built and taken out: on the three bundled
trees and 17,000 lines with a planted indel it never decided.)

Then X less Y is what the sentence calls read, and Y less X what the tree writes. Y less X
can be empty: an insertion and a deletion that cancel (`312.1C 313d`, `315d 315.1C`,
`523d 524d 523.1A 523.2C`) are the sequence without them, and the tree writes nothing
there. There is then no spelling to name and no warning (the first build said "the same
bases as ." on such a line; found in review).

**The widest window.** Windows that touch are merged, so a line with an unknown indel
every few positions makes one window of any width, and the search goes one call deeper a
position: 60 cancelling pairs 20 positions apart were an error row (`RecursionError`)
where the base called H. A merged window of more than 200 positions is not judged. The
widest on the 1000 Genomes file and on the review's 5,294 shifted and hotspot lines is 40.

**Both directions** are covered by comparing bases, not positions: the tree's place may be
5' or 3' of the line's. **A deletion of several bases** is a run of unknown positions and
has one window. **An insertion** (`.1C`, `.1CT`) is unknown by its anchor and bases as
stored. **3107:** a window that holds it is left alone; `3107d` itself is a hotspot the
tree knows. **The origin:** a window is cut at 1 and at 16569 and does not wrap. **Gap
10:** the insertion the reader stopped before a listed position is judged where it is
stored, like any other. **A line that also lists the tree's spelling** (`513d 514d 513A`)
writes two tokens at 513: it is not one sequence, carries `HSD_TWO_BASES`, and gets no
second warning. Where the two spellings do not share a position (`310.1T 311T 315.1C`) the
line is another sequence, with three T, and is judged as that sequence.

### What is not warned of, and why that is right

- `H5'36` with `456.1T` (the fifth gap 7 row of `tests/empop_notation_forms.py`). The
  tree itself writes `456T 456.1T`, at R8b2, and the line written Huber's way (`455.1T
  456T`) is read as `456T 456.1T` already: the two spellings give the same row today. What
  that test waits for is the name of the insertion in `extra_mutations`. No mutation is
  lost and no call can be shallower, so a warning would be false.
- `309.1CT 310C` for `309.1C 315.1C`: the tree's spelling gives up `310C`, a state of the
  tree the line has. Which spelling is right depends on the sample's lineage, which is
  re-alignment. No warning.
- `16183d 16189C` for Huber's `16183C 16189C 16193d`, `56.1A` for `57A 60.1T`, `310.1T
  315.1C` for `311T 315.1C 315.2C`: no node of the bundled tree carries `16193d` with
  `16189C`, `57A`, or two C after 315, so the tree has no spelling to name. No warning.
- `310.1T` on a line that has none of J2a1a1a's other states in the window: the node's
  local motif is taken whole or not at all, and a spelling made of pieces of several
  nodes is not one the tree writes. (The first prototype allowed any of the tree's states
  and named `309d 310C 311T` for `315d` on 22 rows of the 1000 Genomes file.)
- A private indel that no tree spelling equals: nothing to say.

Silence where a warning might have been given is the safe side; B25 re-aligns these.

### The code and the sentence

`HSD_UNALIGNED_INDEL`, in the row's `warnings`; in `QC_WARNINGS`: "An insertion or
deletion of the HSD line is written another way than the tree writes the same bases; the
line is not re-aligned, so a mutation of the tree may go unmatched and the call be
shallower". It is given under `--notation` too: it is not a matter of convention.

G5, said once for each such place of a sample, after the sample's other notes, under `-q`
too; anchor `#unaligned-indels`:

"sample S: READ is read where the tree writes the same bases as TREE. eveHap does not
re-align an HSD line to the tree's spelling, so EFFECT. See PAGE#unaligned-indels"

- READ is X less Y and TREE is Y less X, as HSD tokens in position order (`513d 514d`,
  `311T 315.1C`; bases inserted at one place as one token, `309.1CT`).
- EFFECT, where TREE holds a state of a node: "nothing matches the tree's STATES; if the
  sample's haplogroup has a mutation in these bases, the call may be shallower", STATES
  being those states (`513A`).
- EFFECT, where TREE is hotspots only (`16183d 16189C 16193.1C`, whose tree spelling is the
  hotspot `16183C`): "the row does not leave out TREE as a hotspot". No node's state is
  unmatched there, so the call is not said to be at risk.

"If the sample's haplogroup has a mutation in these bases" is the condition the review
measured: on 676 warned lines whose true call is known, 168 lose the call, all to a
shallower one, and on each of the 168 the true haplogroup has a mutation within the bases
named. Most warned lines have none and keep their call: HG01842 of the 1000 Genomes file
writes `513d 514d` and is F1a1a either way (written `513A 523d 524d` its score is 0.959,
not 0.968, since `513A` is not F1a1a's). The condition is not "if the sample's branch has
STATES": the spelling named is the tree's shortest, which may be another lineage's.
M5b2b1 written `464.1A 464C` is called M5b2b, and the warning names `459.1C`, where
M5b2b1 itself has `455.1T 460C`. Nor does the warning fire only when the named state is at
or below the call: that would silence HG01842, the hotspot lines and that M5b2b1 line, and
R-306 asks for a warning when the tree writes the indel elsewhere. The first build said
"and the call may be shallower" with no condition, which was true and misleading.

### Where it sits, and the cost

- `evehap/core/unaligned.py`: the tree's states, local motifs and hotspots (made once a
  classifier, as the clusters are), and the search in a window. No adapter is imported.
- `evehap/adapters/hsd_unaligned.py`: which rows are looked at (the row's deletions and
  insertions against the tree's states) and the sentence. Called by `inputs._classified`
  for an HSD profile after the call, so the CLI, `evehap.classify` and every worker give
  the code; a worker's sentence is replayed by the parent in row order, as its other
  lines are.
- The call is made before and without it, so no row's haplogroup, score or list moves
  while the search returns. That it always returns is the cap's doing: before it, a line
  of many cancelling pairs became an error row. `inputs._classified` does not catch an
  error of the search; the tests hold 60 and 500 pairs to the base's call.
- The answer for a window is kept by its tokens, so rows that write the same indel the
  same way are searched once.

### Tests, first

`tests/test_hsd_unaligned.py`, through the CLI on the bundled tree: each of the four lines
above carries the code and its sentence names READ and TREE (TREE from the published
alignment, the row's `sequence_tokens`); `spelled` shows the two spellings are the same
bases; the lines written the tree's way, H5'36's, a 1000 Genomes line and every motif of a
slice of the tree carry no code; the tokens in another order give the same row and
sentence; `rsrs`, `rcrs17` and mitoLeaf; one and two workers give the same bytes; the TSV
header and JSON keys are unchanged. The gap 7 rows stay strict xfails for the call, now
naming B25, and their `warnings` expectation (none but a hotspot's, once re-aligned)
joins them.

### Measured (hsd-unaligned-warning, 2027-01-01)

- The 1000 Genomes HSD file, 2,534 rows, base 2937688 against the branch, by the CLI on
  `rcrs`, `rsrs`, `rcrs17` and mitoLeaf: 1 row gains the code on each tree (HG01842, `513d
  514d`), and no other field of any row differs. The file has no insertion token at all,
  so this count says nothing of insertions; the planted lines below do. 52 rows have an unknown indel and are
  looked at; 51 have no spelling of the tree's to name.
- Every motif of the tree written the tree's way (`tests.truth`): `rcrs` 6,380 lines, 0
  warned; `rsrs` 5,435, 0. The `rcrs` motifs read on `rcrs17`: 1, L0d2b1b*, whose
  `16262d` that tree writes `16257d`, which is the case the warning is for.
- A random indel of one or two bases planted in a random motif, about 11,400 lines a
  tree: 11 warned on `rcrs`, 6 on `rsrs`, 12 on `rcrs17`. Each is the same bases as the
  spelling named, by applying both to the rCRS with code that shares nothing with the
  rule (`16187.1T` for `16188T 16193.1C`, `73d` beside `72G` for `71d 73G`, `247d` beside
  `250C` for `247A 249d`).
- Cost on that file: the tree's index is made in 0.03 s, once; the rows are looked at in
  0.02 s together. Reading the rows alone is 1.09 s against 1.07 s (the deleted positions
  are noted for each row), and the whole run is within its own spread: seven runs each,
  taken in turn on a laptop in use, have a median CPU time of 9.91 s at the base and
  9.90 s on the branch.
- What it misses (the combined review, 2027-01-02): each of the 263 indels new on a branch
  of `rcrs`, moved to every other placement within 30 positions that gives the same bases.
  No more differences than the tree's spelling: 0 warned, 1,183 silent with the same call,
  4 silent with another. Up to 2 more differences: 299, 2,450, 57. Motifs with a hotspot
  length variant added: 377, 2,066, 45. The 4 are B4d3 and R24 with `16184d 16186T` or
  `16185d 16186T` for `16185T 16193d`, whose tree spelling gives up `16186T`; `568.1T` on
  V27 is called V with no code. The page says so; the widening is B25's.
- The same, run again with B23 on the depth rule (A42; empop-notation-stack,
  2027-01-02): 0, 1,187, 0; then 299, 2,475, 32; then 377, 2,083, 28. B4d3 and R24 keep
  their call as complete sequences, so none of the 1,187 loses it; the page gives these
  counts. Of the warned lines, 73 of the 299 and 37 of the 377 lose their call.
