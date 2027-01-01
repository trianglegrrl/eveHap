# HSD notation: lower case, `D`, two tokens at one position, `--notation`: design

Draft 1, 2027-01-01. Not reviewed, not approved. No package code is written. For `TASKS.md`
B23 (and B21, whose gap 3 this takes in). Written against `differs-only` at 21e6e63, so with
R22 (the HSD reader shares the reference's observations), R20 (a profile is read where it
differs) and R27/R28 (`--workers` for HSD rows) in place.

The numbers below were measured on a laptop with a prototype kept in scratch
(`/tmp/empop-notation/proto`, a copy of the tree with a patch of about 700 lines). The
prototype is evidence for this note, not the implementation: it is not committed and is
not the code to merge.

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

Out, each its own design or task: the alignment of the length-variant regions (gap 6 with
A38 and A39, and gap 7, an HSD line re-aligned); the spellings refused aloud today (`249-`,
`-315.1C`, `315+C`, `T152`: gaps 1, 2 and 4, B21). The token pass below is one table, so
B21's spellings are rows added to it, not a second parser.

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
| `249d` | a deletion | a deletion | the code D in lower case: a mixed site, not scored (question 1) |
| `8281-8289d` | a deletion of the range | the same | refused aloud: a range with `d` is not EMPOP's notation (question 9; the prototype reads a deletion here) |
| `249D` | a deletion, `HSD_CAPITAL_D` | a deletion | A, G or T: a mixed site (249: A, G, T), not scored |
| `249DEL`, `249del` | a deletion | a deletion | a deletion |
| `152C 152T`, `152C 152A` in either order | both kept (below), `HSD_TWO_BASES` | the same | the same |
| `152C 152d` in either order | both kept, `HSD_TWO_BASES` | the same | the mixture it spells: a mixed site, `C` and a deletion, not scored |
| `152C 152Y` | a mixed site, `AMBIGUOUS_BASE` (today's rule, `_beside_calls`; unchanged) | the same | the same |
| `A3010A`, `A3010G`: the base before the position is not `ref` | refused aloud (`HSD_SKIPPED_POLYS`), the position not observed | the same | the same |
| `G3010G`: `ref` before the position, `ref` after | `ref` (today's reading; unchanged) | the same | the same |
| `5752.2A` with no `5752.1`: not numbered from 1, or with a gap | refused aloud, the anchor not observed | the same | the same |

Under `phylotree` the convention warnings (`HSD_LOWER_CASE`, `HSD_CAPITAL_D`) are silent;
`HSD_TWO_BASES` stays, since a contradicting pair is not a matter of convention (lead,
2027-01-01, following from R-292 and R-293). Under `phylotree` a lower-case transition and
insertion are firm too, which follows from R-292 as the lead put it to the owner ("the
PhyloTree reading applies throughout, with no warning"), not from words of hers.

A lower-case base that is unclear by default is marked unobserved, as `N` is, and is not
reported as a mixed site: by default eveHap does not know that a mixture was meant. How
`--notation empop` reports one is question 1.

## Two tokens at one position

### What is pinned

Haplogrep 3.3.2 keeps every token of the line. The one the tree knows is scored, the other
is listed as a private mutation, and the order does not matter (`TASKS.md` B23, "Two tokens
at one position, measured"). The tests pin `H+152` for `152C` beside `152T`, `152A` or
`152d` in both orders, the warning, and the other token in `extra_mutations`.

### How it is held

A profile has one observation a position, and the reader does not know the tree. So the
reader does not choose. It keeps both, and the tree chooses when the sample is scored:

- `AlleleProfile.other_states: dict[int, tuple[str, ...]]` (`also_written` in the
  prototype), empty for every profile but these. The position's observation is the first
  of the written states by a fixed rank, and `other_states` holds the rest in rank order.
  The rank is: a base before a deletion, a
  base that is not `ref` before `ref`, then A, C, G, T. It decides only which state is the
  observation, so that the profile is the same whatever the order of the tokens; it does
  not decide the score.
- **Scoring reads a set.** A state the tree expects at that position is carried if it is
  the observation's or one of `other_states`. That is one block in `state_answers`, after
  the observations are read and before the insertions, and the same test in
  `KulczynskiScorer._carries_state` for the back-off, which asks a state at a time.
- **The sample's variants** (`AlleleProfile.get_variants`, `profile_facts`) include each
  other state that is not `ref`. So it has its weight in the sample, and it is listed in
  `extra_mutations` when the call does not expect it, by the code that lists any private
  variant.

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
  not listed in `extra_mutations`: eveHap lists no reference base anywhere (question 3).
- **The same token twice** (`152C 152C`): one observation, no warning. Haplogrep lowers its
  quality to 0.9916 for it; that is not copied (question 4).
- **Three states** at one position are held the same way.
- **A deletion that is an other state** is not moved 3' with its run: it is at a position
  the line contradicts itself on, and stays where it is written.

### What else reads a profile

- `AlleleProfile.copy_with` copies every attribute, so a filtered or translated profile
  keeps `other_states`.
- **The hotspot rule** (`exclude_hotspots`) removes a hotspot poly, "not its position". Two
  rows of a real file write `16183C 16183d`: the hotspot `16183C` is removed and `16183d`
  stays as the position's observation, which is what the row gives today. Without this the
  prototype raised `KeyError` on those rows (question 5).
- **The readers' comparators** (`fasta_engines.ATTRIBUTES`, and the VCF one that uses it)
  refuse a profile attribute they do not know: `other_states` is added there, and to the
  Python API page of the skill.
- No other reader sets it: FASTA, VCF, BAM and array profiles have one state a position.

## Tokens misread in silence today

- **A base before the position** must be the rCRS base. `A3010G` (rCRS `G`) is refused
  aloud and 3010 is not observed; today the `A` is taken as the reference and `3010G` is
  listed as a variant. The check runs only for a token that has a base before the
  position. A line written against another reference is then refused token by token, with
  the existing note naming each token, where today it is misread (question 2).
- **An insertion is numbered from 1 without a gap.** `5752.2A` alone is refused aloud and
  5752 is not observed; today it is read as `5752.1A`, and H40's motif with it is called
  `H40a`. The check is one dictionary test for a row whose insertions are each a single
  `.1` token, and a sort of the indices otherwise.

Both use `HSD_SKIPPED_POLYS` and its note. No new code.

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
  (question 7).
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
| `HSD_TWO_BASES` | Two different tokens at one position of the HSD line were both kept: the one the tree knows is scored, the other is listed as private |

## The guidance in the output

Where eveHap's reading depends on the convention, the output says what was read, what the
other convention means by it, and where to read more.

**Where.** Three places, and only the second is new text at run time:

1. The code, in the `warnings` column of each row that earns it (TSV and JSON). This is
   the machine-readable part. No column, no JSON key and no prose is added to a row.
2. One sentence on stderr for each case, once a file, never once a row, as
   `  Warning: FILE: SENTENCE`. stdout and the files written are the same bytes with and
   without it.
3. `docs/notation.md`, one section for each case, which quotes the sentence word for word.
   Each sentence ends with the link to its section.

**The link.** `https://github.com/trianglegrrl/eveHap/blob/main/docs/notation.md#ANCHOR`:
the default branch, so the link in a released version keeps working; the anchors are
never renamed once released (a test lists them). The skill's `empop-notation.md` is
generated from the page, so the text is also in the installed package for a reader with
no network (plan step 11 in `TASKS.md`).

**The sentences.** PAGE stands for the link above without its anchor.

| Case | Code | When it is said | Anchor |
|---|---|---|---|
| G1 | `HSD_LOWER_CASE` | no `--notation`; a line has a lower-case base | `#lower-case` |
| G2 | `HSD_CAPITAL_D` | no `--notation`; a line has a capital `D` after a position | `#d-and-D` |
| G3 | `HSD_TWO_BASES` | always; a line writes two different tokens at one position (under `empop` not a base beside a deletion, which is a mixture there, R-293) | `#two-tokens` |
| G4 | none | `--notation empop`; once a file | `#empop` |
| G5 | none | a line writes an indel at another place than eveHap stores and lists it | `#length-variants` |

- G1: "a lower-case base is read by eveHap's default: the rCRS base, a transition from it
  or an inserted base in lower case is unclear and not scored (EMPOP writes a mixture with
  a deletion so); a lower-case transversion is read as the firm base PhyloTree writes so
  (as 4763a is 4763A), where EMPOP means a mixture with a deletion. --notation phylotree or
  --notation empop reads the whole file one way. See PAGE#lower-case"
- G2: "a capital D after a position is read as a deletion, as Haplogrep reads it; in ISFG
  and EMPOP notation D is A, G or T. --notation phylotree or --notation empop reads the
  whole file one way. See PAGE#d-and-D"
- G3: "two different tokens at one position: both are kept, as Haplogrep 3 keeps them; the
  one the tree knows is scored and the other is listed as private. Write one token a
  position, or an IUPAC code for a mixture. See PAGE#two-tokens"
- G4: "read as ISFG and EMPOP notation: a lower-case base is a mixture with a deletion and
  D is A, G or T, each a mixed site that is not scored. The output is written as Haplogrep
  writes it and is not an EMPOP profile: its lists leave out 16519C and the length variants
  PhyloTree does not use. See PAGE#empop"
- G5: "an insertion or deletion in a repeat is stored and listed at its 3'-most place on
  the rCRS, where PhyloTree and the ISFG rule put it, not where the line writes it (as
  309-310d is 310-311d). See PAGE#length-variants"

Under `--notation phylotree` G1 and G2 are not said (R-292: "no warning") and nothing
replaces them: the `options` column records the notation.

G5 is new in this draft and is question 10. It is rare in files written as the tree
writes: 1 of the 2,534 rows of the 1000 Genomes file, none of the 120 of Haplogrep's
example file, none of the 130 of the other set. It has no code, because nothing about the
call is in doubt; with a code, that one row's `warnings` would change. Its text waits for
the alignment design (gap 6), which decides the places; it is built with that task.

"The output is not an EMPOP profile" is said at run time only by G4, when the user has
named EMPOP. Otherwise it is in `--help` of `--notation`, `docs/outputs.md` and the page
(question 11). Saying it on every run would be a warning every file earns.

**Each sentence is tied to a test and to the page.** The sentences live in one table in
`evehap/adapters/hsd_notation.py`: code, sentence, anchor, and the claim as data (a token,
a node of the bundled tree, and the field and value the sentence promises). The tests, in
`tests/test_notation_guidance.py`, written first:

| Test | Asserts | A wrong build it rejects |
|---|---|---|
| the sentence is said | the whole sentence, on one stderr line after `  Warning: FILE: ` | a text that has the words and says something else |
| the claim holds | each claim run through the CLI: G1 `152c` on H is `H`, 152 not covered, and `4763a` on H1 is `H1am`; G2 `249D` on H2a5b is `H2a5b1`; G3 `152C 152A` on H is `H+152` with `152A` in `extra_mutations`; G4 `249D` on H2a5b under `empop` is `H2a5b` with 249 a mixed site of A, G, T; G5 the stored token | a reader that stops doing what the text says |
| every entry has a claim | no entry of the table is without one | a sentence nothing checks |
| once a file | 3 rows that earn G1 in a file of 2,534: one line on stderr | a line a row |
| the same on any worker count | `--workers 1` and `2`: stdout, the TSV, the JSON and stderr are the same bytes | a note said in a worker |
| machine output is stable | the TSV header and the JSON keys are those of the base; rows differ only in `warnings` | a new column or key |
| the page has the sentence | under the entry's anchor, `docs/notation.md` holds the sentence word for word | page and program drifting apart |
| the anchors are the released ones | the set of anchors equals a list in the test | a renamed anchor breaking old links |
| the skill copy is the page | the generated `evehap/skill/empop-notation.md` is what the script writes from the page | two texts |
| `-q` | the sentences are printed under `-q` (question 6) | |

The expected values are from the tree and from Haplogrep 3.3.2's recorded calls
(`TASKS.md` B23), not from the program's own output.

G1 names a token only as an example. To name the row's tokens, as the
note of `HSD_SKIPPED_POLYS` does, would print a line a row; these say it once.

- **Once a file, the same on any worker count.** The sentence is a note of the sample
  (`SampleProfile.notes`), with the file's name and no sample's. The parent process prints
  each distinct note of a file once, in row order (`_warn_once`), for one worker and for
  many (R28's `_unit_rows`). Measured: 2,534 rows with three lower-case rows far apart,
  `--workers 1` and `--workers 2`: the TSV, the JSON and stderr are the same bytes, and the
  lower-case sentence is printed once.
- **`-q`:** the sentences are printed under `-q`, as every warning is today ("errors and
  warnings are still printed"). Plan step 11 in `TASKS.md` said otherwise and is corrected
  (question 6).
- **The rows do not change shape.** The codes go in the `warnings` column. No column and no
  JSON key is added.

## With R22, R20 and R28

- **R22, the shared reference observations.** Nothing of the shared dictionary is touched.
  A row's own observations are, as now, its listed variants. A position made unclear is
  left out of the row's dictionary; a refused anchor likewise.
- **R20, reading a profile where it differs.** `differences` finds a row's own positions by
  identity against the shared dictionary, and that stays right:
  - a position with two tokens has an observation of the row's own, so it is among `own`;
    its other states are read from `other_states` after the short path, by position;
  - an unclear position is absent from the row, so it is among `absent`;
  - a firm lower-case transversion is an ordinary variant;
  - a lower-case or refused insertion changes no observation.

  **No token makes a row leave the short path.** The rows read in full are the ones read
  in full today (a fragment, a row with no range). `other_states` is not a record of where
  the profile differs, which R20 decided not to keep: it is what the line says at a
  position, and is read by position whichever path is taken. The proof set of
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
5. One truth test of `other_states` for each profile scored.

Measured on the laptop, `/tmp/hsd-speed/kg2534.hsd`, 2,534 rows, one core:

| | Base (21e6e63 with the tests) | Prototype |
|---|---|---|
| Reading the rows only, median of 7, three runs | 1.100, 1.111, 1.117 s | 1.129, 1.147, 1.127 s |
| The whole `classify` run, five runs | 10.4, 9.9, 9.8, 10.1, 10.1 s | 10.5, 10.0, 10.0, 10.1, 9.9 s |

Reading is about 0.02 to 0.03 s slower for the file, some 10 microseconds a row; the whole
run differs by less than its own spread. The VM figure (19.88 s on one core against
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
- The repository has no other HSD set: the validation sets are FASTA, VCF and BAM. The
  fast tier, run on the prototype, has 8,796 tests that pass unchanged and 23 that fail.
  Five of the 23 are a change of behaviour (next section); 18 are the documents, the help
  and the inventories the new codes and the option must be added to.
- **Calls that move by design**, none met in those sets: a line with a lower-case
  transition or insertion (today firm); a pair at one position where the last token or the
  deletion won; `5752.2A`-like and `A3010G`-like tokens; an insertion moved past a listed
  substitution. Each has its test in `tests/test_empop_notation.py`.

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
`tests/test_empop_notation_examples.py` (E) it turns green. Under the prototype all 106
pass together, 607 passing tests stay green, and 127 xfails stay red (gaps 1, 2, 4, 6, 7).

| # | Commit | Turns green |
|---|---|---|
| 0 | `docs/notation.md` with its anchors; the skill's page generated from it; the tests of the page | none (documents) |
| 1 | Tokens misread in silence: a base before the position, an insertion not numbered from 1 | N: `an_unreadable_form_*` for `A3010A`, `A3010G`, `5752.2A` (8) |
| 2 | An insertion is not moved past a listed position | N: `an_insertion_beside_a_substitution_*` (2); E: `the_line_lists_the_published_variants` for examples 1, 2, 13 on three backgrounds (9) |
| 3 | `other_states`: two tokens at one position, `HSD_TWO_BASES`, the hotspot rule, the comparators | N: `two_bases_at_one_position_keep_the_variant` (4), `..._carry_a_warning` (6), `two_tokens_at_one_position_list_the_other` (1) |
| 4 | Lower case by the split rule, `HSD_LOWER_CASE`, its sentence | N: `an_unclear_base_*` for `3010a`, `152c`, `5752.1a`, `249a` (13), `a_lower_case_transversion_carries_a_warning` (1), the two text tests (2) |
| 5 | `HSD_CAPITAL_D` and its sentence | N: `a_capital_d_carries_a_warning` (1) |
| 6 | `--notation`: the option, the two readings, provenance, the usage error, the documents, sentence G4 | O: all 59 |

Commits 3, 4 and 5 each add their sentence (G3, G1, G2) to the table with its claim and
its section of the page. G5 comes with the alignment task.

Commits 1 and 2 move calls only on the lines named above; 3 to 5 as well; each commit's
message states "N rows, M differ" for the five sets of the table. Commit 6 changes no row
of a run without the option.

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

- commit 3: the score when the tree knows both tokens, from a hand-worked weight (H2a5b
  with `249d 249G`, measured 0.944 here; the expected value is to be worked by hand from
  the weights file, not taken from this run); `152C 152T` lists no `152T`; three states at
  one position; `16183C 16183d` beside the hotspot rule; a profile with `other_states`
  read by the short path and in full gives the same answers.
- commit 4: `c299`; `309.1Cc`; a lower-case token outside 1-16569.
- commit 6: what `--notation empop` reports for a lower-case base and for `d` (question 1);
  a range with `d` under `empop`; one and two workers give the same bytes with the option.

## Open questions for the owner

1. **Under `--notation empop`, how is a lower-case base, `d` or `D` reported?**
   Recommended: as a mixed site, like any IUPAC code today: listed in `mixed_sites` with
   its alleles (for `152c`: C and a deletion; for `249D`: A, G, T), `AMBIGUOUS_BASE`, not
   scored. The other choice is unobserved with no list, as the default does. The tests pin
   `249D` as A, G or T and the rest as not covered and not scored; the prototype reports
   each as a mixed site. An inserted base in lower case gets no code under `empop`.
2. **A base before the position that is not the rCRS base (`A3010G`): refuse aloud?**
   Recommended: yes. It is either a typing error or a line written against another
   reference, and a wrong base read in silence is the worst outcome.
3. **The rCRS base beside a variant (`152C 152T`): list `152T` as Haplogrep does?**
   Recommended: no. eveHap lists no reference base in any list; the warning says the
   position was written twice.
4. **The same token twice (`152C 152C`): warn?** Recommended: no. It is not a
   contradiction. Haplogrep's lower quality for it is an accident of counting.
5. **A hotspot beside another token (`16183C 16183d`, met in real rows): exclude the
   hotspot only?** Recommended: yes; the other token stays, as the rule says "the exact
   polys, not their positions".
6. **The sentences under `-q`: printed?** Recommended: yes, as every warning is today.
7. **An insertion beside a substitution: stop at the listed position, and leave moving it
   further along the sample to the re-alignment task?** Recommended: yes.
8. **`notation=` in `options` only when the option is given?** Recommended: yes, as `root`
   and `callable_bed`.
9. **A range with `d` (`8281-8289d`) under `--notation empop`: refuse aloud?** Recommended:
   yes. EMPOP writes no range, so the line is not in the notation the option names, and
   R-292 says nothing is guessed under it.
10. **A sentence for an indel stored at another place than written (G5), with no code?**
    Recommended: yes to the sentence, once a file, and no code. It waits for the alignment
    design.
11. **"The output is not an EMPOP profile": said at run time only under `--notation
    empop`, and otherwise in the help and the documents?** Recommended: yes.
