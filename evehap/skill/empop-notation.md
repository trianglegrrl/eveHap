# EMPOP and ISFG notation for mtDNA haplotypes

How forensic mtDNA haplotypes are written (the ISFG guidelines, as EMPOP applies them), and
what eveHap and Haplogrep 3 do with each form today. Read it before writing an HSD line from
an EMPOP profile, or before pasting eveHap's output into EMPOP.

**eveHap's HSD reader follows Haplogrep's notation, not EMPOP's, and the two disagree on the
letter `d` and on lower case. eveHap's output is not an EMPOP profile.** The table under "What
eveHap and Haplogrep 3 do" says which forms are read, refused or misread; "Converting" says what
to rewrite.

## Sources

| Key | Source |
|-----|--------|
| ISFG | Parson W et al. DNA Commission of the ISFG: revised and extended guidelines for mitochondrial DNA typing. Forensic Sci Int Genet 2014;13:134-142. Section 3.2 and recommendations 7 to 11 and 16. Not open access. |
| EMPOP | The EMPOP manual, <https://empop-use.readthedocs.io/en/latest/using_empop/> (sections "Ranges", "Mitotype", "Match type", "Disregard InDels" and 4.4, "Neighbors") and <https://empop-use.readthedocs.io/en/latest/tools/> (6.2, EMPcheck). Read 2027-01-01, EMPOP v4/R15. |
| EMP | EMPOP's example file `AUT273_spec.emp` and `EMPOPformatdescription.pdf`, linked from <https://empop.online/downloads>. |
| SWGDAM | SWGDAM Interpretation Guidelines for Mitochondrial DNA Analysis by Forensic DNA Testing Laboratories, approved September 9, 2024, section 4 (<https://www.swgdam.org/_files/ugd/4344b0_9784320e1188491fbdd0dbf040ca69ae.pdf>), and the numbered nomenclature examples of its Supplemental Information (<https://swgdam.org/_files/ugd/4344b0_746ea923d6f74ea595ae0264e2d8c4a9.pdf>). Read 2027-01-01. |
| Bandelt 2008 | Bandelt H-J, Parson W. Consistent treatment of length variants in the human mtDNA control region: a reappraisal. Int J Legal Med 2008;122:11-21, doi:10.1007/s00414-006-0151-5. The source of the three alignment guidelines (p. 18) that ISFG takes over. Not open access. |
| SAM 2 | Huber N, Parson W, Dür A. Next generation database search algorithm for forensic mitogenome analyses. Forensic Sci Int Genet 2018;37:204-214: EMPOP's search and alignment engine. Read as the accepted manuscript; its sections "Terms and nomenclature" (2.1), "Symbols and matching" (2.2) and the updated conventions under 3.1, Tables 1 and 2. |
| SAM | Röck A et al. 2011, the string search EMPOP used before SAM 2, <https://pmc.ncbi.nlm.nih.gov/articles/PMC3064999/>. |
| Dür 2021 | Dür A, Huber N, Parson W. Int J Mol Sci 2021;22:5747, doi:10.3390/ijms22115747, its alignment examples and section 3.2. |
| Dür 2022 | Dür A et al. Comput Struct Biotechnol J 2022;20:3630-3638, section 2.1. |
| Huber 2025 | Huber N et al. mitoLEAF. NAR Genom Bioinform 2025;7:lqaf079, doi:10.1093/nargab/lqaf079. |

Parson and Dür 2007 (Forensic Sci Int Genet 1:88-92), the paper that introduced EMPOP, was
read too: it states no notation rule. Every rule below is cited from a source read in the
original; none rests on a secondary account.

## The rules

A haplotype is the list of its differences from the rCRS (NC_012920, 16,569 positions),
with the range that was sequenced (ISFG recommendation 7). A position inside the range that
is not listed is the rCRS base (EMPOP Ranges).

### Substitutions

| Rule | Example | Source |
|------|---------|--------|
| Position, then the base observed. | `73G` | ISFG 3.2 |
| The rCRS base may be written before the position. EMPOP requires it to be the rCRS base at that position. | `A73G` | ISFG 3.2 (`A73G G247A`); EMPOP Mitotype |
| A base written before the position with nothing after is the rCRS base at that position: no difference. | `T152` | ISFG 3.2; SAM 2 2.1 |

### Mixtures (point heteroplasmy)

| Rule | Example | Source |
|------|---------|--------|
| A mixture of bases is one capital IUPAC code: R (A, G), Y (C, T), S (C, G), W (A, T), K (G, T), M (A, C), B (C, G, T), D (A, G, T), H (A, C, T), V (A, C, G). | `152Y`, `T152Y` | ISFG recommendation 8; SWGDAM supplement |
| `N` only when all four bases are seen, or no base can be called. | `16519N` | ISFG recommendation 8 |
| Never two tokens, a slash or a bracket: one code per position. | not `152C 152T`, not `3010A/G` | ISFG recommendation 8 |
| A lower-case letter is a mixture of that base (or code) and a deletion. | `152c`: 152C and 152del. `249a`: A and a deletion at 249. `249g`: 249G and 249del | ISFG 3.2; EMPOP Mitotype; SWGDAM supplement; SAM 2 2.1 |
| The same before the position, for the rCRS base mixed with a deletion. | `c299` | ISFG Fig. 1 |
| EMPOP's search matches a code to each base it holds (`152Y` matches `T152` and `152C`) unless "literal match" is chosen. | | EMPOP Match type |

Lower case therefore never means "the same base, typed in lower case". PhyloTree uses lower
case for a transversion (`16318t`) and mitoLEAF stopped doing so for this reason (Huber 2025,
p. 4). In a motif, `315.1c` is "C or nothing" (Dür 2021, 3.2; Dür 2022, 2.1).

### Insertions

| Rule | Example | Source |
|------|---------|--------|
| The position before the insertion, a point, the number of the inserted base, the base. | `315.1C` | ISFG 3.2; SWGDAM 4.5 |
| One token for each inserted base, numbered from 1; none may be left out. | `309.1C 309.2C`; `573.1C 573.2C 573.3C`; `524.1A 524.2C` | EMPOP Mitotype; EMP |
| A `-` may stand before it, for the rCRS having nothing there. | `-315.1C` | ISFG 3.2; EMPOP Mitotype |
| EMPOP's query also takes `+` and the inserted bases; `ins` is another spelling in the literature. | `315+C`, `309+CC`; `490+T`, `490insT` for `490.1T` | EMPOP Mitotype; SAM 2 2.1 |
| A lower-case inserted base: molecules with and without the insertion. | `315.1c` | ISFG 3.2 |
| `.X` (an unknown number of inserted bases, `573.XC`) is PhyloTree's notation for a branch. No source above uses it for a sample. | | |
| `309.1CC` (all the bases on one token) is Haplogrep's spelling; EMPOP does not list it. | | |

### Deletions

| Rule | Example | Source |
|------|---------|--------|
| The position, then `DEL`, `del` or `-`. EMPOP reads `del` in any case. | `249DEL`, `249del`, `249Del`, `249-` | ISFG recommendation 8; EMPOP Mitotype; SWGDAM 4.6 |
| **Not `d` or `D`:** `D` is the IUPAC code for A, G or T, and `d` is that mixture with a deletion. Older papers and many files do write `523d 524d` (Bandelt 2008 itself; PhyloTree; Haplogrep), and some GenBank records use `D` or `d` for a gap. SAM 2 lists both letters among its ambiguous symbols (2.2) and reads the `d` of one GenBank record, HM238207.1, as a deletion (2.1); mitoLEAF converts a capital `D` in a record to a gap, and no lower-case `d`. | not `249d`, not `249D` | ISFG 3.2; EMPOP Mitotype; SAM 2 2.1 and 2.2; Huber 2025, Materials and methods |
| The rCRS base may be written before the position, or the deleted base after `del`. | `A249DEL`, `A249del`, `A249-`, `249delA` | ISFG 3.2; EMPOP Mitotype |
| One token for each deleted position. No source above writes a range. | `523DEL 524DEL`; `290DEL 291DEL`; `8281DEL 8282DEL 8283DEL 8284DEL 8285DEL 8286DEL 8287DEL 8288DEL 8289DEL` | EMP; SWGDAM example 36 |

`523- 524-`, `290- 291-` and `8281- 8282- 8283- 8284- 8285- 8286- 8287- 8288- 8289-` are
the same deletions with `-`. `8281-8289d` and `8281-8289del` are ranges, which only
Haplogrep (the first) and eveHap (both) read. EMPOP's manual describes the 9-bp deletion as
lying between 8281 and 8290; SWGDAM example 36 writes 8281 to 8289, as here.

### Where an indel is written: 3' and phylogenetic alignment

One sequence can be written several ways. The rules are Bandelt 2008's (p. 18), which
replaced the older "fewest differences" rules; ISFG 3.2 takes them over, without Bandelt's
clause on later C to T changes in the C tracts and with a softer rule for the A tract before
16184, and SWGDAM 4.2 and 4.4 agree:

1. **Phylogenetic rule.** Write the differences the phylogeny knows, even when another
   alignment has fewer. `247d` alone is the same sequence as `247A 249DEL`; the second is
   right, because 249DEL is the known deletion (ISFG Table 1; SWGDAM example 25).
2. **C tracts.** The long C tracts are always written with `16189C` and `310C`, never as a
   deleted T. Length changes of the A tract before 16184 are written as transversions
   (`16183C`, `16182C 16183C`), not as `16183d` with an insertion.
3. **Indels go 3'.** In a run or repeat an indel is written at the last position it can
   take: `309.1C` not `302.1C`; `249DEL` not `248d`; `44.1C` not `42.1C` (SAM).

| Region | rCRS | Written | Not | Source |
|--------|------|---------|-----|--------|
| 303-315, HVS-II C tract (7 C, T at 310, 5 C) | `CCCCCCCTCCCCC` | `309.1C`, `309.1C 309.2C` for Cs before the T; `315.1C` for a C after it (in almost every sequence; not length heteroplasmy). 8 C, T, 6 C is `309.1C 315.1C` | `309.1CT 310C`; `310.1C` for `315.1C` | ISFG 3.2; EMPOP Disregard InDels; Dür 2021, alignment examples |
| the same, T at 310 lost | | `310C`, with `315DEL` or `315.1C` for the length (12 C: `310C 315DEL`) | `310d` | SWGDAM 4.2 (HVII), example 27 |
| 16184-16193, HVS-I C tract (5 C, T at 16189, 4 C) | `CCCCCTCCCC` | `16189C` when the T is lost; length after it as `16193.1C`, `16193.1C 16193.2C` or `16193DEL` | `16189d` | ISFG 3.2 rule 2; SWGDAM 4.2 (HVI), example 11 |
| 16180-16183, the A tract before it | `AAAA` | `16183C`, `16182C 16183C` | `16183d 16189C 16193.1C` | ISFG 3.2 rule 2; SWGDAM 4.2 (HVI) |
| 303-315 with a second T after 310 | | `311T 315.1C 315.2C`: the T is a transition inside the tract | `310.1T 315.1C` | SAM 2 3.1; SWGDAM example 32 |
| 16180-16193 with the T lost, one A fewer and 10 C | | `16183C 16189C 16193del` | `16183d 16189C` | SAM 2 3.1 |
| 568-573, C tract | `CCCCCC` | `573.1C`, `573.1C 573.2C`, ... | `567.1C` | ISFG 3.3 (length heteroplasmy); EMPOP Disregard InDels |
| the T run ending at 455; the C runs ending at 960 and 8276 | | the indel between the run's junctions in the rCRS: `455.1T 456T`, `960.1C 961C`, `8276.1C 8277C` | `456T 456.1T`, `961C 965.1C`, `8277C 8278.1C` | SAM 2 3.1 and Table 2 |
| 50-70 | | `60.1T` wherever it fits: `57A 60.1T` | `56.1A` | SAM 2 3.1 |
| 515-524, AC repeat | `ACACACACAC` | `523DEL 524DEL`; `524.1A 524.2C` | `515d 516d`; `513d 514d` for `513A 523DEL 524DEL` | ISFG 3.2; Bandelt 2008 p. 16; SAM; SWGDAM 4.2 (AC repeat) and supplement |
| 8272-8289, 9-bp repeat, twice | `CCCCCTCTA` | `8281DEL` to `8289DEL`, the 3' copy | `8272-8280d` | SWGDAM example 36 |
| 249, 290-291 | runs of A | `249DEL`; `290DEL 291DEL` | `248d`; `289d 290d` | ISFG 3.2 |
| 3107 | `N` | nothing: see below | | SWGDAM 4.2 (3107) |

EMPOP's search leaves length variants out by default at 16193, 309, 455, 463, 524, 573, 960,
5899, 8276 and 8285 (EMPOP Disregard InDels; 524 since R15). It counts a two-base step of the AC
repeat, the 6-bp deletion at 105-110 or 106-111, and the 9-bp deletion as one event each
(EMPOP 4.4).

### Length heteroplasmy

Write the dominant length variant, found from the first base after the tract that reads cleanly
(ISFG recommendation 11, which is written for population database samples); when two are equal,
EMPOP takes the shorter (ISFG 3.3 (length heteroplasmy)). Length variants in homopolymeric
stretches are left out of a frequency search, and a heteroplasmic call is queried so that
neither variant is excluded (ISFG recommendation 16). A mixture of lengths that must be shown is
a lower-case insertion or deletion (`315.1c`).

### The rCRS and 3107

The rCRS keeps the numbering of the first sequence, so position 3107 holds an `N` where that
sequence had a base that does not exist. A sample has nothing there: **do not report 3107**,
neither `3107DEL` nor `3107N` nor a base (SWGDAM 4.2 (3107)). Tools that align to the rCRS often
print `3107d` or `3107N`; it carries no information.

### Ranges and uncovered positions

| Rule | Example | Source |
|------|---------|--------|
| First and last position, joined by `-`. | `16024-16365` (HVS-I), `73-340` (HVS-II) | EMPOP Ranges |
| A range may run through the end of the circle: first position above the last. | `16024-576`, the control region | EMPOP Ranges |
| The whole genome. | `1-16569` | EMPOP Ranges |
| Several ranges and single positions: separated by a space in EMPOP's query form, by `;` in an HSD file. | `16024-16365 3010` (EMPOP's own example, as reported from its form; not typed into EMPOP for this file) | EMPOP Ranges; Haplogrep |
| A position not sequenced is left out of the range. `N` is for a position inside it with no call. | | EMPOP Ranges; ISFG recommendation 8 |

Variants are listed in the order of the range: `16093C ... 16519C 73G 263G 315.1C` for
`16024-576` (EMP).

## EMPOP's query and its file

- **Query form**: sample id, ranges, and the profile as tokens separated by spaces, or the
  sequence as a plain string without a FASTA header. Upper and lower case differ (above).
- **`.emp` file** (EMPOP 6.2; EMP): tab-separated text. A line starting with `#` is a
  comment. A line starting with `#!` gives the range of the lines below it, until the next
  `#!` line. Each sample line is: the sample name (letters, digits, `-`, `_`, `/`; no spaces);
  the haplogroup, or `?`; the frequency (1; 0 leaves the sample out); then one variant in
  each further column.

The sample line of EMPOP's own template, under a range line:

```text
#! 16024-576
your_sample_name_1	H1c	1	16519C	523DEL	524DEL	477C
```

The differences from an HSD file: the range is on its own `#!` line, not in a column; there is
a frequency column; deletions are `DEL`.

## What eveHap and Haplogrep 3 do

Each row was run, not recalled: eveHap through `evehap classify` on an HSD line (and the
sequences as FASTA and VCF), Haplogrep v3.3.2 through `haplogrep3 classify` on the same line
with the tree `phylotree-fu-rcrs@1.3`, on 2027-01-01. `tests/test_empop_notation.py` holds
eveHap to the rows below, and carries each row marked **gap** as an expected failure.
"Refused aloud" means the token is skipped, the row carries `HSD_SKIPPED_POLYS`, stderr names
the token, and its position is treated as not observed. Haplogrep refuses the whole file
for one token it cannot read.

These are the readings with no `--notation`. `--notation phylotree` or `--notation empop`
reads the whole HSD file by one convention; "EMPOP", below, has the table.

### Read in an HSD file

| Form | eveHap | Haplogrep 3 |
|------|--------|-------------|
| `73G`, `3010A` | read | read |
| `G3010A` (the rCRS base first) | read | refuses the file |
| `A3010G`, `A3010A` (a first base that is not the rCRS base) | refused aloud; the note says the base before the position is not the rCRS's | refuses the file |
| `3010G` (the rCRS base after the position) | read as no difference | listed as a private variant |
| `G3010`, `T152` (ISFG's reference form) | the rCRS base: no difference, the position observed. Another base there (`C152`) is refused aloud | read as `3010G` |
| `152Y`, `3010R`, every capital code but `D` | a mixed site (`AMBIGUOUS_BASE`), not scored | R and Y can count as the variant (`152Y` gave `H+152`); `B` and `V` refuse the file |
| `T152Y` | as `152Y` | refuses the file |
| `152N`, `16519N` | not observed | listed as a private variant |
| `3107N` | nothing | listed as a private variant |
| `152D` | **read as a deletion**, as Haplogrep does; ISFG means A, G or T | a deletion |
| `152C 152T`, `152C 152A`, `152C 152d` (two tokens, one position) | both kept, in either order, with `HSD_TWO_BASES`; called `H+152`; see "Two tokens" | both kept; called `H+152` |
| `3010A/G` | refused aloud | refuses the file |
| `152c`, `3010a` (base and deletion; a transition from the rCRS base) | unclear: not scored, the position not observed, with `HSD_LOWER_CASE`; see "Lower case" | read as a firm `152C`, `3010A`; the call moves (`H` to `H+152`, `H` to `H1`) |
| `249a` (the rCRS base and a deletion) | unclear, as `152c` | read as `249A` |
| `c299`, `t152` (the same, base first) | unclear, as `152c` | read as the base |
| `315.1C`, `2156.1A`, `309.1C 309.2C`, `573.1C 573.2C 573.3C`, `524.1A 524.2C` | read; bases at one position are joined | read |
| `309.1CC`, `573.1CCC`, `524.1AC` | read | read |
| `-315.1C`, `-2156.1A` | read as `315.1C`, `2156.1A` | dropped without a word |
| `315+C`, `309+CC`, `490+T`, `490insT` | read as `315.1C`, `309.1C 309.2C`, `490.1T` | refuses the file |
| `2156.1a`, `315.1c` (with and without the insertion) | the insertion is unknown and not scored, its position observed, with `HSD_LOWER_CASE` | kept as written, never matched |
| `2156.2A` without `2156.1A` | refused aloud; the note says the insertion is not numbered from 1 | dropped without a word |
| `2156.1A 2156.1C`, `2156.1A 2156.1AA`, `309.1CC 309.2C` (two insertion tokens for one place) | every insertion token at the position refused aloud, in either order; the note says two insertions at one place | stops on the file with an error and writes nothing |
| `573.XC` | refused aloud | dropped without a word |
| `302.1C`, `310.1C`, `567.1C`, `2150.1A`, `42.1C` (not 3') | moved 3': `309.1C`, `315.1C`, `573.1C`, `2156.1A`, `44.1C` | kept where written: a private variant, and the tree's variant is missed |
| `16191.1C 16192T`, `5748.1A 5750G` (an insertion 5' of a variant the line lists) | moved 3' up to the listed position and not past it: `16191.1C`, `5749.1A` | kept where written |
| `249d`, `249DEL`, `249del` | read | read |
| `249D`, `8281-8289D` (IUPAC's code for A, G or T) | read as a deletion, with `HSD_CAPITAL_D`; see "d and D" | read as a deletion |
| `249Del` | read | refuses the file |
| `249-`, `523- 524-`, `290- 291-`, `8281- 8282- 8283- 8284- 8285- 8286- 8287- 8288- 8289-` | read as deletions | refuses the file |
| `8281- 8289d`, `8281- 8289del`: a dash, then a deletion written with `d` or `del` 2 to 8 positions on | both refused aloud, with `HSD_SKIPPED_POLYS`: it may be the range `8281-8289d` with a space in it. Every position from the first to the last is unobserved. Neighbours (`523- 524d`) and a pair 9 or more apart (`249- 290d`) are read as two deletions, so a split range longer than 9 positions is not detected | refuses the file |
| `A249-`, `249delA`, `A249del`, `A249DEL` | read as `249d`. Another base than the rCRS's (`C249-`) is refused aloud | refuses the file |
| `523DEL 524DEL`, `290DEL 291DEL`, `8281DEL 8282DEL 8283DEL 8284DEL 8285DEL 8286DEL 8287DEL 8288DEL 8289DEL` | read | read |
| `8281-8289d` | read | read |
| `8281-8289del` | read | refuses the file |
| `248d`, `289d 290d`, `515d 516d`, `8272-8280d` (not 3') | moved 3': `249d`, `290d 291d`, `523d 524d`, `8281d` to `8289d` | kept where written; the tree's deletion is missed (`8272-8280d` gave `R+16189`, not `B4`) |
| `247d` | read as `247A 249d` | kept; 249d missed |
| `513d 514d` | **gap: kept as written**, not `513A 523d 524d`; the row carries `HSD_UNALIGNED_INDEL`, see "Unaligned indels" | kept |
| `16183d 16189C` | **gap: kept as written**, not `16183C 16189C 16193d` | kept |
| `310.1T 315.1C` | **gap: kept as written** (and `310.1T` left out as a hotspot), not `311T 315.1C 315.2C` | kept |
| `56.1A` | **gap: kept as written**, not `57A 60.1T` | kept |
| `961C 965.1C` | read as `960.1C 961C` | kept |
| `456T 456.1T` and `455.1T 456T` | read alike, but **gap: both are written `456T 456.1T`**, so the tree's `455.1T` is not matched | kept as written; each a different private variant |
| `309.1CT 310C` | **gap: kept as written**, not `309.1C 315.1C` | kept |
| `16183d 16189C 16193.1C` | **gap: kept as written**, not `16183C 16189C`; the row carries `HSD_UNALIGNED_INDEL` | kept |
| `3107d`, `3107DEL` | left out (`HOTSPOT_VARIANT`) | left out (hotspot) |
| range `16024-576`, `16024-16569;1-576`, `16024-16365;73-340`, `1-16569` | read | read |
| range `16024-16569 1-576`, `16024-16365 73-340` (EMPOP's space) | read | refuses the file |
| range with an en dash, or a name (`CR`) | the sample is an error row that says how to write it | refuses the file |
| no range | only the listed variants are observed (`HSD_NO_RANGE`) | accepted |

No form was dropped by eveHap without a warning. Where eveHap refuses a valid form the
variant is not counted: `290- 291-` on a C1 sample still gave `C1`, but at `0.899 medium`
instead of `1.0 high`.

### Written in the output

`found_mutations`, `missing_mutations` and `extra_mutations` (JSON) use Haplogrep's spelling,
whatever the input format:

| Variant | eveHap writes | EMPOP writes |
|---------|---------------|--------------|
| substitution | `3010A` | `3010A` |
| deletion | `249d`; one token for each position (`8281d` ... `8289d`) | `249DEL` |
| insertion | `2156.1A`; several bases on one token, `573.1CCC` | `573.1C 573.2C 573.3C` |
| mixture | not in these lists: in `mixed_site_list`, with `AMBIGUOUS_BASE` | `152Y` |
| left out of the lists (`HOTSPOT_VARIANT`) | `309.1C`, `309.1CC`, `315.1C`, `523d 524d`, `524.1AC`, `16182C`, `16183C`, `16193.1C`, `16519C`, `3107d` | |

From a FASTA, the length-variant regions are written as the rules above ask ("A FASTA's
length-variant regions", below): `309.1C 315.1C`, `16189C 16193.1C`, `310C 315d`, `311T
315.1CC`, `573d 574C`. An HSD line is listed as it is written (`HSD_UNALIGNED_INDEL`,
below), and so is a VCF.

### A FASTA's length-variant regions

The FASTA reader aligns a record to the rCRS with no knowledge of the tree, and takes the
alignment with the fewest gaps. In eleven regions that is often not the published one: 8 C,
T, 6 C at 303-315 came out `309.1CT 310C`, a tract of 12 C `310d`, M30a's `513A 523d 524d`
as `513d 514d`. So the bases of each region are spelled again when the record is
classified (`evehap/core/length_variants.py`; TASKS.md A38, A39):

- **Where.** 53-73, 246-250, 302-318, 451-464, 512-526, 566-577, 954-967, 5893-5901,
  8268-8291, 16175-16197 and 16257-16264: the length hotspots of Huber 2018's Table 2 with
  the bases beside them, and the two regions of its section 3.1.
- **How.** The region's bases are read as the cheapest series of events, each costed as
  Huber 2018 costs it: a change the tree has by how many of its branches write it, a unit
  of a listed repeat little, `16181C` to `16183C` as length changes of the A tract, anything
  else much. An indel goes as far 3' as a cheapest reading has it.
- **When it is taken.** The new spelling replaces the reader's if the reader's has an indel
  nobody publishes (one that is neither whole units of a listed repeat nor an indel of the
  tree), or if it has fewer differences, or as many in the two C tracts with a T. Each
  unit of a length change counts as one difference here; that is eveHap's choice, so that
  nine inserted C are not had for three substitutions. `16189C` is never given up, and
  `310C` only for the rCRS's T.
- **What is left alone.** A region with a mixed site, with more than two unread bases, with
  more than 18 bases inserted (the trees' longest insertion there), or with a deletion at
  its first or last position. A region equal to the rCRS costs nothing. A spelling that
  does not give the record's own bases back is refused and the reader's stands: the model
  can put an insertion at the position before a region, where the record may have one of
  its own.
- **An unread base.** With one or two `N` in a region, each base they may be is tried. A
  position every reading agrees on is written; the others are left unread. `CCCCCCCNC` at
  16184-16193 carries `16189C`, and nothing is said of 16191-16193.
- **Only a FASTA.** An HSD line is listed as written (`HSD_UNALIGNED_INDEL`, below;
  re-aligning it is TASKS.md B25), and so is a VCF. A FASTA record and an HSD line made by
  another aligner from the same sequence can therefore list a region differently, and now
  and then get two calls. Known issue: an HSD line already in the published spelling can
  carry `HSD_UNALIGNED_INDEL` all the same, because that check compares the line with the
  tree's spellings and not with the published one. Of the 2,289 sequences of 1000 Genomes
  phase 3 written as HSD lines the way a FASTA is now listed, 17 do on `rcrs` and 15 on
  `rsrs`; their calls are those of the FASTA.
- **The listing depends on the tree.** The cost of a change is taken from the tree in use,
  so one sequence can be listed two ways on two trees: a T inserted after 310, alone on
  the rCRS, is `311T 315.1C` on `rcrs` and `310.1T` on `rsrs`.
- **How much changes.** Of 73,165 public complete sequences from GenBank, 26,224 (36%)
  are listed differently on `rcrs` than before; for 21,049 of those the only
  change is `309.1CT 310C` (or with more C) to `309.1C 315.1C`, two hotspots that no row
  lists. The call moves for 185, of which 128 come nearer the haplogroup mitoLeaf
  publishes for the accession and 36 go further from it; every one is listed in
  `validation/results/a39/`. Where the call stays, the score is computed on the new
  listing: 866 records go from `medium` to `high` and 53 from `high` to `medium`, 47 of
  them ending at 0.890 to 0.899, and 5,974 gain `HOTSPOT_VARIANT`.
- **Calls that get worse**, in four groups:
  - A sequence a few variants from the rCRS that was H2a2a1 or H2a2a backs off to R, N, L3
    or the like at a score of 0.5 to 0.65 (27 of the 185). The misread `310C` was holding
    the call: the same sequence with the tract as the rCRS has it got the new call
    before too. The fault is the scorer's near the reference (TASKS.md A45).
  - One C inserted in the 16184-16193 tract, which the reader wrote `16188.1C`, is `16189C
    16190T 16193.1C`, as SWGDAM's example 14 requires. Eight records then go to a node
    "+16189" where mitoLeaf has its parent.
  - The published spelling exposes a scorer tie or back-off: four records whose old call
    rested on the weight of the misread tract among the private variants. JX128061.1 was
    H5a and is H5a1a, with H5a1a's `721C` and without H5a1's `15833T`, the call its HSD
    line in the published spelling always got and Haplogrep 3 gives. On `rsrs` three
    more, where Haplogrep 3 has the old call: T to T2d1b, F2 to F, and B4'5 to R for
    Bandelt 2008's own `308d 309d 315.1C` (TASKS.md A45).
- **What it does not do.** `56.1A` is kept, where Huber 2018 writes `57A 60.1T`: no branch
  of the tree has `57A`. An insertion beside the T run ending at 455 is printed `456T
  456.1T`, as the tree writes it, not `455.1T 456T` (TASKS.md B25). Huber 2018's `16193T`
  read as `16191.1C 16192T 16193d` is left out: the paper means it for haplogroups that
  have `16192T` as a signature, which a rule that knows no haplogroup cannot tell.
- **Known issue: a long insertion can be cut up.** An insertion of four or more bases that
  no source publishes can come out in more pieces than it went in (50 of the 73,165; no
  call moved). For two of them the score falls with it: MZ459839.1 and MZ460087.1, six C
  inserted after 16195, are listed `16191.1CCA 16192T 16193.1CCC 16194C 16195C` and go
  from 1.000 high to 0.500 low on every tree, H2a2a1 before and after (mitoLeaf's
  haplogroup for both). Not fixed in this version (TASKS.md A45). Only an insertion of
  more than 18 bases is left whole.

### A FASTA against Bandelt 2008's tables

The length variant of each row of Bandelt 2008's Tables 1 and 3, alone on the rCRS, as a
FASTA record. "Phylogenetic" is the published alignment; "fewest differences" is what the
older rules gave and the paper argues against. eveHap reads 16 of the 18 as published on
the `rcrs` tree and 17 on the `rsrs` tree; before this was built it read 7. One of the
two others has the same bases in a third spelling, which costs less on the tree than the
paper's: the tree has `16192T` on many branches and `16191T` on none. The other is `310.1T
315.1C`, which Huber 2018 realigned to `311T 315.1C 315.2C`; the `rsrs` tree has `310.1T`
as a haplogroup's own mutation and keeps the paper's. `tests/test_length_variant_sets.py`
holds all 46 profiles of Table 1 (44 as published on `rcrs` and 45 on `rsrs`, an unread
base aside), Huber 2018's section 3.1 and the spellings of Haplogrep's own `rules.csv`,
with each row that differs named.

| Phylogenetic (published) | Fewest differences | eveHap from the FASTA |
|--------------------------|--------------------|-----------------------|
| `151T 152C` | `151d 152.1C` | as published |
| `16188T 16189C` | `16188d 16193.1C` | as published |
| `16184A 16189C` | `16183.1A 16189d` | as published |
| `16186T 16189C 16193d` | `16186T 16189d` | as published |
| `16185T 16189C 16193d` | `16185T 16189d` | as published |
| `16183C 16184A 16189C` | `16182.1C 16189d` | as published |
| `247A 249d` | `247d` | as published |
| `16189C 16190T 16193.1C 16193.2C` | `16188.1C 16193.1C` | as published |
| `16183C 16188T 16189C 16193.1C` | `16183d 16193.1C 16193.2C` | as published |
| `16189C 16191.1C 16192T` | `16189C 16192.1T` | as published |
| `16183C 16189C 16191T 16193.1C` | `16183C 16189C 16190.1T` | `16183C 16189C 16191d 16192T 16193.1CC` |
| `16182C 16183C 16187T 16189C 16193d` | `16182d 16183d 16193.1C` | as published |
| `513A 523d 524d` | `513d 514d` | as published |
| `308d 309d 315.1C` | `308T 310d` | as published |
| `310C 314d 315d` | `310d 311d` | as published |
| `310C 312d 313d 314d 315d` | `310d 311d 312d 313d` | as published |
| `310C 315d 316d 317d` | `310d 316d 317d` | as published |
| `310.1T 315.1C` | `310.1T 310.2C` | `311T 315.1CC` on `rcrs` (Huber 2018's), as published on `rsrs` |

## What eveHap says when a reading depends on the notation

Where the reading of an HSD token depends on the convention, eveHap puts a code in the
row's `warnings` and says one sentence on stderr, with a link to the section below. Each
section holds the sentence word for word. The link names the page of the version that
printed it.

### Lower case

PhyloTree writes a transversion in lower case (`4763a`); ISFG and EMPOP write a mixture of
the base with a deletion so. A line does not say which it follows, so eveHap reads a
lower-case base by one rule, puts `HSD_LOWER_CASE` in the row, and says on stderr, once for
the file:

> a lower-case base is read by eveHap's default: the rCRS base or a transition from it in
> lower case is unclear and not scored (EMPOP writes a mixture with a deletion so), and so
> is an inserted base (with and without the insertion); a lower-case transversion is read
> as the firm base PhyloTree writes so (as 4763a is 4763A), where EMPOP means a mixture with
> a deletion. --notation phylotree or --notation empop reads the whole file one way.

- Unclear means the position is not observed, as for `N`: nothing is scored there and no
  mixed site is reported, since eveHap does not know that a mixture was meant. `152c` on
  H's motif is `H`, not `H+152`.
- A transition is A with G or C with T. PhyloTree never writes one in lower case, so a
  lower-case transition can only be the mixture; a lower-case transversion can be either,
  and is read as PhyloTree's.
- An inserted base in lower case (`5752.1a`, or one base of `5752.1Aa`) leaves the insertion
  unknown. Its position stays observed.
- A firm token beside an unclear one at the same position (`152C 152c`) leaves the position
  unclear, in either order, and an IUPAC code beside one keeps its bases (`3010R 3010a`: A
  and G).

### d and D

`249d` and `249D` are both read as a deletion, as Haplogrep reads them and as PhyloTree
writes `249d`. In ISFG and EMPOP notation `D` is the IUPAC code for A, G or T, and `d` is
that mixture with a deletion. `249d` is so common as a deletion that it is read in silence.
A row with a capital `D` carries `HSD_CAPITAL_D`, and stderr says, once for the file:

> a capital D after a position is read as a deletion, as Haplogrep reads it; in ISFG and
> EMPOP notation D is A, G or T. --notation phylotree or --notation empop reads the whole
> file one way.

`249DEL`, `249del` and `249Del` are a deletion in every notation and carry no warning.

### Two tokens

A line that writes two different tokens at one position (`152C 152T`, `152C 152A`, `152C
152d`) contradicts itself. eveHap does not choose between them: the row carries
`HSD_TWO_BASES`, and stderr says, once for the sample and naming its tokens:

> two different tokens at one position (152C 152T): both are kept, as Haplogrep 3 keeps
> them. A state the called haplogroup expects counts for it; any other is listed as private,
> unless it is the rCRS base or an excluded hotspot. Write one token a position, or an IUPAC
> code for a mixture; --notation empop reads a base beside a deletion as a mixture.

At 3107 that would be false, as nothing written there is read (see "The rCRS and 3107").
The row carries `HSD_TWO_BASES` all the same, and the sentence is:

> two different tokens at 3107 (3107C 3107T): neither is read. 3107 is the rCRS's
> placeholder, where no sequence has a base, so nothing written there is scored or listed.

- The order of the tokens does not matter. H's motif with `152C 152T`, `152C 152A` or `152C
  152d` is `H+152` in either order, as in Haplogrep v3.3.2.
- The other token is in `extra_mutations` (`152A`, `152d`). The rCRS base (`152T`) is not
  listed anywhere: it is no difference. The sentence names it.
- Where the tree knows both tokens (`249d 249G`) each counts for the haplogroups that
  expect it and against the others, so the score is lower than with one token.
- A deletion run that touches such a position is kept where it is written.
- A token beside an IUPAC code (`152C 152Y`) is a mixed site, as before, and the same token
  twice is one token.

### Unaligned indels

One sequence can be written several ways ("Where an indel is written", above), and the tree
writes each one way. eveHap moves an insertion or deletion 3' along the rCRS and reads the
tree's own clusters in the tree's spelling, so `248d`, `515d 516d`, `247d` and `961C 965.1C`
are read as the tree writes them. It does not re-align a line whose tokens are other events
for the same bases, such as Bandelt 2008's `513d 514d` for M30a's `513A 523d 524d`: the line
is read as written, the row carries `HSD_UNALIGNED_INDEL`, and stderr says, once for each
such place of the sample:

> 513d 514d is read where the tree writes the same bases as 513A 523d 524d. eveHap does not
> re-align an HSD line to the tree's spelling, so nothing matches the tree's 513A; if the
> sample's haplogroup has a mutation in these bases, the call may be shallower.

Where what the tree writes is only a hotspot, which is left out of every row, no mutation
of the tree is unmatched and the sentence ends another way (H1+16189's motif with `16183d
16193.1C`):

> 16183d 16193.1C is read where the tree writes the same bases as 16183C. eveHap does not
> re-align an HSD line to the tree's spelling, so the row does not leave out 16183C as a
> hotspot.

- The call is not changed by the warning. M30a's motif written `513d 514d` is `M30`; written
  `513A 523d 524d` it is `M30a`. Re-aligning the line is planned for a later version.
- "If the sample's haplogroup has a mutation in these bases": often it has none, and the
  call is right. A sample of F1a1a that writes `513d 514d` is F1a1a either way. The spelling
  named is the tree's shortest one, which may be another haplogroup's than the sample's.
- How it is decided, with no list of such pairs. A line is looked at if it deletes a
  position, or inserts bases, where no haplogroup and no hotspot of the tree has that. The
  bases of the 12 positions either side are then compared with every spelling the tree
  has there: the mutations one haplogroup carries in that window, with any hotspot and any
  substitution of the line's own. The warning is given when exactly one such spelling has
  the fewest differences, gives the same bases, and gives up no mutation of the tree that
  the line has.
- No warning means no such spelling was found, not that the line is written as the tree
  writes it: `16183d 16189C` (published `16183C 16189C 16193d`), `56.1A` (`57A 60.1T`),
  `310.1T 315.1C` (`311T 315.1C 315.2C`) and `309.1CT 310C` (`309.1C 315.1C`) are kept as
  written in silence. The tree has no haplogroup with the first three spellings, and the
  fourth gives up `310C`.
- **No code does not mean the call is safe.** Each insertion or deletion that is new on a
  branch of the default tree (263 of them) was moved to every other placement within 30
  positions that gives the same bases, and the motif classified:

  | Lines | Warned | Silent, same call | Silent, another call |
  |---|---|---|---|
  | Placements with no more differences than the tree's spelling | 0 | 1,187 | 0 |
  | Placements with up to 2 more differences (the row above included) | 299 | 2,475 | 32 |
  | Motifs with a hotspot length variant added | 377 | 2,083 | 28 |

  So most silent lines keep their call, and 32 and 28 lose it with no
  `HSD_UNALIGNED_INDEL`. Of the warned lines, 73 and 37 lose theirs. Read a shallow call on
  an HSD line with an insertion or deletion against the tree's spelling yourself.
- A line can lose a call in silence. V27's motif with `568.1T` for `569T 573.1C` is `V`,
  with no code: the tree writes the insertion after 573 without saying how long it is, and
  such an insertion is not offered as a spelling. U5a1a2b*'s motif with `300C 303A 308.1C`
  for its `299.1C` is `U5a1a2b`: the tree has an insertion of a C there itself, so the line
  is not looked at. A spelling of the tree that reaches past the 12 positions is not found
  either. A spelling that gives up a mutation the line has is not named: B4d3's motif with
  `16185d 16186T` for its `16185T 16193d` carries no code, and is B4d3 only because the
  line is a complete sequence.
- An insertion and a deletion that cancel (`312.1C 313d` is the rCRS) are kept as written in
  silence: the tree writes nothing there. A window of more than 200 positions, which takes
  an insertion or deletion the tree does not have every few positions, is not judged.
- A window that is not one known sequence is not judged: a position outside the range, an
  ambiguity code, two tokens at one position, or 3107 within the 12 positions.
- The warning is given under `--notation` too.

### EMPOP

`evehap classify --notation phylotree` or `--notation empop` reads every line of an HSD
file by one convention, with no warning of a convention, and records `notation=` in the
row's `options`. It is refused for any other input. With `--notation empop`, stderr says
once for the file:

> read as ISFG and EMPOP notation: a lower-case base is a mixture with a deletion, D is A, G
> or T, and d is that or a deletion: each a mixed site that is not scored. An inserted base
> in lower case is not scored. The output is written as Haplogrep writes it and is not an
> EMPOP profile: its lists leave out hotspots such as 16519C, 309.1C and 315.1C.

| Token | No option | `--notation phylotree` | `--notation empop` |
|-------|-----------|------------------------|--------------------|
| `152c`, `3010a` (a transition) | unclear, `HSD_LOWER_CASE` | firm `152C`, `3010A` | a mixed site: the base and a deletion |
| `249a`, `c299` (the rCRS base) | unclear, `HSD_LOWER_CASE` | the rCRS base: nothing | a mixed site: the rCRS base and a deletion |
| `4763a` (a transversion) | firm `4763A`, `HSD_LOWER_CASE` | firm `4763A` | a mixed site: the base and a deletion |
| `5752.1a` (an inserted base) | the insertion unknown, `HSD_LOWER_CASE` | firm `5752.1A` | the insertion unknown, no code |
| `152r` (a code in lower case) | a mixed site: A and G | the same | a mixed site: A, G and a deletion |
| `249d` | a deletion | a deletion | a mixed site: A, G, T and a deletion |
| `249D` | a deletion, `HSD_CAPITAL_D` | a deletion | a mixed site: A, G and T |
| `249DEL`, `249del` | a deletion | a deletion | a deletion |
| `8281-8289d` | a deletion of the range | the same | refused aloud: a range with `d` is not EMPOP notation, and nothing is guessed |
| `152C 152d` | both kept, `HSD_TWO_BASES` | the same | a mixed site: C and a deletion |
| `16183g 16183t 16183d` | 16183 unclear, `HSD_LOWER_CASE` | `16183G 16183T 16183d` all kept, `HSD_TWO_BASES` | a mixed site: G, T and a deletion |
| `152C 152T`, `152C 152A` | both kept, `HSD_TWO_BASES` | the same | the same |

A mixed site is reported in `mixed_site_list` with `AMBIGUOUS_BASE`, as an IUPAC code is,
and nothing is scored at its position. A deletion among its states is written `-`.

eveHap's output stays in Haplogrep's spelling and is not an EMPOP profile; "Converting",
below, says how to write one.

## Converting

**An EMPOP profile to an HSD line eveHap reads:**

1. Put the range in column 2, ranges joined by `;` (`16024-576` can stay as it is).
2. Keep the tokens as they are and run `evehap classify --notation empop`. eveHap reads
   `249-`, `A249-`, `249delA` and `A249del` as deletions, `-315.1C`, `315+C` and `309+CC` as
   insertions, `T152` as the rCRS base, a lower-case base as a mixture with a deletion and
   `D` as A, G or T.
3. For another tool, or for eveHap without `--notation`: write every deletion as `DEL`,
   write an insertion as `315.1C`, drop the tokens that state the rCRS base, and replace
   each mixture with a deletion by `N` at that position (`152c` becomes `152N`; `c299`
   becomes `299N`; `D` meant as the code becomes `N`), dropping a lower-case insertion
   (`315.1c`). Say that you did. Other tools read every lower-case base as firm.

**eveHap's output to EMPOP: it is not an EMPOP profile, and cannot be made one from the
lists.** `found_mutations` and `extra_mutations` leave out the length variants and `16519C`
that PhyloTree does not use (a sample with `16183C 315.1C 523d 524d 16519C` shows none of
them, and no `classify` option lists them), and EMPOP reads a position inside the range that
is not listed as the rCRS base. So:

- from a FASTA, give EMPOP the sequence itself: its query takes a sequence and aligns it;
- otherwise start from the variants of the input (the HSD line, the VCF), not from eveHap's
  output, and rewrite them as under "An EMPOP profile to an HSD line", the other way round:
  each `d` as `DEL` (`249d` becomes `249DEL`) and an insertion as one token for each base
  (`573.1CCC` becomes `573.1C 573.2C 573.3C`).

An export in EMPOP's notation is planned (TASKS.md B24).

EMPOP's own Alignment tab shows the phylogenetic alignment of what was entered.
