# Changelog

All notable changes to eveHap are written here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `evehap classify --notation phylotree|empop`, for HSD input (TASKS.md B23, R-292), and
  the keyword `notation` of `evehap.classify` and `HSDAdapter`. An HSD line does not say
  which notation it is written in. `phylotree` reads every base as firm whatever its case,
  and `d` and `D` as a deletion, as Haplogrep does, with no warning of a convention. `empop`
  reads the file as ISFG and EMPOP write it: a lower-case base or code is a mixture with a
  deletion, `D` is A, G or T, `d` is that or a deletion (or the deletion part of the
  mixture the other tokens at its position spell, as in `152C 152d`), each a mixed site
  that is not scored; a range with `d` is refused aloud. The option is recorded in the
  rows' `options` as `notation=`, and is refused with exit 2 for any input that is not an
  HSD file. With `empop`, stderr says once for the file how it was read and that the
  output is not an EMPOP profile. A run without the option gives the rows it gave.
- An HSD line whose insertion or deletion is written another way than the tree writes the
  same bases carries `HSD_UNALIGNED_INDEL`, and stderr names what was read and what the
  tree writes (TASKS.md B23; owner, R-306: "Warn only in 2.0.0"). M30a's motif with
  Bandelt 2008's `513d 514d` says "513d 514d is read where the tree writes the same bases
  as 513A 523d 524d. eveHap does not re-align an HSD line to the tree's spelling, so
  nothing matches the tree's 513A; if the sample's haplogroup has a mutation in these
  bases, the call may be shallower." The line is not
  re-aligned and no call moves: that is B25, for a later version. It is decided from the
  line, the rCRS and the tree, with no list of such pairs: the bases 12 positions either
  side of an insertion or deletion the tree does not have are compared with what each
  haplogroup of the tree carries there. On the 2,534 rows of the 1000 Genomes HSD file, 1
  row gains the code on each of the four trees (HG01842, `513d 514d`) and no other field
  of any row differs; that file has no insertions. A line with no code can still lose its
  call: of 2,806 placements of the tree's own insertions and deletions with up to two
  more differences than the tree's spelling, 32 are called another haplogroup in silence
  (none of the 1,187 that are as short as the tree's).
  `docs/notation.md#unaligned-indels` says how it is decided and which lines it leaves in
  silence.
- The agent skill has a reference for EMPOP and ISFG notation, `empop-notation.md`: how
  substitutions, mixtures, insertions, deletions, length variants and ranges are written,
  each rule with its source, and which forms eveHap's HSD input reads, refuses or misreads
  today, beside Haplogrep 3 (TASKS.md B23). `evehap install-skill` installs it. No call
  changes: the audit's gaps are listed in TASKS.md and held as expected failures in
  `tests/test_empop_notation.py`. The reference says that eveHap's output is not an
  EMPOP profile (the lists leave out the length variants PhyloTree does not use) and how to
  give EMPOP one.
- `docs/notation.md` is that reference as a page of the documentation, and the one source:
  the skill's `empop-notation.md` is written from it (`scripts/notation_page.py`), and a test
  fails when the two differ. It has a section for each sentence eveHap prints about a reading
  that depends on the notation (TASKS.md B23).
- A tree file can be scored with its own weights (TASKS.md H12). `evehap classify --tree
  TREE --weights PATH` scores a PhyloTree XML tree with the weights file given, in
  Haplogrep's format, as Haplogrep 3 tree packages ship one beside `tree.xml`; `--weights
  none` scores it with every mutation weighing the same. `evehap download --url` of a `.zip`
  archive now also saves the `weights.txt` that lies beside the tree in the archive, as
  `<tree name>.weights.txt`, records it in the tree's manifest, and `classify --tree` then
  scores the tree with it without being told; if that file is gone or changed the run exits
  3. The file is checked before anything is scored (size, text, every mutation's spelling,
  weights from 1 to 10, no mutation with two weights, at least one mutation of the tree),
  and a warning counts the tree's mutations without a line and the lines that name no
  mutation of the tree. The rows record the file's `weights_sha256` and `weights=` in
  `options`. `evehap.classify(path, tree=..., weights=...)` is the same option. The file
  is read once, so the check, the sha256 recorded and the scores come from the same bytes,
  and `Classifier` and `KulczynskiScorer` take `weights=`, a ready table. The file scores
  every row, reads below 5x mean depth included: the 5x floor is for the weights eveHap
  makes itself. Not read: a tree package's
  `rules.csv` and the hotspot list of its yaml. **No call moves on a bundled tree, on a
  mitoLeaf tree, or on a tree file given without `--weights` that was not downloaded with
  weights**: the same bytes are written as before (129 golden FASTA records, four HSD
  samples and two BAMs on each of rcrs, rsrs and rcrs17; 2,534 FASTA records on rcrs). A
  tree file that is scored with the weights of its `--tree-type` still is, and the warning
  of it now names a `weights.txt` lying beside the tree and `--weights`.
- A downloaded tree can be named without its path (TASKS.md H11). `evehap download` without
  `--outdir` writes to the data directory (`$EVEHAP_DATA_DIR`, else `$XDG_DATA_HOME/evehap`,
  else `~/.local/share/evehap`); `evehap classify --tree-type mitoleaf` without `--tree` reads
  the pinned mitoLeaf tree there, and `--tree NAME` reads the file of that name there when
  `NAME` is not an existing path. stderr says which file was found, and the rows are those of
  the same run given the path. `evehap download --list` lists the trees in the directory with
  each one's sha256 and source. The pipelines take a path, as before.
- `evehap download --tree-version latest|COMMIT` fetches the mitoLeaf tree at another commit,
  saved as `mitoleaf_tree.<commit>.json` with a manifest of the commit and sha256. It is not
  verified against a recorded checksum, and a version eveHap's reader cannot load is refused.
  **A tree version other than the pinned one can move calls.** The default is still the
  pinned tree.
- `evehap download --url URL [--sha256 HEX] [--name NAME] [--member NAME]` fetches a PhyloTree
  XML or mitoLeaf JSON tree, or the one tree in a `.zip` archive, from an https URL (redirects
  only to https; at most 64 MiB; the file name never comes from the server), with a manifest
  of the URL and sha256.

- A FASTA record whose coding region is the reference's, base for base, now carries the
  warning `CODING_REGION_IS_REFERENCE` (TASKS.md A41). Such a record is called the
  reference's own haplogroup or near it (H2a2a1, H2a2a), sometimes with high quality (34
  of the 449 below; 65 medium, 350 low), and may be a copy of the reference, a consensus
  filled in from it, or a control-region sequence padded with it. The warning says to
  check how the sequence was made and, if any part was filled in, to classify it again
  with every base that was not sequenced written as N. The rule is exact: every
  position of 577-16023 read as the rCRS's base, with no base inserted or deleted; one
  coding difference and the warning is not given. It is the same on every tree, and is
  not given for HSD or VCF input, which list differences and do not show each base. No
  call, score or quality changes: on the 2,534 records of the 1000 Genomes phase 3 FASTA
  and the golden set's 129, on `rcrs` and `rsrs`, 0 rows differ and none warns; of 3,000
  public GenBank records 16 gain the warning and differ in nothing else; of 64,581 public
  GenBank records, 449 hold the rCRS coding region verbatim, and all 449 gain it.
- `evehap classify --workers N` reads and classifies a multi-sample VCF's samples in N
  processes, 512 samples to a unit (64 until R17). The rows, their order and the text on
  stderr are those of one process; a VCF of 512 samples or fewer, and every other input, is
  read by one process as before. The default is 1 (TASKS.md R3). On a 44-core VM, with 64
  samples to a unit and before R17, the 2,534-sample 1000 Genomes phase 3 VCF took 140 s on 1
  worker, 38 s on 4 and 12 s on 20, with about 170 MB of memory a worker; it has not been
  timed there since. No calls change: 95,344 calls compared, 0 differ.
- `evehap classify --workers N` now also covers a FASTA and several input files (TASKS.md
  R27). A FASTA's records go to the workers 32 or fewer to a unit; a BAM, CRAM, HSD or
  array file is read whole by a worker, and so is every file of a run with
  `--damage-filter`, which no longer forces one process. The rows, their order, stderr and
  the exit code are those of one process: 19,132 rows compared on 1 worker against 2 and 4,
  0 differ. If a worker stops, the file being given ends with a failed row and the files
  after it are still classified. On a laptop the 2,534-record 1000 Genomes FASTA took 28 s
  on 1 worker, 16 s on 2 and 9 to 10 s on 4, at about 205 MB a worker. The default is
  still 1.
- `evehap classify --workers N` now also splits an HSD file: its rows go to the workers 32
  or fewer to a unit, as a FASTA's records do (TASKS.md R28). The parent reads the file;
  no worker opens it. The rows, their order, stdout, stderr and the exit code are those of
  one process: 44,277 rows compared on 1 worker against 2 and 4, 0 differ. On a laptop the
  2,534-row 1000 Genomes HSD took 11 to 12 s on 1 worker, 7 s on 2 and 5 s on 4. The
  default is still 1.
- `evehap classify --workers N` starts its workers without waiting for each (TASKS.md
  R29). The classifier is handed to them in a temporary file with no name, passed to
  each worker as an open descriptor as it starts and checked against a digest, in place
  of each worker's pipe; where no file can be written or no descriptor passed (Windows,
  a Python without the means), it goes down the pipe as before. Nothing is left in the temporary directory however the run ends,
  killed or not (R30). On a laptop, starting 16 workers took the parent 1.3 to 2.9 s
  and now takes 0.03 to 0.06 s; the 2,534-record FASTA on 8 workers went from 8.7 s to
  5.9 s and the 2,534-row HSD from 3.1 s to 2.7 s. No output changes: 48,059 rows
  compared with the commit before on 1, 2 and 4 workers, 0 differ. The help says not to
  reach for every core: a worker takes about a second to start and about 150 MB, and 2,534 samples
  on a 44-core machine ran fastest on about 20 workers (FASTA 51.9 s on 1 worker, 15.9 s
  on 4, 9.9 s on 8, 6.6 s on 20, 8.0 s on 44).

### Results change

- **On a mitoLeaf tree, an ambiguity code in a motif is either state, and 27 of 2,534 calls
  move.** mitoLEAF writes a motif's optional or uncertain state as an ambiguity code
  (`16093Y`: C or T; lower-case `965c`: C or a deletion). eveHap read such a poly as
  nothing: the state set earlier on the path stayed, neither state was credited, and a
  haplogroup whose whole branch is one code (`H10+(16093)`, `A2+(64)` and seven more) could
  never be called. Now the code replaces the state at its position and a sample with either
  state fits it, as mitoLEAF defines it (Dür et al. 2022, doi:10.1016/j.csbj.2022.06.053): a
  state of the code that is not rCRS's is expected, found and no longer listed in
  `extra_mutations`; rCRS's base is neither found nor missing (TASKS.md A43,
  `docs/design/motif-ambiguity.md`; owner's ruling R-318). A state that fits both a
  haplogroup and its parent is no site for or against the branch between them, and a
  state outside a code is one of the sample's differences from the haplogroup. 460 of
  the pinned tree's 18,114 polys are read so (457 codes of two or three bases and 3
  lower-case bases); its 9 lower-case insertions (`315.1c`) stay unscored. The derived
  weights are not changed.
  On the 2,534 complete 1000 Genomes phase 3 sequences, FASTA or HSD, base `0ca4c01`
  against this change, every call listed in `validation/results/a43/moved.tsv`: 27 calls
  move, all to a deeper haplogroup the sample's own states support (12 `A2` to `A2+(64)`,
  11 `M7b1a1` to `M7b1a1+(16192)`, 2 `L1b1a` to `L1b1a4`, 1 `D4j` to `D4j+(16286)`, 1 `HV13`
  to `HV13a`); 25 of the 27 are what the `rcrs` tree, which writes the same states firmly,
  already gave. 21 of them go from `high` to `medium`, as on the `rcrs` tree: a call resting
  only on a site the tree changes on 20 branches or more is capped at 0.899. Of the 2,507
  calls that stay, 446 scores move (438 up by at most 0.087, 8 down by at most 0.021) and 13
  quality labels (12 up, 1 down); every row's `expected_mutations` now lists the codes on
  its path. Golden set, 129 rows: 1 call moves (one of the 27), 22 scores.
  On 3,000 GenBank records (the sample of A35), 17 calls move, each listed in the same
  file and each to what the `rcrs` tree already gave: 15 to a one-code haplogroup (9
  `A2+(64)`, 5 `M7b1a1+(16192)`, 1 `H10+(16093)`), 13 of them from `high` to `medium`
  under the same cap; JX171088.1 from `H24` to `H11a2`, which explains five variants H24
  left private; and KU686495.1 from `H2a2a` to `R`, both `low`: its control region is
  J1b1a1's and its coding region reads as the rCRS, J1b1a1 writes `16222Y` and is now
  credited with the record's 16222T, and the call backs off to `R`, an ancestor of both.
  Of the 2,983 calls that stay, 600 scores and 29 quality labels move.
  A sample that is the rCRS but for a state a top-node code adds is labelled lower: the
  rCRS with 16181C was `H2a2a1`, 1.000 high, and is `H2a2a1`, 0.833 medium, backed off
  from a child, because 16181C now has weight in the sample and H2a2a1, which expects
  nothing, cannot claim it. With one other state of the tree beside 16181C, 543 of 4,968
  made samples change their call, 510 of them to `H2a2a1`, mostly from an ancestor of it;
  none is `high` before or after.
  On `rcrs`, `rsrs` and `rcrs17`: 0 rows differ, the output the same bytes; the `rcrs`
  tree's own 15 ambiguity codes stay unscored (`DEVIATIONS.md` D7), and `rsrs` and
  `rcrs17` have none.
  Time, mitoLeaf only: about 3% more on HSD input (0.6 to 0.7 s for 2,534 samples, one
  process); no cost separable from noise on `rcrs`.

- **On the `rsrs` tree, eight common back-mutated states no longer weigh as rare changes**
  (TASKS.md A44, owner ruling of 2027-01-01). Haplogrep's `weights-rsrs.txt` weighs a
  mutation by how often the tree writes it, and the RSRS tree reaches some states mostly
  through back mutations written another way: `16311C` is written twice, reached on 138
  branches and weighed 8.8. eveHap reads a sample against the rCRS, where such a state is a
  site of the sample, so a sample that lacks H1's only site and has 16311C was called
  `H1+16311T!`. The tree is now scored with `weights-rsrs-branch-counts.txt`: Haplogrep's
  file with the lines of 103A, 182T, 195C, 10398G, 13650T, 16189C, 16278T and 16311C
  replaced by the weight the file's own rule gives for the branches on which the tree
  reaches the state (1.6 to 7.6, from 8.1 to 10.0). `scripts/make_rsrs_weights.py` makes
  it from the bundled tree and Haplogrep's file, which stays as it was.
  BAM or CRAM reads whose mean depth is below 5x keep Haplogrep's file, by the rule and
  the floor of the mitoLeaf weights: their row carries the new warning `LOW_DEPTH_WEIGHTS`
  and that file's `weights_sha256`; every other row carries the new file's
  (`4bfe3fc7...`). The `rcrs`, `rcrs17` and mitoLeaf trees are untouched.
  Calls moved, base `3545be0` against this change, every one listed in
  `validation/results/a44/`: 20 of the 2,534 sequences of 1000 Genomes phase 3 from FASTA,
  the same 20 from HSD, 2 of the 129 golden records, 1 of the 4 of the HSD fixture and 0
  of the 5 fixture read files (all below 5x); on `rcrs` and `rcrs17`, 0 rows differ.
  On the VM, base `3545be0` against `940b52f` (2027-01-02): the same 20 of 2,534 from the
  phase 3 VCF, 2 of 828 HGDP and 3 of 500 NYGC read sets, and 0 of 100 AADR read sets,
  of which 27 are below 5x; on the 40,000-sample `rsrs` simulation 12 VCF calls, all to
  the exact node (10 from wrong, 2 from an ancestor), and no read, HSD or FASTA call:
  wrong calls 84 to 74, exact 27,243 to 27,255. Scored with the new file at every depth,
  17 read calls of the simulation moved, all at a nominal 0.1x to 2x, where wrong calls
  went from 73 to 75, and 1 AADR call (I1723, 2.7x); the floor keeps those as they were.
  Of the 20 from FASTA, 14 leave Haplogrep 3's `rsrs` call and 3 reach it (exact agreement
  2,394 to 2,383), and 11 reach its call on the `rcrs` tree; 7 move to an ancestor of the
  old call and 3 to a descendant. Agreement with Haplogrep 3 is concordance, not accuracy
  (`DEVIATIONS.md` D17). Every `rsrs` row not below the floor changes in `weights_sha256`;
  1,402 of the 2,534 differ in another column, 1,396 of them in their score.
  Not made again with the new weights: the stored `rsrs` results of `validation/results/`
  (1000 Genomes phase 3 and NYGC, HGDP, AADR) and of `tests/truth/simulation/results/`,
  which are still those of Haplogrep's file.
  From Python, `Phylotree.load` of the bundled `rsrs` tree and
  `TREE_TYPES["rsrs"]["weights"]` give the new file; pass `weights-rsrs.txt` to score
  every sample with Haplogrep's.

- **A FASTA record is listed, and sometimes called, differently where its length varies.**
  The FASTA reader aligns a record to the rCRS without the tree, and in the length-variant
  regions often took an alignment nobody publishes: 8 C, T, 6 C at 303-315 as `309.1CT
  310C` for `309.1C 315.1C`, a tract of 12 C as `310d` for `310C 315d`, M30a's `513A 523d
  524d` as `513d 514d`, an uninterrupted C tract at 16184-16193 with an unread base as
  `16189d` (TASKS.md A38, A39, B23 gap 6). When a FASTA record is classified, eleven regions
  (53-73, 246-250, 302-318, 451-464, 512-526, 566-577, 954-967, 5893-5901, 8268-8291,
  16175-16197, 16257-16264) are now spelled as Bandelt and Parson 2008, ISFG, SWGDAM and
  Huber 2018 write them; `docs/notation.md`, "A FASTA's length-variant regions", has the
  rule and `docs/design/fasta-alignment.md` the design. HSD and VCF input is read as
  before, so an HSD file written by an aligner can now differ from its FASTA (`HSD_UNALIGNED_INDEL`
  says where; TASKS.md B25).
  - Against the sources, on each tree, since the spelling depends on the tree:

    | As published | `rcrs` | `rsrs` | `rcrs17` | mitoLeaf |
    |---|---|---|---|---|
    | SWGDAM's 36 examples on three backgrounds, of 108 | 108 | 105 | 105 | 102 |
    | Huber 2018 section 3.1, of 17 | 15 | 11 | 11 | 14 |
    | Bandelt 2008's Table 1, of 46, an unread base aside | 44 | 45 | 45 | 42 |
    | Haplogrep's `rules.csv`, of 42 | 41 | 41 | 41 | 41 |

    The tests hold the `rcrs` and `rsrs` figures of Huber's and Bandelt's sets, with each
    miss named (`tests/test_length_variant_sets.py`), and SWGDAM's and the rules on `rcrs`.
    SWGDAM's misses off `rcrs`: example 32 on `rsrs` and `rcrs17`, listed `310.1T 315.1C`
    for `311T 315.1CC`, those trees having `310.1T` as a haplogroup's own mutation; and on
    mitoLeaf examples 9 (`16183C 16187.1T 16189C` for `16183C 16188T 16189C 16193.1C`) and
    15 (`16183d 16189C 16194C 16195C` for `16183C 16189C 16193d 16194C 16195C`), by that
    tree's rates.
  - On all 73,165 public complete sequences (GenBank), base against this change:

    | Tree | Listed differently | Calls moved | Nearer mitoLeaf's haplogroup | Further | As far | Not judged |
    |---|---|---|---|---|---|---|
    | `rcrs` | 26,224 (36%) | 185 | 128 | 36 | 2 | 19 |
    | `rsrs` | 26,222 | 176 | 101 | 37 | 0 | 38 |
    | `rcrs17` | 26,222 | 130 | 81 | 35 | 0 | 14 |
    | mitoLeaf | 26,149 | 155 | 111 | 35 | 3 | 6 |

    Every moved call is in `validation/results/a39/moved_calls.tsv` beside the haplogroup
    mitoLeaf publishes for the accession. For 21,049 of the 26,224 the only change is
    `309.1CT 310C` (or with more C) to `309.1C 315.1C`, two hotspots that no row lists, and
    the score rises. No record loses `16189C`.
  - The calls that go further from mitoLeaf's, on `rcrs`, 36: 27 sequences a few variants from
    the rCRS go from H2a2a1 or H2a2a to R, N, L3 and the like at scores of 0.5 to 0.65; the
    misread `310C` was holding the call, and the fault is the scorer's near the reference
    (TASKS.md A45, not fixed). 8 with one C inserted in the 16184-16193 tract are read
    `16189C 16190T 16193.1C`, as SWGDAM's example 14 requires, and go to a "+16189" node
    where mitoLeaf has its parent.
  - A fourth group, "the published spelling exposes a scorer tie or back-off": four
    records whose old call rested on the misreading. At the base the same sequence as an
    HSD line in the published spelling already got the new call, so the FASTA now agrees
    with the other inputs. JX128061.1, on every tree, goes from H5a (0.920) to H5a1a
    (0.953): it has H5a1a's `721C` and lacks H5a1's `15833T`; mitoLeaf lists H5a and
    Haplogrep 3.3.2 calls it H5a1a. Three on `rsrs` only are losses, where mitoLeaf and
    Haplogrep 3 both have the old call: MT554219.1 from T (0.731) to T2d1b (0.743),
    OL505327.1 from F2 (0.676) to F (0.687) and PX366965.1 from B4'5 (0.834) to R (0.815),
    the last with Bandelt 2008's own `308d 309d 315.1C`, whose `309d` weighs 8.8 among
    the private variants (TASKS.md A45). `validation/results/a39/README.md` has what each
    sequence has and lacks.
  - On `rsrs` 37 calls go further: 33 of the near-reference group and those four; 21 of
    its 38 not judged are the first two groups under names mitoLeaf's tree does not have.
  - **Quality and warnings change where the call does not.** The score is computed on the
    new listing, so among the records whose haplogroup stays, on the 73,165:

    | Calls not moved | `rcrs` | `rsrs` | `rcrs17` | mitoLeaf |
    |---|---|---|---|---|
    | `medium` to `high` | 866 | 1,271 | 920 | 1,013 |
    | `high` to `medium` | 53 | 71 | 47 | 41 |
    | `low` to `medium` | 28 | 31 | 29 | 28 |
    | `high` to `low` | 2 | 2 | 2 | 2 |
    | `medium` to `low` | 1 | 1 | 1 | 1 |
    | `HOTSPOT_VARIANT` gained / lost | 5,974 / 56 | 6,075 / 56 | 6,077 / 56 | 5,984 / 57 |

    A filter on `high` therefore sees about 900 rows enter and 55 leave on `rcrs`. Of the
    53 that go from `high` to `medium` there, 47 end at 0.890 to 0.899, just under the
    line, and the lowest at 0.839; nearly all are a misreading replaced by a published
    form (`309T 310C` to `309d 315.1C`, `310d` to `310C 315d`, `16188d` to `16188T 16189C
    16193d`), whose tokens now count among the private variants. `HOTSPOT_VARIANT` is
    gained where the tract is now written as the hotspots `309.1C` and `315.1C`.
  - The 2,534 sequences of 1000 Genomes phase 3, which carry no insertion: 20, 18, 18 and
    20 rows differ on `rcrs`, `rsrs`, `rcrs17` and mitoLeaf, and 2, 3, 3 and 1 calls move:
    NA19654 from B2 to B2*1 (B2z on mitoLeaf, where mitoLeaf's list has it), HG04209 from
    M39'70 to M39c, and on `rsrs` and `rcrs17` HG03787 and HG03963 from M39'70 to M39b.
  - A FASTA record and an HSD line of the same sequence in the new spelling get the same
    row but for the order of `extra_mutations`: 0 calls differ of 2,533 and of 2,289.
  - An insertion of more than 18 bases in a region is left as the reader wrote it, and so
    is a region with a mixed site or more than two unread bases. A spelling that does not
    give the record's own bases back is refused. The listing depends on the tree: a T
    inserted after 310 on the rCRS is `311T 315.1C` on `rcrs` and `310.1T` on `rsrs`.
  - Known issues, not fixed in this version. An insertion of four or more bases that no
    source publishes can be listed in more pieces than before (50 of the 73,165; no call
    moved). For two of them the score falls with it: MZ459839.1 and MZ460087.1, six C
    inserted after 16195, are listed `16191.1CCA 16192T 16193.1CCC 16194C 16195C` and go
    from 1.000 `high` to 0.500 `low` on every tree, H2a2a1 before and after (TASKS.md
    A45). And an HSD line already written in the published spelling can still carry
    `HSD_UNALIGNED_INDEL`: 17 of the 2,289 phase 3 lines do on `rcrs` and 15 on `rsrs`,
    with the FASTA's call (TASKS.md B25).
  - Cost: the step takes 1.4 to 2.0% of the CPU time of a run of the 2,534 records (0.87
    to 1.23 s of 60 to 62 s, three runs on a shared Linux box) and 2.6% on 3,000 GenBank
    records, which have insertions; a one-record run takes as long as before (0.94 s,
    median of five pairs). End to end, the 2,534 on `rcrs` on one core: 52.59 s before,
    53.42 s after (+1.6%; medians of 5 interleaved pairs on the VM), peak 171 and 173 MB.

- **Calls on complete input can be deeper, on every tree.** A haplogroup is reported only
  if the sample supports its own branch. With a site of the branch observed against it,
  eveHap asked for at least three sites for it and no second one against, and otherwise
  backed off to an ancestor. On complete input that is now a count: the branch is supported
  when more of its sites are for it than against (TASKS.md A42, owner decision of
  2026-12-30). Complete input shows at least 99% of the genome and, for BAM or CRAM, has a
  mean read depth of at least 15x (`docs/thresholds.md`); a plain VCF, which states no
  coverage, counts as complete. Every other input is called as before.
  The two values replaced were chosen on simulated input, and on complete sequences they
  cost depth for no measured gain. Calls moved, base against this change, every one listed
  in `validation/results/a42/moved_calls.tsv`:
  - 1000 Genomes phase 3, 2,534 complete sequences (FASTA): 118 calls moved on `rcrs` and
    81 on `rsrs`, each to a descendant of the old call; no other row differs in any
    column. Against Haplogrep 3.3.2 on the same trees (concordance, not accuracy): 109 and
    77 now equal its call, 3 and 3 are nearer to it, 5 and 1 are deeper than it, and
    HG00543 (`rcrs`), on another lineage than it before, still is: B5a2 now, the node
    whose sequence the tree file says HG00543 is. Less specific than
    Haplogrep 3: 173 to 64 (`rcrs`) and 159 to 82 (`rsrs`). 82 and 47 of the moved rows
    went from `medium` to `high`; 3 on each tree from `medium` to `low` (a backed-off
    call that now stops one step deeper, on a branch with a site against it).
  - Golden 1000 Genomes set, 129 records: 10 moved on `rcrs`, 6 on `rsrs`, 8 on `rcrs17`,
    24 of 387 calls; they are among the rows above.
  - Truth simulation, 80,000 samples, measured with the rule beside eveHap's own before it
    was built: 25 of 12,926 complete samples move, 23 from an ancestor to the exact node,
    1 to a nearer ancestor, 1 from no call to exact, none for the worse; none of the
    67,074 others moves. Run again with both changes built (`331e8ff`): 80,000 calls, 25
    differ from the results before, those 25; exact 54,965 to 54,989.
- **A complete sample is no longer held back below an ancestor it contradicts, unless it
  is nearer the reference.** eveHap reports no haplogroup below an ancestor whose own
  observed sites are all against it (one of them rare on the tree), and backs off above
  that ancestor. On complete input, as defined above, that now applies only to a sample
  with no more variants than it has differences from its best-scoring haplogroup; any
  other complete sample gets the haplogroup whose own branch it supports (TASKS.md A42).
  The rule stays for a sample nearer the reference because the reference's haplogroup
  scores at most 0.5: without it the rCRS with 5459T is D4a1g. Every other input is
  called as before. The owner decided to drop the rule on complete input and approved a
  guard that counted private variants (at most three); the comparison was built in its
  place, because the count let the rCRS with four private variants through, and she
  accepted it the same day ("yes", coord ruling R-148). Calls moved by this, on top of the
  change above, every one listed in `validation/results/a42/a30_rows.tsv`:
  - 1000 Genomes phase 3, 2,534 complete sequences (FASTA): 27 calls on `rcrs` and 24 on
    `rsrs`, each to a descendant of the old call, which is the sample's best-scoring
    haplogroup; no other row differs in any column. Against Haplogrep 3.3.2 (concordance,
    not accuracy): all 27 and 23 of the 24 now equal its call; HG01205 on `rsrs` is
    `L3b1a+16124T!` where Haplogrep 3 has L3b1a. Less specific than Haplogrep 3: 64 to 37
    (`rcrs`) and 82 to 58 (`rsrs`). 23 and 19 went from `medium` to `high`, 2 and 2 from
    `low` to `high`, 1 and 1 from `low` to `medium`, none down.
  - With the change above, 142 calls on `rcrs` and 102 on `rsrs` moved in all
    (`validation/results/a42/moved_calls.tsv`), and 12, 7 and 9 of the golden set's 387
    (4, 3 and 3 by this change).
  - Two things to know. A sample that carries more than half of what a haplogroup
    expects is nearer it than the reference, so the rCRS with all 21 variants of R30b1's
    own branch is R30b1 where it was R. And 13 of the 27 `rcrs` calls (12 of the 24 on
    `rsrs`) name a haplogroup below a branch defined by one insertion or deletion
    (15944d, 2232.1A, 15944.1T, 60.1T) that the sample, read from a FASTA without gaps,
    does not show; Haplogrep 3 makes the same call from the same file.
  - One synthetic sequence a test pinned changes: H3b's sequence with 6776 at rCRS's T was
    H and is H3b, which is Haplogrep 3's call for it on both trees.
  - Both changes together, base `d38594e` against `331e8ff`, every row compared on every
    column but provenance and every moved call listed in
    `validation/results/a42/moved_calls_vm.tsv`. 1000 Genomes phase 3 (2,534 people) on
    `rcrs`, `rsrs` and `rcrs17`: FASTA 142, 102 and 103 calls moved, VCF 147, 107 and 108.
    Reads at 30x or more, on `rcrs` and `rsrs`: 29 and 24 of 828 HGDP BAMs, 28 and 23 of
    500 NYGC BAMs. AADR, 100 ancient BAMs (`rcrs`): 0, the 9 that are complete input
    included. In all, 17,960 calls compared and 813 moved: each on complete input, each to
    a descendant of the old call, none with a lower quality label (579 `medium` to `high`,
    234 unchanged), no new no-call, and no row differing with its call unchanged.
  - The minor-haplotype fields (`minor_haplogroup`, `minor_verdict`) changed in 0 rows of
    every set above: 0 of 15,204 FASTA and VCF rows, 0 of 2,656 HGDP and NYGC BAM rows
    and 0 of 100 AADR rows.
  - Agreement with Haplogrep 3.3.2 on `rcrs` (concordance, not accuracy;
    `docs/accuracy.md`): phase 3 FASTA 2,318 to 2,451 of 2,534, VCF 2,311 to 2,449, HGDP
    reads 761 to 789 of 828, NYGC reads 452 to 477 of 500. Two HGDP calls from reads on
    `rsrs` that equalled Haplogrep 3's are now more specific than it: HGDP01102
    (`D4b2b2b`) and HGDP01386 (`H3am`).
  - The 80,000-sample simulation at `331e8ff` moved the 25 samples above and no other;
    with the rule before A42 walked beside it, the 25 are its only differences.
  - Not measured: CRAM input, and the mitoLeaf tree.
- **A complete sample is still held back below an ancestor it contradicts when one
  recurrent site is all that speaks for the deeper haplogroup.** The change above gave
  HGDP01386, from reads on `rsrs`, the call H3am: it shows every site of H, lacks 6776C,
  H3's one site, and has 182T, H3am's one site, a state the RSRS tree changes to on 10
  branches. Haplogrep 3 calls it H. On complete input a haplogroup below a contradicted
  ancestor is now refused when both hold: no site for it below that ancestor is at a
  state the tree changes to on fewer than 10 branches, and the sites for it do not
  outnumber the sites against over the stretch the old rule would have backed off
  (TASKS.md A42, owner decision of 2026-12-31, coord ruling R-247). The 10 is the number
  the contradicted-ancestor rule already uses for the site against. Calls moved against
  the change above (`331e8ff`), 3 of 18,347 real calls and 0 of 80,000 simulated ones,
  each back to the call before A42 (`validation/results/a42/cumulative/README.md`):
  - HGDP01386, HGDP reads, `rsrs`: `H3am` 0.841 medium to `H` 0.841 medium, Haplogrep
    3's call.
  - HG04182, 1000 Genomes phase 3, FASTA on `rsrs`: `D4j+16311T!` 0.899 medium to `D4`
    0.899 medium. It lacks D4j's one site, 11696A, and has 16311C, a state on 138
    branches. Haplogrep 3 calls `D4j+16311T!` from the FASTA on `rsrs`, and `D4` on
    `rcrs` from the FASTA and from the VCF, as eveHap does there.
  - HG04182, the same person from the VCF on `rsrs`: the same move.
  - No other call differs: phase 3 FASTA and VCF on `rcrs`, `rsrs` and `rcrs17` (2,534
    each), the golden set on the three trees (129 each), 828 HGDP and 500 NYGC BAMs on
    `rcrs` and `rsrs`, 100 AADR BAMs on `rcrs`. No quality label changes, no new no-call,
    and no call on input that is not complete moves. Of the 813 calls A42 moved, 810
    stay.
  - How it was measured: `evehap classify` with this rule built (`5d9c27c`) against
    `331e8ff` on every one of those inputs, rows compared on every column but provenance:
    18,347 calls, the 3 above differ; and on the simulation, 80,000 calls, 0 differ.
    Before it was built the rule was recorded beside eveHap's own call on the same
    inputs: 18,347 calls, 0 differ from what `evehap classify` now gives.
  - Three other rules were measured and not taken. Two that only sum sites for and
    against moved 22 and 181 calls and undid calls Haplogrep 3 confirms. One that compares
    how recurrent the site for and the site against are, with no threshold, moved the same
    3 calls; on made sequences it backed off at 188 haplogroups where this rule does not,
    and Haplogrep 3 calls the deeper haplogroup at 164 of them.
  - Not measured: CRAM input, and the mitoLeaf tree.
- **The row of an HSD line with one of these tokens changes** (TASKS.md B23, B21;
  `docs/notation.md`). On lines without them nothing moves. Against the commit before,
  row by row on every field but provenance: the 2,534 1000 Genomes rows as HSD on `rcrs`,
  `rsrs`, `rcrs17` and a mitoLeaf tree, 0 differ on each; the same file without `3107`
  tokens, 2,534 rows, 0 differ; Haplogrep 3's 120 example rows, 0 differ; the 4 rows of
  the fixture, 0 differ; the 130 rows of another local set, 2 differ, in `warnings` alone,
  both named below.
  - A base written before the position that is not the rCRS base (`A3010G`, `A3010A`) is
    refused aloud: the token is skipped with `HSD_SKIPPED_POLYS`, the note on stderr says
    why, and the position is not observed. It was read as if the base were the reference,
    so `A3010G` listed the rCRS base as a private variant.
  - An insertion not numbered from 1 (`5752.2A` with no `5752.1`) is refused aloud and its
    position is not observed. It was read as `5752.1A`, which moved H40 to H40a.
  - Two insertion tokens that give different bases for one inserted place (`5752.1A
    5752.1C`, `5752.1A 5752.1AA`, `309.1CC 309.2C`) are refused aloud, in either order. The
    last token won in silence, so the call depended on the order (H40 or H40a). Haplogrep
    3.3.2 stops on such a file.
  - An insertion written 5' of a variant the line lists (`16191.1C 16192T`, `5748.1A
    5750G`) is moved 3' along the rCRS up to that position and no further. It was moved past
    it, which stored another sequence: `16191.1C 16192T` became the hotspot `16193.1C` and
    was left out, and H40 with `5748.1A 5750G` was called H40a. A FASTA record of such a
    sequence is not changed by this (TASKS.md B23 gap 6).
  - Two different tokens at one position (`152C 152T`, `152C 152A`, `152C 152d`) are both
    kept, in either order, as Haplogrep 3 keeps them (TASKS.md B23, R-286, R-293): a state
    the called haplogroup expects counts for it, and any other is listed as private unless
    it is the rCRS base or an excluded hotspot. The row carries the new warning
    `HSD_TWO_BASES` and stderr names the tokens, with a link to `docs/notation.md`. The
    last base won in silence and a deletion won over a base, so H's motif with `152C 152T`
    was `H` and with `152T 152C` was `H+152`. 2 of the 130 rows write such a pair (`16183C
    16183d`): their `warnings` gain `HSD_TWO_BASES` and no other field changes.
    At 3107, the rCRS's placeholder, nothing written is read, and the sentence for two
    tokens there (`3107C 3107T`) says so.
  - A lower-case base is read by one rule (TASKS.md B23, R-284), with the new warning
    `HSD_LOWER_CASE` and a sentence on stderr once for the file: the rCRS base (`249a`,
    `c299`), a transition from it (`152c`, `3010a`) or an inserted base (`5752.1a`) in
    lower case is unclear and not scored, since ISFG and EMPOP write a mixture with a
    deletion so; a lower-case transversion (`4763a`) is the firm base, as PhyloTree
    writes it. Every lower-case base was read as firm in silence, so H's motif with `152c`
    was `H+152`; `c299` was skipped as unreadable. A firm token beside an unclear one
    (`152C 152c`) leaves the position unclear. No row of the five sets has a lower-case
    base.
  - A deletion written with a capital `D` (`249D`, `8281-8289D`) is read as before, as a
    deletion, and its row now carries the new warning `HSD_CAPITAL_D`, with a sentence on
    stderr once for the file (TASKS.md B23, R-285): in ISFG and EMPOP notation `D` is A, G
    or T. `249d`, `249DEL` and `249del` carry no warning. No row of the five sets has one.
  - The spellings ISFG, EMPOP and SWGDAM write and Haplogrep's HSD does not are read
    (TASKS.md B21): a deletion as `249-`, `A249-`, `249delA` or `A249del` (a nine-base
    deletion written `8281-` to `8289-` was dropped whole), an insertion as `-315.1C`,
    `315+C`, `309+CC` or `490insT`, and the rCRS base before the position with nothing
    after (`T152`: no difference, the position observed). Each was skipped with
    `HSD_SKIPPED_POLYS` and its position left unobserved. A base written with one of them
    that is not the rCRS base (`C249-`, `C152`) is refused aloud. No row of the five sets
    writes one.
  - A dash directly followed by a deletion written with `d` or `del` 2 to 8 positions on
    (`8281- 8289d`: the range `8281-8289d` with a space in it) is refused aloud, both
    tokens, and every position from the first to the last is unobserved. Read as two
    deletions with the reference between, a line with the nine-base deletion could be
    called another haplogroup in silence (T2b15's motif as T2b); before B21 the dash was
    skipped with `HSD_SKIPPED_POLYS`. Neighbours (`523- 524d`) and a pair
    9 or more apart (`249- 290d 291d`, C1's) are read as two deletions, so a split range
    longer than 9 positions is not detected. No row of the five sets has a dash.
  - Two IUPAC codes at one position join their bases (`247R 247Y`: any base), in either
    order. The last code won.

- **The row of a FASTA record that holds a letter whose upper case is longer than the
  letter changes** (the sharp s and 101 other characters; TASKS.md B22, under "Fixed"). It
  was an internal error or a reading that fell to chance; it is now the defined one, that of
  a record with any other letter that is no base in that place. No real record is known to
  hold one: of the 2,534 1000 Genomes sequences on rcrs and the 129 golden records on rcrs,
  rsrs and rcrs17, 2,921 calls against the commit before, 0 differ.

- **Calls on a mitoLeaf tree change; calls on the bundled trees do not.** A mitoLeaf tree
  (`--tree-type mitoleaf`) has no weights file and was scored with every mutation weighing
  the same. A node that explained one mutation fewer and missed none then beat the node that
  explained one more and missed one: a record with A2d's 6308T and without 16111T was called
  `A2+(64)+@16111`, the branch that reverses 16111T. The tree is now scored with weights
  derived from its own branch counts when it is loaded, by the rule Haplogrep's weights files
  follow: a mutation written on `n` branches weighs `10 - 9 ln(n) / ln(n_max)`, 10 on one
  branch and 1 for the tree's most repeated, a mutation and its reversal counted apart
  (TASKS.md A35, A37; `docs/design/mitoleaf-weights.md`). The rule gives 5,269 of the 5,270
  weights of the bundled `weights-rcrs.txt` from the bundled tree's own counts, 4,560 of
  4,560 of `weights-rcrs17.txt` and 4,555 of 4,588 of `weights-rsrs.txt`. A weights file given
  in Python still wins; the bundled trees and XML `--tree` files are scored as before.
  `weights_sha256`, empty for a mitoLeaf tree until now, is the sha256 of the derived table
  as text (`docs/outputs.md`), and the "Tree:" line says `weighted by its own branch counts`.
  **Reads below 5x are not scored with the derived weights.** A sample read from BAM or CRAM
  reads whose mean depth (the row's `depth`) is below 5 is scored with every mutation
  weighing the same, as before; its row carries the new warning `UNWEIGHTED_LOW_DEPTH` and
  an empty `weights_sha256`. A depth of exactly 5, and every input that is not reads (FASTA,
  HSD, arrays, a VCF whatever its DP), is scored with the weights (owner's ruling, 2026-12-29;
  `docs/thresholds.md`). In the truth simulation of the pinned tree, 40,000 samples scored
  both ways, the derived weights gave 30 more exact calls and 30 more wrong ones (73 against
  43); 33 samples were wrong only with the weights, all of them reads of nominal depth 0.1x
  to 2x, where 69 of 22,400 calls differ between the two scorings. With the floor, by nominal
  depth: 27,992 exact and 41 wrong, against 27,969 and 43 unweighted. For such reads the
  derived weights so move no call: for the fixture BAM ERR1341839 (depth 1.20) the row is
  the one from before the weights, plus the warning.
  Calls moved, base against this change, on the pinned tree (`25b6076`), FASTA input; every
  one is listed in `validation/results/a35/`:
  - 3,000 public GenBank records: 70 calls moved, 55 to mitoLeaf's own placement, 7 away from
    it and 8 between two other nodes (calls that are mitoLeaf's placement: 2,768 before,
    2,816 after; concordance, not accuracy). 2,999 rows differ in some field: the score in
    2,309 and the quality in 181 (156 medium to high, 23 high to medium, 2 others).
  - The 19 reported records and 4 no-calls: 6 of 23 moved. DQ282418.1 and MZ386932.1:
    `A2+(64)+@16111` to A2d. JN655806.1: `L3b1a+@16124` to L3b1a2. JQ702358.1 and MZ387429.1:
    W4a to W9. Each is mitoLeaf's placement. MZ387642.1: K1a26 (high) to K1a+195 (medium);
    K1a36, mitoLeaf's placement, now scores best, and its branch has one site against it.
  - Golden 1000 Genomes set on the mitoLeaf tree: 3 of 129 moved. HG01746: U5b to U5b3a2.
    NA11893: V to `V+@72`. NA18566: C5+16093 to C.
  - Golden set on the three bundled trees: 387 calls, 0 moved, 0 rows differ in any field.
  Not every move is for the better: of the 7 that left mitoLeaf's placement, 4 went to an
  ancestor of it, and JX171088.1 went from H11a2 to H24, which its mutations support less.
  **High-quality calls on another branch from mitoLeaf's placement (neither its ancestor nor
  its descendant) rose from 2 to 12 of the 3,000.** High-quality calls at the placement went
  from 2,087 to 2,219, and at an ancestor of it from 37 to 28. Of the 2, HQ012090.1 is fixed
  and MG660534.1 remains; 11 are new, each medium before. Six are J1c3 records that also
  carry J1c2's 188G: J1c at medium before, J1c2 at high now, and probably wrong, because 188G
  recurs inside J1c3 while no record under J1c2's subclades carries J1c3's 13934T. Two went
  from H1+152 to H23, one from A+152+16362 to `A2+(64)+@153`, and two kept their call,
  `M65a+@16311`, with the label now high. The bundled trees give these 11 records the same
  calls at high (rcrs 11 of 11, rcrs17 10, rsrs 8), so this is the weighted score's
  behaviour, now on the mitoLeaf tree too (`validation/results/a35/README.md`).
  Not fixed: MZ920407.1 (X2m'n; mitoLeaf X2c2) and JQ044839.1 (TASKS.md A38). The
  80,000-sample simulation and the validation sets use the bundled trees.
- A sample at most three private variants from the reference is called the reference's own
  haplogroup, not left without a call (TASKS.md A36). H2a2a1, the rCRS, expects no mutation,
  so it can explain none of a sample's variants and scores at most 0.5 once the sample has
  one the tree knows; any haplogroup carrying that variant ranked above it, the back-off
  from there found nothing supported, and the row was `NA` with `NO_SUPPORTED_NODE` and
  empty mutation lists (rCRS with 2759C started at L0a1a1, 80 mutations away). When the
  back-off places nothing, eveHap now tests the reference's haplogroup by the same rules
  (its own site observed, two sites at low depth in reads, no conflicting ancestor) and
  reports it if it passes and the row would list at most three `extra_mutations` there
  (every listed variant counts, whether the tree knows it or not): score about 0.5, quality `low`, the new warning
  `REFERENCE_HAPLOGROUP_FALLBACK`, the sample's variants in `extra_mutations`, and the
  best-scoring haplogroups in the JSON's `best_haplogroups`. The haplogroup is read from
  the tree (the scored node that expects nothing), so a tree without it is unchanged; a
  sample refused with `ROOT_TOO_DISTANT` is not tested. Moved: the four GenBank records of
  the report, MZ459543.1, MZ459720.1, MZ459980.1 and MZ460456.1, `NA` to `H2a2a1 0.500 low`
  on the mitoLeaf tree and on `rcrs` (4 of 4), and three of them on `rcrs17` and `rsrs`
  (MZ459720.1 was already H2a2a1 there: its 3555C is in neither tree). Nothing else: the
  129 golden records on three trees, 387 rows, 0 differ; a seeded sample of 3,000 GenBank
  records on the mitoLeaf tree, 0 differ; the simulation as measured with the rule patched
  in, 80,000 rows, 0 differ (`validation/results/a36/`). At the commit itself, base against
  fix: 15,344 real-data calls (1000 Genomes phase 3 VCF and FASTA on three trees, HGDP,
  NYGC and AADR BAMs), 0 moved, 0 rows differ; simulation, 80,000 calls, 0 differ. The three
  AADR no-calls of this kind (LesCloseaux13, GoyetQ56-16, I1370) stay `NA`. The limit of
  three was added after review: without it rCRS carrying only the HVS-I variants of an L0
  haplogroup, as a partial sequence filled in with rCRS or a variant-only VCF given without
  `--callable-bed`, was H2a2a1 where 1.3.2 gave no call (75 of the `rcrs` tree's 189 L0
  nodes, 8 to 14 variants listed; with the limit, none). The limit moves no call
  against the rule without it: golden 387 rows, `all23.fasta` 23 rows and 3,000 GenBank
  records on mitoLeaf, 0 differ. Still `NA`:
  such a sample when
  263, H2a2a1's own site, is not observed, or in sparse reads that show 263 and nothing of
  the branch above. rCRS with 5459T is still L3 and with 73G still H, backed off (A40).
  The other rule measured, starting again from the next-best haplogroups, was rejected: to
  reach H2a2a1 for these records it must try four groups, and that gave 101 simulated
  no-calls a wrong call.
- An insertion or deletion of several bases counts once, not once for each base. The tree
  states the 9-bp deletion as nine deleted positions (`8281d` to `8289d`), and a mitoLeaf
  tree an insertion as a slot for each base; each was scored as its own site, in the score's
  weights, in the count that orders tied nodes, and in the supporting and conflicting sites
  of a branch. A sample without the deletion so missed nine sites of a node that has it, and
  showed nine sites for a node that reverses it. Now the positions of a run of deleted
  positions share one event's weight (the mean of their weights) and count, and so do the
  insertions at one anchor. In the score, part of a deletion is that share of it: eight of
  nine deleted bases are 8/9 of the event. In the back-off an event is whole: it counts for
  a branch when at least one of its bases is seen for it and at most one against (a
  deletion an aligner places one base off the tree's), and against the branch when two or
  more are, or the only base seen is. With a base against it and fewer than three for it,
  it is weak support: it adds to a branch's other evidence and cannot place a sample alone
  (one inserted C where a node is defined by two is not that node). The mutation lists still
  name each base. `path_sites`, `branch_sites` and the counts beside them fall for a call
  with such an event on its path (TASKS.md A34).
  Calls moved, base against this change (the lists are in `validation/results/a34/`):
  - Real data, 15,344 calls (the 2,534 samples of the 1000 Genomes phase 3 FASTA and VCF on
    `rcrs`, `rsrs` and `rcrs17`, and 140 BAMs from AADR, HGDP and NYGC): 252 moved, 1,762
    rows differ in some field. FASTA 43, 40 and 45; VCF 42, 39 and 43; BAM 0. The 42 moved
    on the VCF on `rcrs` were checked by hand against the VCF and the tree: each old call
    is an ancestor of the new one, and the VCF gives each sample an explicit reference
    genotype at its lineage's deletion (8281-8289d, 290-291d or 106-111d), which it calls
    for most carriers. 37 carry every defining substitution between the two calls; 5 are
    without one or two. The 30x reads of all 42 show the deletion in essentially every
    read spanning it, so the VCF's reference genotype there is wrong for each and the
    deeper call is the sample's lineage. Of the 43 moved on the FASTA on `rcrs`, Haplogrep
    3 has the old call for 41 and the new one for 2 (DEVIATIONS.md D16); on `rsrs`, of 40,
    the old for 24, the new for 6, neither for 10.
  - Agreement with Haplogrep 3.3.2 on the same input (concordance, not accuracy), measured
    before the change at `b9cabb9` and after it at `20131fb`, the 2.0.0rc1 release proof
    (`validation/results/rc1/`), with 95% Wilson intervals. 1000 Genomes phase 3, 2,534
    people: FASTA on `rcrs` 2,357 (93.0%, 92.0 to 93.9) to 2,318 (91.5%, 90.3 to 92.5); VCF
    on `rcrs` 2,349 (92.7%, 91.6 to 93.6) to 2,311 (91.2%, 90.0 to 92.2); FASTA on `rsrs`
    2,323 (91.7%, 90.5 to 92.7) to 2,295 (90.6%, 89.4 to 91.6). The calls that differ between
    the two runs are the 43, 42, 40 and 39 listed, and no other. The NYGC 30x reads of 500 of
    these people against eveHap's own FASTA calls: 477 (95.4%) to 485 (97.0%, 95.1 to 98.2)
    on `rcrs` and 477 to 483 (96.6%, 94.6 to 97.9) on `rsrs`, the FASTA call having moved to
    the reads'. No call from reads moved, so NYGC and HGDP against Haplogrep 3 (452 of 500,
    90.4%; 761 of 828, 91.9%, on `rcrs`) and AADR (58 of 97, 59.8%) are as they were.
  - Truth simulation, 80,000 calls: 50 rows differ, all BAM cells at 0.1x to 5x; 24 change
    only their quality label, 26 their call. Exact 54,964 to 54,965, less specific 22,147
    to 22,146, NA 2,717 to 2,716, wrong 172 to 173 (L0a1a3 at 0.1x: NA to L0a2c, "low"),
    wrong and "high" 11 to 11, "high" 41,880 to 41,866. At low depth a B4 sample whose
    reads do not show the deletion can stop one branch higher (R or N for B4'5).
  - One core, the 2,534-sample VCF on `rcrs17`: 150.9 s where it took 143.2 s; peak memory
    192 MB as before.
  - mitoLeaf tree (`25b6076`), 11 public GenBank records as FASTA: 11 of 11 moved, each to
    mitoLeaf's own placement or its parent. KF540519.1, KF540523.1, KF540533.1 and
    KF540542.1: B4b1a2g to B4b1a2h. KF540675.1, KF540811.1 and KF540838.1: B4b1a2g to
    B4b1a2b2. KF540810.1: B4b1a2g to B4b1a2b. MT928294.1 and MT928295.1: B4b1a2g to
    B4b1a2i. MN848575.1: A2h to A2af1b.
  - Golden 1000 Genomes set, 129 records on each bundled tree: 4 calls moved on each
    (387 calls, 12 moved; 43 rows differ in some field). HG01323: L3e1e to L3e1e2.
    HG01369: C to C1d1d. NA18541: R+16189 (`rsrs`: R+16189T!) to B4i1. NA19732: C to C1c.
    Each record has the reference bases at a deletion of the lineage it is now called in
    (290-291d, 8281-8289d). On `rsrs` and for
    HG01323 the new call is Haplogrep 3's; on `rcrs` and `rcrs17` the other three now
    differ from Haplogrep 3, which calls C, R+16189 and C as eveHap did.
  - Fast slice of the truth simulation: 680 calls, 0 differ.
- The root's limit of 33 differences, the damage hint that reads the same differences, and
  the count of the root's kept sites (`root_sites`) count a deletion of several bases once
  too, the node's or the sample's (TASKS.md A34). The limit was set beside the longest
  branch counted in states, so nothing it accepted is now refused. Calls moved by this
  alone: the 15,344 real-data calls, 0 rows differ.

### Changed

- `docs/method.md` names Mitotree, links to its repository and cites its preprint, as its
  README asks (owner, R-342, 2027-01-02). It is not bundled, redistributed or converted (CC
  BY-NC-ND 4.0), and eveHap's calls on it have not been measured; no result on it is
  published. Documentation only: no call changes.
- eveHap now holds a compiled module, `evehap._core`, written in Rust (TASKS.md R11). It
  does nothing yet: no call changes (the golden FASTA's 129 records on three trees, 387
  rows, 0 differ from the wheel before). What changes is how eveHap is installed:
  - wheels are per platform, one for every Python from 3.11 on each: Linux x86_64 and
    aarch64 with glibc (manylinux2014) and macOS arm64. There is no wheel for an Intel Mac,
    for Windows or for musl Linux such as Alpine; `pip install evehap` there builds from
    source;
  - installing from source (the sdist, a checkout, `pip install -e .`) compiles the module,
    with maturin in place of setuptools, which pip fetches. It uses the cargo on your path,
    which must be Rust 1.91 or newer (https://rustup.rs). With no cargo on the path it
    does not fail: maturin downloads Rust into your user cache folder (through the
    puccinialin package) and builds with that, unless `MATURIN_NO_INSTALL_RUST=1` is set.
    Either way the Rust compiler needs the system's C linker;
  - the wheel holds the same package files as before, byte for byte, with the compiled
    module and a list of the Rust crates built into it
    (`dist-info/sboms/evehap-python.cyclonedx.json`);
  - the wheels and the sdist carry a third licence file, `THIRDPARTY-LICENSES`: the licence
    texts of the crates the compiled module links (pyo3, pyo3-ffi, libc, once_cell, and
    portable-atomic, which only some platforms link) and the Rust standard library's
    copyright notices. A wheel is about 120 kB larger for it.
- FASTA input is read faster (TASKS.md R13). A record is nearly all reference, and the
  reader made an object for each of its 16,569 positions; it now shares the reference's
  own between records and reads only the columns where a record differs. No call and no
  profile changes: the golden FASTA on four trees and 2,534 1000 Genomes phase 3
  sequences on three, 8,118 calls compared with the reader it replaces, 0 differ, and
  every attribute of every profile is equal on those, on 718 generated records (rotated,
  reverse complement, fragments, gaps, ambiguity codes, lower case, letters outside
  ASCII) and on a slice of the simulation. On a busy laptop, one process: the 2,534
  records 240.6 s to 82.3 s, of it reading 194.9 s to 41.2 s, peak memory 215 MB to 227 MB.
  The gain is for complete
  genomes; a fragment's time is the aligner's and is as before. The figures on the
  benchmark machine are still to be taken. The reader it replaces is still in the package
  as the reference and is not used unless `EVEHAP_FASTA=reference` is set, which is for
  tests, not an option of the command.
- A sample is classified faster (TASKS.md R15). Classifying asked the sample about each of
  the tree's 5,068 informative states three times, and read each observation of a complete
  sequence, 16,569 of them, ten times; each is now done once. No call and no output field
  changes: the golden FASTA on four trees, 2,534 1000 Genomes phase 3 sequences on three, a
  150-sample VCF, the BAM, CRAM, HSD and microarray fixtures, 1,510 simulated samples and
  200 generated FASTA records, 11,131 calls compared with the version before on every TSV
  column and JSON field but the version and the provenance, 0 differ. On a busy laptop, one
  process: the 2,534 records 80.7 s to 58.1 s, of it classifying 37.0 s to 15.0 s, and the
  150-sample VCF 3.7 s to 3.0 s; for a VCF sample classifying falls from 7.0 ms to 3.1 ms.
  The figures on the benchmark machine are still to be taken.
- A multi-sample VCF is read faster (TASKS.md R17). Nearly every cell of such a file says
  only that the sample does not carry the record's ALT (`0`: 99.0% of the 9.9 million cells
  of the 1000 Genomes phase 3 chrMT file), and each was visited for each sample. A cell that
  is `0` in a record whose FORMAT is `GT` alone is no longer visited: what the visit did (the
  record counted as called, its ALT kept as refused for A23's rule) is worked out once a
  sample. Every other cell is read as before, and so is every cell of a record with another
  FORMAT field (DP, AD, GQ, a caller's fraction), of a gVCF and of a run with
  `--callable-bed`. The records are read once for every 512 samples, not every 64, and a
  unit of `--workers` is 512 samples too. No call, no output field and no profile changes:
  the 2,534 samples on rcrs, rsrs, rcrs17 and mitoLeaf, with and without
  `--include-filtered`, 20,272 calls compared with the version before on every TSV column
  and JSON field but the provenance, 0 differ, and 1,200 more on a 150-sample VCF, 0 differ;
  every attribute of every profile is equal to the reader it replaces on those and on 44
  hand-made VCFs (716 samples: every way a genotype is written, multi-allelic sites, ALTs
  two records dispute, indels, filtered records, depths, gVCFs, a BED, BCF, 513 samples).
  On a busy laptop, one process, `--include-filtered`: the 2,534 samples 41.9 s to 10.8 s,
  peak memory 309 MB to 242 MB. The figures on the benchmark machine are still to be taken.
  The reader it replaces is still in the package as the reference and is not used unless
  `EVEHAP_VCF=reference` is set, which is for tests, not an option of the command.
- A FASTA sequence with a base at position 3107, where the rCRS has its placeholder N, is
  read without its observations being put in order a second time (TASKS.md R26). No call
  and no output field changes: the 2,534 1000 Genomes sequences (828 have a base there) on
  rcrs and rsrs and the golden FASTA on rcrs, rsrs and rcrs17, 5,455 calls compared with
  the version before, 0 differ; every attribute of the profile and the order of its
  observations equal to the version before and to the reader kept as the reference on
  4,382 records, 0 differ. On a busy laptop, three runs each, the 2,534 sequences take
  27.9 to 28.2 s where they took 28.7 to 29.2 s.
- Complete sequences are classified faster (TASKS.md R20). A complete FASTA sequence and
  an HSD row of the whole range are the reference at all but about 40 of 16,569
  positions, and classifying read every one of them to find those. It now reads the
  positions where the sample is not the reference, found afresh for each sample. No call
  and no output field changes: the 2,534 1000 Genomes sequences as FASTA and as HSD on
  rcrs and rsrs, the golden FASTA on rcrs, rsrs and rcrs17, generated records, fragments,
  a VCF, two BAMs and a microarray file, 11,431 calls compared with the version before, 0
  differ, with stderr and the exit code the same in all 14 runs; what is read from each
  sample equal to reading all of it on 22,932 readings across four trees, 0 differ. On a
  busy laptop, three runs each, the 2,534 sequences take 25.9 to 26.6 s as FASTA where
  they took 28.8 to 30.2 s, and 9.7 to 10.1 s as HSD where they took 11.8 to 12.2 s. The
  figures on the benchmark machine are still to be taken.
- An HSD file of many rows is read faster (TASKS.md R22). A row with a range is the
  reference at every position it does not list, and an observation was made for each:
  16,568 a row of a complete sequence. They are now made once and shared between rows, and
  a range column is read once for the rows that write it the same way. No call, no output
  field and no reading of any token changes: the 2,534 1000 Genomes phase 3 sequences
  written as HSD rows, on rcrs and rsrs, the fixture and 846 aimed rows on rcrs, rsrs and
  rcrs17, 4,000 random rows and 13 broken files, 15,916 rows compared with the version
  before, 0 differ, with stderr and the exit code the same in all 47 runs; every attribute
  of the profile and the order of its observations equal on 10,173 readings, 0 differ. On
  a busy laptop, three runs each, the 2,534 rows take 12.3 to 12.4 s where they took 86.7
  to 87.8 s (4.9 ms a row for 34.4); peak memory 187 to 198 MB for 190 to 196 MB.
- A FASTA record is placed and cut with less work (TASKS.md R25). The record is not turned
  to look for the other strand where half of its 20-base stretches already match the
  reference as given, the anchors found when it is placed are used again to cut its
  alignment, and a run of matching stretches is known by its two ends. Each rests on a fact
  about the rCRS that is tested (every 20-base stretch occurs once on the circle, and none
  is the reverse complement of one); with a reference for which they do not hold, the
  record is read as before. No call and no output field changes: the 2,534 1000 Genomes
  sequences on rcrs and the golden FASTA on rcrs, rsrs and rcrs17, 2,921 calls compared
  with the version before, 0 differ; and where each record is placed and cut, and every
  attribute of its profile, is equal to the version before and to the reader kept as the
  reference on 22,185 records (those, the rCRS written from each of its 16,569 starts, and
  records made to sit on each rule's edge), 0 differ. On a busy laptop, two runs each, the
  2,534 sequences take 28.3 to 28.8 s where they took 39.4 to 40.3 s.
- A FASTA file is gone through twice, not three times (TASKS.md R19): once for its records'
  ids and lengths, now without building any sequence, and once to read them. No call, no
  message and no refusal changes: the command on 42 odd and broken files (damaged gzip,
  bytes that are not text, an id on two headers, no header) gives the same exit code,
  output, messages and table as the version before in 210 runs; 2,921 calls on the 2,534
  1000 Genomes sequences and the golden FASTA, 0 differ. On a busy laptop, one run each,
  the 2,534 sequences take 39.9 s where they took 41.7 s.
- A FASTA record's alignment is cut into pieces about 500 bases long, not 1,000 (TASKS.md
  R18). The aligner's time is the size of its tables, and a piece half as long is a table a
  quarter the size, or no table at all where the piece differs by a few substitutions only.
  The rule for where a cut may lie is unchanged. No call and no output field changes: the
  2,534 1000 Genomes sequences on rcrs and the golden FASTA on rcrs, rsrs and rcrs17, 2,921
  calls compared with the version before, 0 differ; every attribute of the profile read
  with the old spacing and the new is equal for those records and for 672 generated ones
  (insertions, deletions, duplications, rotated and turned records, fragments, masked
  records); and 6,600 seeded windows with insertions, deletions and duplications beside a
  cut align in pieces exactly as whole. On a busy laptop, one process, one run each, the
  2,534 sequences take 42.7 s where they took 55.6 s. The figures on the benchmark machine
  are still to be taken.
- The compiled scorer hands back less (TASKS.md R21). It made a list of every scoring node
  as a (name, score) pair, about 6,400 a sample, of which a call reads the first tie group,
  the highest score, the called node's score and five other names. It now hands back only
  its scores and its order as bytes, and the pairs are made as they are read; a reader
  that goes through all of them gets the same pairs in the same order.
  `KulczynskiScorer.score_all` returns a list as before. No call and no output field
  changes: 2,534 samples of the 1000 Genomes phase 3 VCF and
  2,534 sequences on rcrs, the golden FASTA on rsrs and rcrs17 and a 150-sample VCF on
  mitoLeaf, 5,476 calls compared with the version before, 0 differ; on the golden FASTA
  both engines agree on 823,020 node scores and 821,944 ranked entries, 0 differ. On a
  busy laptop, one process, one run each: the VCF 10.6 s to 8.6 s, the FASTA 56.4 s to
  54.2 s. The figures on the benchmark machine are still to be taken.
- The compiled module now does its first work: for each sample it scores every node of the
  tree and ranks them, which Python did before (TASKS.md R12). No call changes: 3,071 calls
  compared with the version before (the golden FASTA on three trees, 2,534 1000 Genomes
  phase 3 sequences and a 150-sample VCF), 0 differ, and every node's score is equal to the
  last bit, with its evaluated count, rank and tie group (37.8 million node scores on those
  inputs, the pinned mitoLeaf tree and a slice of the simulation, 0 differ). On a busy
  laptop, one process: 2,534 FASTA records 282 s to 246 s, the golden FASTA's 129 records
  14.0 s to 11.9 s, a 150-sample VCF 5.5 s to 3.7 s, with about 10 MB more memory. The
  figures on the benchmark machine are still to be taken. The Python scorer is still in
  the package as the reference and is not used unless `EVEHAP_SCORER=python` is set, which
  is for tests, not an option of the command.
- An install whose compiled module is missing or was built for another Python or platform
  now says so: `import evehap`, and so every `evehap` command, fails with "eveHap's
  compiled module evehap._core is missing or does not match this install; reinstall
  eveHap", where Python's own message spoke of a circular import (TASKS.md R12). eveHap
  does not run without the module.
- CI tests on macOS only for a release. The macOS run is out of `ci.yml` and in
  `release.yml`, on every supported Python version, and the package is not built or
  published unless it passes. A pull request no longer waits on GitHub's macOS queue;
  contributors run the fast tier on a Mac themselves (`AGENTS.md`).
- JSON `extra_mutations` (and `HaplogroupResult.extra_mutations`) now lists the sample's
  private insertions; it listed substitutions and deleted positions only. An insertion is
  written as an expected one is, at its 3'-most anchor: `10000.1C`, `10000.1CA`; of an
  insertion longer than the expected one, the bases past it (`2156.2A` beside a found
  `2156.1A`). None is listed from microarray input, where the inserted bases are unknown (an
  `N` or ambiguity code, an anchor too few reads span), or for a hotspot (`315.1C`). Deleted
  positions are listed as before, one entry for each position. A reader that counts the
  entries now counts insertions too. No call, score or other field changes: 387 golden rows,
  0 differ; 23 mitoLeaf rows, 3 differ in `extra_mutations` only (TASKS.md G16).
- `evehap classify --tree FILE` with an XML tree that is not the bundled tree of its
  `--tree-type` now warns on stderr, under `-q` too, that the tree is scored with that type's
  weights. Only the `Tree:` information line said so, which `-q` hides. No call changes
  (TASKS.md H11).
- `evehap classify --tree-type mitoleaf` without `--tree` was a usage error (exit 2). It now
  looks for the pinned tree in the data directory and exits 3, naming `evehap download`, when
  it is not there or the file of its name has another sha256 (TASKS.md H11). An empty
  `--tree ""` is a usage error (exit 2) with every `--tree-type`; without one it used to be
  read as no `--tree`. `evehap download` no longer requires `--outdir`. No call
  changes: the bundled trees and a `--tree PATH` run are read as before.

- Scoring a sample against the tree is faster: `score_all` looks each distinct tree state up
  once a sample (5,068 on the rCRS tree) where it looked one up for every node that expects
  it (about 207,000). On one core of a 44-core VM the 2,534-sample 1000 Genomes phase 3 VCF
  takes 369 s where it took 545 s, and the same samples as FASTA 819 s where they took 959 s;
  peak memory rises by 15 MB (TASKS.md R5). No calls change: 95,404 calls compared, 0 differ.
- Reading a FASTA is faster: a piece of a record as long as its piece of the reference,
  with at most 7 mismatches, has one best alignment, the one with no gap, and is no longer
  handed to the aligner. The 2,534 records of the 1000 Genomes phase 3 FASTA take 632 s on
  one core where they took 857 s (TASKS.md R6). No calls change: 95,344 calls compared,
  0 differ.
- Each run starts about 0.4 s sooner: rooting the tree parsed every state key of every node
  to ask whether it was an insertion, and now parses only a key that can be one (TASKS.md
  R7). No calls change: 15,344 calls compared, 0 differ.
- Reading a VCF with many samples is faster and takes less memory: what a record's ALT
  means and how a genotype without allele depths reads are worked out once a record, where
  they were worked out again for every sample. The 2,534-sample 1000 Genomes phase 3 VCF
  takes 162 s on one core where it took 362 s, and peak memory falls from 311 MB to 205 MB
  (TASKS.md R8). No calls change: 95,344 calls compared, 0 differ.
- Each run starts sooner: the tree's tables are built with one replay of each node's path
  where there were two. A one-sample run takes 1.8 s on one core of the VM where it took
  3.3 s; memory is unchanged (TASKS.md R10). No calls change: 95,344 calls compared, 0 differ.

### Removed

- **Breaking:** `classify --reference` and `info --reference` are removed, as 1.1.0 said they
  would be (TASKS.md M6). Since 1.1.0 the option changed no call: every input is read, and a CRAM
  decoded, with the bundled rCRS. Giving it is now a usage error, exit 2 (`No such option
  '--reference'`); leave it out. The pipelines no longer take `reference` (Nextflow
  `--reference`, Snakemake `reference:`), and ignore one left in a configuration. A row's
  provenance `reference` is always `rcrs`. `validation/run_validation.py` no longer reads a
  `--reference` after `--`. No call moves.

### Fixed

- eveHap now requires pysam 0.23.0 or later; it asked for 0.21.0 (TASKS.md B29). **With an
  older pysam, every eveHap up to and including 1.3.2 can call a sample wrongly from a
  malformed VCF, with exit 0 and no warning.** pysam 0.21.0 reads a POS such as `3x97` as
  position 3, and pysam 0.21 and 0.22 read a record line that has spaces for tabs, or
  starts with a NUL byte, as another contig's and pass over it: a one-sample VCF that is
  `U5a'b 1.000 high` was called `U 1.000 high` when the five records that decide U5 were
  written so, uncompressed, bgzipped or gzipped. pysam 0.23.0 refuses these records, and
  the file is then one failed row. A sound VCF is read the same by every version. If you
  run eveHap 1.3.2 or earlier, check `python -c "import pysam; print(pysam.__version__)"`
  and upgrade pysam if it prints less than 0.23.0. Tests now hold that such records are
  refused, so a later pysam that read them again would fail them.
- `--workers N`, N above 1: a run whose parent process alone was killed (`kill PID`, or
  anything that signals the parent's process id alone) left its N worker processes and
  the pool's tracker process running for good, about 150 MB each (TASKS.md R30). Each
  worker now notices that its parent is gone and ends: within 0.1 s of SIGKILL, SIGTERM
  and SIGHUP on a laptop and on Linux, and held to 10 s by the tests. No signal handler
  is set, so a run under `nohup` goes on after a hangup as before, the parent still dies
  by the signal it was sent, and Ctrl-C still exits 130 with the rows finished. No
  output changes: 30,580 rows in 20 runs on 1, 2 and 4 workers (an HSD, a FASTA, a VCF
  and two BAMs) against the commit before `--workers` was touched, 0 differ (TSV, JSON,
  stdout, stderr, exit code). After such a kill Python's resource tracker may say
  one line on stderr as it removes the semaphores the parent left ("resource_tracker:
  There appear to be 5 leaked semaphore objects"). Not covered: a stopped parent
  (SIGSTOP) is alive, so its workers wait.
- A VCF compressed with plain `gzip` rather than `bgzip` is now read (TASKS.md B26; owner
  decision of 2027-01-02). It was one failed row that said "unexpected error
  NotImplementedError: seek not implemented in files compressed by method 1 (a bug in
  eveHap ...)". It now gives the rows of the same VCF bgzipped or uncompressed, byte for
  byte, from `classify` and `info`, on any number of workers: compared on VCFs of 1, 2
  and 1,100 samples and on the 1000 Genomes phase 3 chrMT VCF (2,534 samples), 0 rows
  differ. The file is decompressed as it is read (htslib reads it from an open
  descriptor), so no copy of it is written; an index left beside it is not used. Gzip data
  that is cut short or damaged is one failed row that says which, and exit 1, never a
  call from the part that could be read: 54 cut and damaged copies of a one-sample
  all-sites VCF, both readers, 108 runs, 0 calls. One cut cannot be seen by any tool, a
  file of several gzip members cut exactly between two (`docs/inputs.md`). A few gzip
  files that `gzip -dc` reads are refused with one failed row in plain words: zero bytes
  after the data, a VCF gzipped twice, a gzip header of thousands of bytes
  (`docs/inputs.md`). Refusing a file gzipped twice closes a wrong call that an earlier
  build of this change made and no release had: a bgzipped VCF cut between two blocks and
  then gzipped was called from what was left with exit 0 (in the review's case `HV+73
  0.864 medium` for a sample that is `U5a'b 0.981 high`). A bgzipped
  VCF is read as before: 1,100 and 2,534 rows compared with the version before, 0 differ.
- `--workers` on a multi-sample VCF: a worker process that stopped (killed for memory, a
  crash in a library) while the run was handing over the next batch ended the file with
  "unexpected error BrokenProcessPool ... (a bug in eveHap ...)" and dropped the rows of up
  to three batches that were already finished. The file now ends as designed: the rows
  of every finished batch before the break, then a failed row saying that a worker process
  stopped and how many samples were finished (TASKS.md R3).
- A FASTA record holding a letter whose upper case is longer than the letter is read as a
  record holding any other letter that is no base (TASKS.md B22). There are 102 such
  characters: the sharp s (U+00DF, upper case `SS`), U+0149, U+01F0, the ligatures U+FB00
  to U+FB06 and others. The reader upper-cased the record whole, which made it longer, and
  used positions of the longer text in the record itself. Depending on where the
  alignment's cuts fell, the record stopped with `unexpected error ValueError: zip() argument
  2 is longer than argument 1 (a bug in eveHap ...)`, or was read with every piece after the
  letter a base off (a false insertion about every 1,000 bases), and the sharp s was read as
  the code `S` twice, a mixed site. Such a letter is now one character that is no base and
  no code, exactly as an `é` in its place already was: 3 letters in 84 generated records of
  seven kinds, with the alignment cut every 1,000, 500 and 250 bases and not cut at all,
  1,008 readings, each equal in every attribute to the record with `é` there. The rows that
  change are under "Results change".

- On a mitoLeaf tree, a BAM or CRAM row that was not scored at all (`TOO_FEW_SITES`) no longer
  carries `UNWEIGHTED_LOW_DEPTH`, and its `weights_sha256` is the run's (the derived table's),
  not empty: as a row without data already was, and as such a row on a bundled tree names
  that tree's weights file. No call changes.

## [1.3.2] - 2026-12-13

### Fixed

- Every `evehap` process loaded numpy at start, through Biopython's aligner and parasail,
  and numpy's OpenBLAS started a thread per core: on a 44-core machine about 3 s of CPU in
  each process, BAM and VCF runs included, competing with the run where a job gets one CPU.
  The aligners now load only when a FASTA record or a read across an indel region is
  aligned, and then with one thread, unless `OMP_NUM_THREADS` is set (TASKS.md L18). No
  calls change.

## [1.3.1] - 2026-12-12

### Fixed

- The Snakemake pipeline skipped, without a word, every input it did not name in lower case
  with `.bam`, `.cram`, `.vcf`, `.vcf.gz`, `.fasta` or `.fa`: `sample.BAM`, `.fna`, `.fas`,
  `.fsa`, gzipped FASTA (`.fa.gz` and the rest), `.bcf`, `.vcf.bgz` and `.hsd` files in
  `input_dir` were never classified (TASKS.md L14). It now collects every file whose name, in
  any case, ends with a suffix evehap reads by name, and prints a warning naming each other file
  it left out, with how to convert a `.sam` to BAM. Not named: index, checksum and dictionary
  files (`.bai`, `.tbi`, `.fai`, `.md5`, `.sha256`, `.dict` and the like), hidden files and
  directories (a macOS `._x.bam` is passed over, not classified), and the pipeline's own
  outputs when `outdir` is `input_dir`. A `.txt` or `.csv` microarray export is still not
  collected, as only its content tells its format: classify it on its own. `damage_filter: true`
  withholds `--damage-filter` from VCF, FASTA and HSD names in any case, and the `all_damage`
  target takes upper-case BAM and CRAM names too. No call changes: which files are classified
  changes, not how. What this does to an existing run:
  - A file ignored before (an `.hsd`, `.bcf`, `.fna` or `.fa.gz`; for example a reference genome
    such as `hs37d5.fa.gz` left in `input_dir`) is now classified and adds rows to
    `all_haplogroups.tsv`.
  - Two inputs that now share a sample id across suffixes (`x.bam` beside `x.fa.gz` or
    `x.hsd`) stop a run that used to complete.
  - `.chrM`, `.chrMT` and `.MT` are stripped from the sample id in any case, so `X.CHRM.BAM`
    is sample `X` (was `X.CHRM`): that input's output files are renamed. Lower-case names keep
    their ids, but for a trailing `.mito`, which L15 strips too (below).
- A BAM or CRAM whose read groups name no sample took its `sample_id` from its file name less
  `.chrM`, `.chrMT`, `.MT` or `.mito` only as spelt so: `X.CHRM.bam` was `X.CHRM`, while the
  Snakemake pipeline wrote it to `X.haplogroup.tsv` (TASKS.md L15). evehap now strips them in
  any case, keeping the rest of the name as written: `X.CHRM.bam`, `x.chrm.bam`, `a.Mt.cram`
  and `a.MITO.bam` are `X`, `x`, `a` and `a`. Names spelt as before (`ERR1341839.chrM.bam`,
  `a.MT.bam`, `a.chrMT.cram`, `a.mito.bam`) keep their ids, and a read-group sample name
  still wins over the file name (`--sample-id` is refused for BAM and CRAM, as before). A name
  that is the suffix alone keeps it: `.chrM.bam` is `.chrM` (was the empty id). The Snakemake
  pipeline now strips `.mito` too. The Nextflow pipeline named its output files after the
  input's name less `.bam`, `.cram`, `.vcf.gz`, `.vcf`, `.fasta` or `.fa` in lower case, then
  less `.chrM`, `.chrMT` or `.MT` as spelt so; it now strips the longest suffix evehap reads by
  name (every BAM, VCF, FASTA and gzipped-FASTA suffix, and `.hsd`), then `.chrM`, `.chrMT`,
  `.MT` or `.mito`, each in any case, as the Snakemake pipeline does. So each pipeline's output
  file names the row's `sample_id`. No call changes; no tracked fixture or validation row
  moves. What this does to an existing run:
  - evehap's `sample_id` column: a lower-case `.mt` is stripped now, so `sample.mt.bam` is
    `sample` (was `sample.mt`), as are the other-case names above.
  - Renamed Snakemake outputs: `a.mito.bam` writes `a.haplogroup.tsv` (was
    `a.mito.haplogroup.tsv`).
  - Renamed Nextflow outputs: `a.mt.bam` and `a.mito.bam` write `a.haplogroup.tsv` (were
    `a.mt` and `a.mito`), `X.BAM` writes `X.haplogroup.tsv` (was `X.BAM.haplogroup.tsv`),
    `X.CHRM.bam` writes `X`, and `a.fa.gz`, `A.FNA`, `x.vcf.bgz` and `s.hsd` write `a`, `A`, `x`
    and `s` files (each was the whole name).
  - A name that is a contig suffix alone (`.chrM.bam`, reached only as a path given by hand,
    as both pipelines pass over hidden files) writes `.chrM.haplogroup.tsv` in either
    pipeline, where it wrote `.haplogroup.tsv`.
  - Runs that now stop on a sample-id clash: in Nextflow, any two inputs whose names differ
    only in an input suffix, or in a contig suffix, in any case: `a.fa` beside `a.fa.gz`,
    `a.vcf` beside `a.bcf`, `a.bam` beside `a.CHRM.bam`, `a.mt.bam` or `a.mito.bam`, and
    `A.bam` beside `A.BAM`. Snakemake has clashed on input suffixes and on `.chrM`, `.chrMT`
    and `.MT` in any case since L14 (above); it now clashes on `.mito` too, in any case
    (`a.bam` beside `a.mito.bam` or `a.MITO.bam`).
- The Nextflow pipeline staged an input's index, and ran the damage step, only for a name in
  lower case: `X.BAM` got no `X.BAM.bai` beside it (on a file system that tells case, evehap
  then reads it without an index) and no `damage/X.damage.txt`, without a word (TASKS.md L15).
  `.bam`, `.cram` and `.vcf.gz` are now matched in any case, in the index staging, the damage
  step's filter and its `when:`.

## [1.3.0] - 2026-12-11

### Added

- Test releases: a pre-release tag (`v1.4.0rc1`) publishes to TestPyPI, never to PyPI, and the
  release workflow then installs it from TestPyPI in a new environment and runs it. eveHap's own
  wheel is the only file taken from TestPyPI; its dependencies come from PyPI. A pre-release tag
  may be on a work branch; a final release tag must still be on `main`.

### Changed

- An option that would do nothing is a usage error (exit 2) that says why, raised before any input
  is read or any file downloaded (TASKS.md M6; the audit of every option against every input
  format is `docs/review/m6-option-audit.md`). Commands that ran before and now exit 2:
  - `classify --include-filtered` with any input that is not a VCF (BAM, CRAM, FASTA, gzipped
    FASTA, HSD, microarray): only a VCF has a FILTER column, and the option was recorded in the
    row's provenance as `include_filtered=on` for inputs it never touched. The message names the
    input and its format. `evehap.classify(path, include_filtered=True)` raises `ValueError` for
    such a file. As for the read options, `--sample-id` and `--callable-bed`, one input the
    option cannot use refuses the whole run.
  - `download --list` with `--category`, `--resource`, `--force` or `--check-updates`, none of
    which it read (`--list --category reference` listed instead of refusing).
  - `download --check-updates --force`: `--check-updates` downloads nothing.
  - `download --resource` with `--category`, which `--resource` overrode; refused when
    `--category` is given, whatever its value.
- In a batch of several inputs, the refusal of an option one input cannot use (`--damage-filter`,
  `--library-type`, `--min-depth`, `--min-major-fraction`, `--sample-id`, `--callable-bed`,
  `--include-filtered`) also says to classify the inputs that can use it in a run of their own,
  beside leaving the option out.

No call changes: the fixtures (6 BAM and CRAM files, the HSD, 2 array exports, the 129-record
golden FASTA, a VCF and a gVCF) under rcrs, rsrs and rcrs17, TSV and JSON, with the options
that still apply, give 936 rows against 1.3-work (747c406), 0 differ on any field but provenance.

### Fixed

- The Nextflow and Snakemake pipelines failed every FASTA or VCF sample with exit 2 when
  `damage_filter` was set, because they passed `--damage-filter` to every input (in 1.2.0);
  Nextflow failed every BAM and CRAM sample the same way when `sample_id` was set. Nextflow now
  withholds an option only from an input whose name says it cannot use it, in any case:
  `--damage-filter` from names ending `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf`, `.fasta`, `.fa`,
  `.fna`, `.fas`, `.fsa` (each also gzipped) or `.hsd`; `--sample-id` from `.bam` and `.cram`.
  Every other name, `.txt` and `.csv` included, gets the option, and `classify` refuses it with
  exit 2 if the content shows a format it does not apply to. Snakemake collects only `.bam`,
  `.cram`, `.vcf`, `.vcf.gz`, `.fasta` and `.fa` files and passes `--damage-filter` to the
  `.bam` and `.cram` ones.

## [1.2.0] - 2026-12-11

### Added

- `evehap.classify(path, tree_type=..., ...)`, one public entry point for Python (TASKS.md I1).
  It returns the rows `evehap classify PATH -q` writes for one input file, `tree` and
  `provenance` included; its keywords are the command's options with their defaults. The
  command and the function share the steps that check the options, load the tree and read the
  input, so their rows cannot differ: `tests/test_api.py` compares their TSV and JSON text on a
  BAM, an HSD and an array export. It raises `FileNotFoundError` or `PermissionError` for a
  path the command refuses, `ValueError` where the command exits 2 (the new
  `evehap.errors.OptionError`, also for a keyword of the wrong type or range, such as
  `min_depth=1.5` or `top_n="3"`) and the new `evehap.errors.ReferenceDataError` where it exits
  3. It leaves `sys.stderr` alone, so calls from several threads at once are safe; the steps
  it shares with the command are in `evehap/run.py`, which neither exits nor uses click, and
  both take their choices and ranges from one table there. `docs/python-api.md` and the skill's
  `python-api.md` lead with it. Calls do not change: on every fixture input (4 BAMs, the CRAM,
  the HSD, 2 arrays, the golden FASTA) under rcrs, rsrs and rcrs17, TSV and JSON, with and
  without `--damage-filter` on the BAMs and the CRAM, 870 rows, 0 differ (provenance too); the
  85 error triggers give the same exit codes and messages.

- `--tree-type rcrs17`: PhyloTree Build 17 rooted at rCRS, the tree whose names AADR and most of
  the literature use (TASKS.md E6). It is Haplogrep 3's `phylotree-rcrs` (genepi/phylotree-rcrs-17
  at release 17.3, MIT, 5,435 haplogroups), bundled with its weights like `rcrs` and `rsrs`, so it
  works offline. The Nextflow and Snakemake pipelines accept it. On the 129 golden 1000 Genomes
  records it agrees with Haplogrep 3.3.2 on the same tree for 116; the 13 others are listed with
  their `DEVIATIONS.md` entries. `docs/method.md` now says which tree is current and that names
  differ between trees. Calls on `rcrs` and `rsrs` do not change: the golden set gives the same
  rows on both trees as before. A `--tree` file that is the Build 17 rCRS tree, given without
  `--tree-type rcrs17`, is warned of on stderr, since it is then scored with another tree's
  weights; the exit code does not change.
- `tests/fixtures/README.md` records where each test fixture came from (TASKS.md E7): the two
  BAMs are the mtDNA reads of ENA runs ERR1341819 (GoyetQ56-16) and ERR1341839 (Vestonice15),
  study PRJEB13123 (Fu et al. 2016), with sample accessions, submitted files, terms and sha256.
  A test checks every fixture is listed with its sha256. The BAMs are unchanged.
- Haplogrep 3's tree files and alignment rules ship in the package (TASKS.md E5):
  `evehap/data/phylotree/tree-rcrs.yaml` and `tree-rsrs.yaml` (whose `hotspots` lists are the 13
  polys eveHap leaves out; a test checks the lists are the same), byte-identical to
  genepi/phylotree-fu-rcrs at 75fde97 and genepi/phylotree-rsrs-17 at 1b6e677, and Haplogrep 3's
  current `rules.csv` (genepi/phylotree-rcrs-17 at 4fc8e79, as at fu-rcrs 1.3), all
  MIT, with source, commit and sha256 in `evehap/data/NOTICE` and `evehap version`. eveHap does
  not read `rules.csv`: it still moves each indel to its 3'-most placement (A13). No call changes.
- A heteroplasmy and contamination summary on every row (TASKS.md H3). JSON `mixed_site_list` lists
  the sites `mixed_sites` counts, with their alleles and, for reads and VCF allele fractions, the
  major and minor allele, their shares and the depth. Where three or more minor alleles are measured
  (BAM/CRAM, VCF with `AD` or a known caller's `AF`), they are read as one haplotype and classified:
  `minor_haplogroup`, `minor_support` and `minor_conflict` (the minor alleles it carries and does
  not), and `minor_verdict` (`second_haplotype`, `not_shown`, `too_few_sites` or `not_measured`;
  `not_measured` for FASTA, HSD, arrays and a VCF sample without `AD` or a known caller's `AF`,
  with mixed sites or none).
  With `--damage-filter`, `damage_removed_mixed_sites` counts the sites the filter stopped being
  mixed. The five fields are new TSV columns after every existing one; the text format adds a
  `Second haplotype:` line. In the truth simulation `second_haplotype` (a minor haplogroup that is
  neither the call nor an ancestor of it and carries at least 3, and 75%, of the minor alleles)
  marks 348 of 800 samples with 15% of reads from a sister haplogroup, 761 of 800 with 15% from a
  distant lineage, and none of 8,000 unmixed ones (docs/method.md, "Mixed sites and a second
  haplotype"). It is computed after the call, from a copy of the sample, and moves no call: over the
  80,000-sample truth simulation, 0 rows differ from e14ec78 on any of the 37 existing fields; over
  1,528 samples from 1,428 real BAMs (AADR 100, the same 100 again with `--damage-filter`, 1000
  Genomes NYGC 500, HGDP 828; 148 runs, all exit 0), 0 differ on any existing JSON field but
  provenance. `second_haplotype` marks 1 of 500 1000 Genomes samples, 1 of 828 HGDP and none of the
  AADR's. The simulation's run time rose by about 2.6%.
- `classify --json-output FILE` writes the rows as JSON too, from the same run (TASKS.md H7):
  `-o results.tsv --json-output results.json` gives, byte for byte, the files a TSV run and a JSON
  run give, classifying each sample once. The main output keeps its `--output-format` and may be
  stdout; `--top-n` is accepted with it. A `--json-output` that is the `-o` file or an input is
  refused (exit 2). Interrupted, both files get the rows finished. No call changes.
- A withdrawn-data guard (TASKS.md M8). AADR v66.p1 withdrew the 161 present-day genomes of
  Jacobs et al. 2019 that v62.0 and v66.0 held. `validation/aadr_withdrawn_v66p1.json` lists them
  as SHA-256 hashes only; `tests/test_withdrawn_data.py` fails if any tracked file or path names
  one (also inside a file name such as `ID.DG.bam` or `ID_mt.fa`), or points at a v62.0 or v66.0
  file, and checks that the AADR validation read v66.p1. The AADR selection script
  (`validation/results/aadr/aadr_select.py`) refuses an annotation older than v66.p1 and drops a
  withdrawn individual. No call changes.
- Project instructions for agents (TASKS.md M9): `AGENTS.md` (setup, the test tiers, lint, the
  working rules, how a change in calls is proven, data rules, release steps), imported by
  `CLAUDE.md`. `tests/test_agent_instructions.py` checks that every path and command it names
  exists and that its list of files carrying the version is the list that does.
- `DEVIATIONS.md`: every place where eveHap's call can differ from Haplogrep 3's by design (14
  entries), each with what differs, why, and the tests that pin it. A test checks that every cited
  test exists. The Haplogrep 3 rerun behind D5 (back mutations) is in
  `validation/results/1kg-phase3/rsrs-same-letter/`.
- Golden tests against Haplogrep 3: 129 public 1000 Genomes phase 3 sequences, bundled in
  `tests/fixtures/golden/`, are classified on both trees and compared with Haplogrep 3.3.2's calls.
  Exact agreement must stay at or above 110 (rcrs) and 70 (rsrs) of 129, and every disagreement
  must be one listed, with its `DEVIATIONS.md` entry. The set is weighted towards disagreements.
- VCF coverage from gVCF reference blocks and a callable-regions BED (TASKS.md H1). A gVCF's
  reference blocks (ALT `<NON_REF>`, `<*>` or none, with INFO `END`, and a reference genotype)
  and its records are the positions it observes; any other position is unobserved, not the
  reference, and the coverage is measured (TSV, JSON, text and `evehap info`). A block whose
  `GQ` or least depth (FORMAT `MIN_DP`, else `DP`; INFO `MIN_DP` for a one-sample bcftools
  gVCF) is 0 observes nothing, and so does such a reference call on any record of a gVCF; a
  filtered block is skipped unless `--include-filtered`. `classify --callable-bed FILE` does the
  same for any VCF: only the BED's mtDNA positions are observed, and calls outside them are not
  scored; a sample with no called record in the BED is `NA` with `NO_CALLED_RECORDS`. A plain
  VCF without a BED is read as before. `DEVIATIONS.md` D15.

### Results change

- A gVCF's call can change: positions outside its blocks and records were read as the
  reference, and its coverage was not measured (so never scaled the score or warned
  `LOW_COVERAGE`). A plain VCF's calls do not change: the 1000 Genomes phase 3 VCF (2,534
  people, both trees) and the truth simulation's VCF cells give the same rows as before.

### Changed

- One resolver for the bundled data (TASKS.md I1): `evehap/resources.py` names every bundled
  file, where seven modules found the package directory for themselves, and
  `evehap.core.roots.rcrs_sequence` is the one reader of the bundled rCRS, where the BAM and
  FASTA readers had their own. From Python, `FASTAAdapter(reference_path)` now aligns samples to
  the bundled rCRS, as the BAM and VCF readers already read every input against it;
  `reference_path` must still exist and must hold the rCRS, plain or compressed, read as a
  sample FASTA is, with no index written beside it (`InputError` naming the file and the fix
  otherwise, also when it cannot be read), and the command line always passed the bundled rCRS. The
  provenance names a `--reference` that is a link to the bundled rCRS `rcrs`, as it names the
  bundled file. The
  bundled paths are resolved, so `evehap version` names the package directory through any link.
  When a run has two refused options, the one reported first can differ: the checks `evehap
  classify` shares with `evehap.classify` (`--damage-filter` and the read options,
  `--sample-id`, `--callable-bed`, `--tree-type` with `--tree`, `--root`) now all come before
  its own (`--output` or `--json-output` naming an input, `--top-n` without JSON output).
- Scoring is about three times faster (TASKS.md F2). An observation finds its major allele once,
  not each time it is asked (36.5 million times for the 129 golden 1000 Genomes records), and the
  scorer reads each node's insertions, weights and path length once per scorer, not once per
  sample. On the golden records, with the tree loaded, classifying takes 0.062 s a sample on
  `rcrs` (was 0.162), 0.044 on `rsrs` (0.155) and 0.042 on `rcrs17` (0.131); the whole CLI run
  of the golden FASTA takes 24 s on `rcrs` (was 37), reading the sequences now most of it. No
  call or score changes: against 1.2-work (c8eab22), the 9 fixture inputs and 11 simulated ones
  under `rcrs`, `rsrs` and `rcrs17`, 537 rows in TSV and in JSON, 0 differ on any field but
  provenance, and JSON's alternative scores are equal to the last bit.
- Errors say what to do (TASKS.md M7, after popmix). Each names the file, the line, record or
  sample where one applies, what was expected, and what to do: `leave --sample-id out`,
  `samtools index reads.bam`, `bcftools view FILE > /dev/null`, `leave --tree out to use the
  bundled tree`, `give a VCF of the calls instead, or a shorter sequence`. A BAM without an
  index said "Failed to count coverage for MT: fetch called on bamfile without index"; a BAM
  whose index cannot be read now says so, not that it has none. `info` now names the file and
  sample of a sample it cannot read. An HSD line's skipped polymorphisms (HSD_SKIPPED_POLYS) are
  named in a warning on stderr, the first five and how many more; the row is unchanged. Of 85
  errors triggered from the command line (`tests/error_triggers/`), 61 messages changed; no
  exit code and no call changed. `tests/test_error_sites.py` counts the 225 error sites in 133
  functions and fails when a function's count changes, or when a function with a site has
  neither a trigger that reaches it nor a stated reason (Python API only, a bug, a download,
  bundled data, or no trigger yet).
- With `--tree`, the provenance `options` field (TSV, JSON) records `tree_type=...`, the tree
  type the file was read as and whose weights scored it (TASKS.md E6): the `tree` field holds only
  the path. Only that field changes; no call does. Rows from a bundled tree are unchanged.
- One copy of the data, in the package (TASKS.md E4). The repository's root `data/` (6.9 MB)
  is gone: its trees, weights and `rCRS.fasta` were copies of `evehap/data/` (`tree.xml` and
  `weights.txt` were the rcrs files under a second name), `rCRS_MT.fasta` and `rCRS_chrM.fasta`
  were the rCRS under other contig names that nothing read, and `RSRS.fasta.fai` indexed a file
  that was not there. The tests read `evehap/data/`, and the microarray test's rsID table moved to
  `tests/fixtures/dbsnp/`. The wheel and sdist never held root `data/`; they are unchanged by
  this. No call changes.
- A short README, about 1,150 words where it was 13,560 (TASKS.md D7). It says what eveHap does,
  how to install it, shows two real runs on the test fixtures and one table of how far to trust
  the calls, and names yallHap and popmix as the suite's other tools. The reference moved to
  `docs/`: `cli.md` (every command and option), `inputs.md`, `outputs.md` (every field and
  warning code), `method.md` (scoring and back-off, reference sequences, trees, damage
  filtering), `accuracy.md`, `thresholds.md` and `python-api.md`, each with a readability pass
  that keeps every fact. One was wrong: parasail installs only on x86-64, and pip builds it from
  source only on musl Linux, where 1.3.4 has no wheel; other machines run without it. A test
  checks every link and anchor. The pipeline section was a copy of `pipelines/README.md`, and testing and
  layout are in `AGENTS.md`. The package's Documentation link points at `docs/`. No call changes.
- The Nextflow and Snakemake pipelines classify each sample once: with `--json` / `json: true`
  the TSV run also writes the JSON result (`--json-output`), where a second run of evehap wrote it.
  Snakemake's `classify_json` rule is gone; `classify` makes both files.
- VCF: a genotype of two base alleles with no allele depths or allele fractions eveHap can read
  (a bare `0/1`, `1/2`, or an AF from an unknown caller) is reported as a mixed site: counted in
  `mixed_sites`, with the `HETEROPLASMY` warning, as an ambiguity code in FASTA or HSD is counted
  (there with `AMBIGUOUS_BASE`). It was left unobserved and not reported. It is still not scored,
  and the same positions are unobserved, so no call, score or quality changes. A genotype with a
  missing allele (`./1`) or a non-base allele stays unobserved and unreported (TASKS.md M5).

- Typed mutation states (TASKS.md I3). `evehap.core.polys` has `Substitution(position, base)`,
  `Deletion(position, end)` and `Insertion(position, index, bases)`, frozen dataclasses for
  the state a mutation reaches; each has `key` (`G`, `-`, `.1A`, what eveHap scores by) and
  `poly` (`73G`, `8281-8289d`, `2232.1A`, as output spells it). `state_of(position, key)` reads
  a key back. `Mutation.state` is a property: the state it writes, typed (for a back
  mutation, the letter written; None for a notation that states none, such as `16172Y`);
  `state_key` and `canonical` are written from it, unchanged. For
  Python users: `evehap.core.polys.split_insertion_key` is gone (use `state_of`, an
  `Insertion` for an insertion key); `evehap.adapters.hsd.parse_polymorphism` returns (the
  reference base written or None, the typed state) in place of `(position, ref, alt, kind)`,
  and `insertion_index` is gone; `deleted_positions` takes the parsed `Deletion` and the text.
  A `Mutation` of kind `insertion` built by hand with no `insertion_index` now keys as `.1A`
  (it was `.NoneA`), the slot `matches` and the path replay already read it in; every
  parser sets the index. No call, score or output changes.

- Python users (TASKS.md I4): `HaplogroupResult` and `PhyloNode` are frozen dataclasses.
  Assigning a field now raises `dataclasses.FrozenInstanceError`; build a changed copy with
  `dataclasses.replace`. A `PhyloNode`'s `children` and `defining_mutations` lists are still
  filled in place as a tree loads. Code moved out of the four modules over 800 lines (`cli.py`, `adapters/bam_indels.py`,
  `adapters/vcf.py`, `core/backoff.py`) into `cli_text.py`, `cli_version.py`,
  `adapters/bam_indel_regions.py`, `adapters/vcf_records.py` and `core/branch_evidence.py`;
  the old modules re-export what they exported. Patching a moved constant at its old path
  (for example `bam_indels.MIN_INDEL_SHARE`) no longer reaches the code that reads it; patch
  it in its new module. No call, score or output changes.

### Removed

- Dead and stubbed Python API (TASKS.md I2), none of it reached by the command line:
  `evehap.adapters.FASTQAdapter` (it raised `NotImplementedError`) and its module
  `evehap.adapters.fastq`; `evehap.output.QCReport` and its module `evehap.output.report`;
  `Mutation.weight` (set from the weights file but never read: scoring reads the file itself);
  `HaplogroupResult.damage_stats` (never set); `DamageFilter(min_damage_rate=)` (not used);
  `Phylotree.hotspots` and `Phylotree.is_hotspot` (never filled; `hotspot_polys` is the list
  used); `BAMAdapter(filter_read_ends=, read_end_length=)`, which dropped every base and indel
  near a read end (`--damage-filter` drops only those damage could have changed). Code passing
  any of these must drop it. No call changes.

### Fixed

- Python API only: a result's `extra_mutations` built a position the sample shows deleted as
  a `Mutation` of kind `substitution` with no `end`; it is now kind `deletion` with `end` its
  position (TASKS.md I3). The output was and is `523d`. Extras never include insertions:
  `AlleleProfile.get_variants`, which they are built from, gives substitutions and deletions
  only. No call, score or output changes.
- `classify -o` naming one of the inputs replaced it with the results. It is refused now, exit 2,
  as `--json-output` is: by its own name, a symlink, a hard link, or another spelling the file
  system reads as the same file (another case where case folds, another Unicode normal form on
  macOS). Two new output files the file system would make one are refused alike.
- `classify -o -` wrote a file named `-`; it is refused now, exit 2, as is `--json-output -`, each
  with how to reach standard output. `-o /dev/stdout` piped, or a file that can be
  written but not read, was refused as "not readable"; it is written now.
- Nodes whose scores differ by less than 1e-9, the tolerance the back-off treats as a tie, are
  ordered by evaluated evidence, path length, then name, not by a last-digit float difference.
  That order chose the best-scoring node, `backed_off_from` and the order of `best_haplogroups`,
  and it orders JSON `alternative_haplogroups`; each node keeps its own score (TASKS.md G15). No
  call moved: the truth simulation (80,000 calls) and the 1000 Genomes phase 3 FASTA (2,534
  samples, both trees: 5,068 rows) were compared with the base on every field but provenance.
  The simulation has 0 rows that differ; in the FASTA, 15 rows differ, all in the order of
  `alternative_haplogroups` among near-tied nodes (and so, in 5 of them, which of nodes tied at
  the fourth place is listed). No call, score, quality, `backed_off_from` or `best_haplogroups`
  changed.
- JSON `alternative_haplogroups` scores no longer differ in the last digit with the order the
  input lists a sample's sites: an HSD line's polymorphisms in another order, or the same sample
  as FASTA, VCF and HSD, gave scores such as 0.9698981850376273 and ...274. The sample's weight
  is now summed in position order (TASKS.md M5). No call, score or quality changes; the
  scores of alternatives are printed in full.
- Python API: threads sharing a new `Classifier` could score a sample against an empty list of
  the tree's informative states, so the root's reference evidence came out 0. The scorer now
  stores the sorted states before the set that says they are built (TASKS.md M5). The command
  line classifies one sample at a time and was not affected.
- A sample's mean depth is summed exactly (`math.fsum`), so it no longer depends on the order the
  input lists its sites in the last digit, which the depth printed two decimals rounded down could
  show at a boundary (TASKS.md M5).

## [1.1.0] - 2026-12-09

### Results change

- BAM/CRAM with `--damage-filter`: a site's minority bases that are a damage-type change from its
  majority base are no longer counted, at any distance from the read end: C>T or G>A in the read's
  orientation for a double-stranded library, C>T only for a single-stranded one. They counted
  towards the 90% major fraction and `HETEROPLASMY`, so in libraries without UDG treatment, whose
  damage runs 10-30 bases into the read, a damaged C or G site could be left unscored and the call
  backed off (TASKS.md I14). They are added to `damage_masked_bases`. Without the filter nothing
  changes. On the 100 AADR slices, exact calls among the double-stranded and other rows with the
  filter go from 38 to 41 of 71 (rcrs), and one exact call becomes more specific (Tep001, AADR
  K1a, called K1a+195). In the simulation, of 16,000 `--damage-filter` calls 17 change (13 to
  exact, 4 to a deeper ancestor) and one call's quality rises; none of the rest changes.
- A BAM/CRAM whose reads differ from rCRS at over 25% of the positions they show (200 or more) is
  refused: it was aligned to another sequence of rCRS's length, such as a chrM rotated to start
  elsewhere, and was classified as if aligned to rCRS. Its row is now an error.
- An insertion at the origin is written at 1: `16569.1G` is reported as `1.1G`.
- BAM/CRAM whose reads run past 16569 (CircularMapper's elongated output, before RealignSAMFile): a
  deletion at the origin's edge (`1d`, `16569d`, `16567-16569d`, or 16569 and 1 in one `D`) is
  called, at its 3'-most placement; its positions were left unobserved. An insertion between 16569 and 1 is called; it was unknown. An indel whose
  placements run across the origin is read from the reads aligned past the end only: reads clipped
  there cannot tell it.
- BAM/CRAM on a 16,569-bp contig that covers the origin with no read past 16569, RealignSAMFile's
  output included: the insertions after 1, 2, 3 and 4 (which may be written across the origin, a G
  after 1 after 16568) are unknown, in an indel region too, unless the reads show one that cannot be
  written across the origin (T after 4); they were read as none, or called. Neither bundled tree has
  an insertion there, so no call changes.
- VCF: a record inserting bases before position 1 (`1 G TG`) is read as an insertion after 16569
  (`16569.1T`); it was dropped without a warning.

### Added

- A BAM or CRAM aligned to CircularMapper's elongated rCRS (a contig of 16,569 + N bp, rCRS with its first N
  bases appended, N from 10 to 16,568) is read without its RealignSAMFile step: positions past 16569
  are 1 onwards, each base counted once. A read wholly in the repeated first N bases, which the
  aligner gives mapping quality 0 for its two equal hits, is read when its one other hit is its own
  copy (bwa's `XA`, or `XT:A:R` with `X0:i:2`), as RealignSAMFile reads it. An `M5`, if given, must be
  the elongated rCRS's. Such a contig was refused by its length. A CRAM on it is decoded with the
  bundled rCRS and its first N bases, written under the contig's name.
- BAM/CRAM: `SAMPLE_NAME_IS_FILE_NAME` warns when the read groups' sample name (`SM`) is a file name
  (it ends, in any case, in .fastq or .fq, alone or with .gz, .bz2 or .zst, or in .bam, .sam or .cram). `sample_id` stays the
  name the file gives.
- An agent skill for Claude Code and other agents, shipped in the package (`evehap/skill/`, linked
  as `skills/evehap`): which command answers which question, every option with its default, how
  to read the output, examples, caveats and the Python API. `evehap install-skill [--dest DIR]
  [--force]` copies it to `~/.claude/skills/evehap`. Tests fail when a command, option, warning
  code or public name is missing from it, and its examples run in the suite.
- RSRS is bundled as `evehap/data/reference/RSRS.fasta`, byte-identical to genepi/phylotree-rsrs-17
  at commit 1b6e677 (MIT; Behar et al. 2012), and `evehap version` prints its path. It is a file
  for your own use: eveHap reads every sample against rCRS.
- `--root rcrs|rsrs` on `classify` and `info` states the root a PhyloTree XML `--tree` file is
  written against, in place of inferring it. It is recorded in the row's provenance options. A
  stated root is refused when the tree's substitutions clearly point to the other one. The
  validation runner and `validation.rescore` take `--root` too.
- A FASTA compressed with gzip or bgzip (`.fasta.gz`, `.fa.gz`, `.fna.gz`, `.fas.gz`, `.fsa.gz`, or any
  name, told by its content) is read as the plain file is: the same calls, rows, warnings and sample ids.
  A truncated or damaged one gets a failed row saying so and how to check it.

### Changed

- FASTA: a record that is not exactly rCRS's length is aligned in pieces, each with the same
  scoring. A cut lies in the middle of 121 exact 20-base matches in a row on one diagonal, each
  occurring once in rCRS and recurring in the record only a whole genome away (a genome written
  twice is still cut; a duplication's copy is not). A genome one base short takes 0.11 s and
  73 MB, not 1.7-5.7 s and 780 MB. A record without such a run (masked base by base) is still
  aligned whole.
- New dependency on x86-64: parasail 1.3.4 or later (bioconda's `parasail-python`, on every machine).
  A FASTA record with too few exact 20-base matches to place it (a genome masked base by base) has
  its strand judged by parasail's Smith-Waterman, with the same score as before, in 0.2 s, not 3-11 s.
  pip has no parasail wheel for Apple silicon or ARM Linux; there Biopython's aligner still judges it.
- FASTA: an N or another ambiguity code no longer counts as a difference when deciding whether a
  record of rCRS's length needs aligning, so an N-masked 16,569-bp record is read position by
  position, as an unmasked one is, instead of being aligned (2-5 s a record). A record of that
  length is aligned when its exact 20-base matches to rCRS do not all lie at their own positions:
  an insertion and a deletion that keep the length (16193.1C and 16260d) shifted the bases
  between them, read as dozens of substitutions.
- FASTA (the two entries above and below): on the 70,400-sample truth simulation and the real
  FASTA validation sets (1000 Genomes phase 3 and HGDP, 3,362 records under both trees, 6,724
  rows), no call or other output field changed from 1.1-work. That is on these sets, not a proof:
  the cut rule is checked, not proved, to keep the whole alignment.
- Provenance: a row records `reference_sequence` (the name of the rCRS sequence found in the
  reference) and `reference_md5` (the rCRS every input is read against, always the bundled rCRS's).
- `classify --reference` and `info --reference` take a FASTA that holds the rCRS: alone under any
  name, among other sequences (a whole-genome FASTA's `chrM` or `MT`, found by the index without
  reading the chromosomes), or elongated as CircularMapper writes it (the rCRS and its first N
  bases). Any other FASTA now exits 2, for CRAM input too, and says what was looked for; before, any
  FASTA was taken. Nothing is then read from it: a CRAM is decoded with the bundled rCRS under its
  own contig name, as without `--reference`. A gzip (not bgzip) FASTA exits 3 and says to use bgzip. `info --reference` takes
  `rcrs` as `classify` does, a missing file exits 3 (was 2), and it is refused with a tree file.
- `classify --top-n N` lists N alternatives in each JSON row (`alternative_haplogroups`), the
  best-scoring nodes other than the call; without it, 4, as before. It had no effect. TSV and text
  output list no alternatives, so `--top-n` with them now exits 2. Python API: `Classifier(top_n=...)`.
- `evehap download` fetches every resource from a fixed URL and refuses a file whose sha256 or
  size is not the one eveHap records for it, keeping nothing and exiting 1; the message names the
  resource and both sha256s. The mitoLeaf motifs and representatives come from mitoLeaf commit
  25b6076, as the tree already did. A file already in `--outdir` that is not the pinned one is
  downloaded again; if that fails, the closing `Failed:` line says the file kept is not the
  pinned one.
- The reference sequences are bundled, not downloaded: `rCRS.fasta` and `RSRS.fasta` ship in
  `evehap/data/reference/`. `evehap download --category reference`, `--resource rcrs` and
  `--resource rsrs` are usage errors (exit 2) that name the bundled files.
- `evehap download --check-updates` says whether each file in `--outdir` is the pinned one, and
  whether mitoLeaf now serves a different file than the pinned one (it downloads nothing).
  When mitoLeaf cannot be reached, answers with an HTTP error or sends a body that is not the
  file, it says it could not check and why, and exits 1; it said "Up to date" offline. Ctrl-C
  exits 130.
- `evehap download` no longer writes a hidden `.<file>.meta` beside each file. Nothing reads it:
  `--check-updates` compares sha256s.
- `evehap download` sends one GET per file and no HEAD request first; the size it prints comes
  from the GET's Content-Length.
- BAM/CRAM, every file: an insertion anchor left unknown (in an indel region too wide to read, or
  one whose region stops at 16569) is now marked unknown after the indel regions are counted, so
  no region's reads can give it a call. The anchors of a too-wide region lie outside the regions
  counted, so this changed no call in the simulated or truth test sets.
- Python API: `AlleleObservation` cannot be changed once made. Its fields cannot be assigned and its
  `alleles` are a read-only copy of those given; use `dataclasses.replace` for a changed observation.
  Profiles derived with `AlleleProfile.copy_with` share observations, so neither can change the other's.
- Python API: a profile with unmeasured coverage and no informative sites gets `NO_CALLED_RECORDS`, and
  one with measured coverage gets `NO_DATA`, whatever its `source_format`. The command line is unchanged:
  only the VCF adapter leaves coverage unmeasured.

### Deprecated

- `classify --reference` and `info --reference`, to be removed in 2.0. They change nothing: every
  input is read, and every CRAM decoded, with the bundled rCRS. A run that gives one prints a
  warning on stderr, under `-q` too; a FASTA given must still hold the rCRS. The pipelines pass it
  only when it is set.

### Removed

- Provenance: the `reference_sha256` column (TSV) and key (JSON). `reference_md5` and
  `reference_sequence` replace it. The reference file is no longer hashed: a whole-genome FASTA
  cost a full read per run, and nothing but the rCRS check reads it.
- `evehap download`'s `rsrs` and `rcrs` resources, which fetched the reference sequences from
  phylotree.org: both are bundled.
- Python: `evehap.downloads.check_for_updates` (also importable from `evehap.cli`). It compared
  saved ETags, which nothing records now that every resource is pinned; use
  `evehap download --check-updates`.
- Python API: `PhyloNode.distance_to`. It counted every distance through the tree's root, so it was
  wrong for any two nodes below another, and nothing called it.
- Python API: pruned scoring (`KulczynskiScorer.score_with_pruning`, `score_all(use_pruning=...)` and
  `evehap.core.pruning`). Classification always scored every node, so it never ran; `score_all` scores
  every node.
- Python API: `BAMAdapter(adaptive_quality=...)`, which lowered the base and mapping quality to Q10 or
  Q15 on sparse data. It was off by default and no command set it.
- Python API: `HSDAdapter(reference_path=..., fill_reference=...)`. `fill_reference` read every position
  as observed whatever the line's range, and nothing set it; nothing else read the reference. An HSD line
  lists its differences from rCRS within its range. Call `HSDAdapter()` or `HSDAdapter(sample_id=...)`.

### Fixed

- BAM/CRAM: the insertion after 16569 was unknown in every file whose reads run past the end
  (CircularMapper's elongated output, before RealignSAMFile), since no read was taken to span it
  once its bases past 16569 were counted at 1 onwards; such reads now show it. An insertion after 1 (a G there may be written after 16568) is
  unknown in reads clipped at the origin, which cannot tell it, instead of read as none. Neither
  bundled tree has an insertion near the origin, so no call changes.
- A tree deletion at the origin is compared over every place it may be written: `16568d 16569d 1d 2d`
  from 16566 (it may be written 16566-16569d), `1d` and `16569d` on both sides of the origin. Neither
  bundled tree has an indel within 40 bases of the origin, so no call changes.
- FASTA: two insertions stored at the same anchor (their 3'-most placement) are joined in record
  order: two Cs inserted apart in the C tract 303-309 are 309.1CC. The second replaced the first
  (309.1C), losing its bases.
- FASTA: a file with more than 1,000,000 records fails with a message naming the file and the cap, after
  reading them once (about 2 s). A 76 KB `.fa.gz` of 10.5 million one-base records ran for minutes.
- FASTA: the alignment is capped. A record whose alignment needs a table over 300,000,000 cells in one
  piece (no run of exact 20-base matches to rCRS to cut it at), such as a genome masked base by base
  given twice, fails with the reason before it is aligned; it took 1.5 GB. A genome masked base by
  base needs at most 276 million. The Ns at the ends of a record too long to align whole (over
  18,106 bases) are not aligned, as they were not past 49,707: a masked genome padded with N is
  read.
- `--reference` changed calls without a word: FASTA samples were aligned to its first sequence and a
  VCF's unlisted positions read from it, whatever it was. A reference with every 50th base changed
  gave a FASTA sample 331 extra mutations, a shortened one cut its coverage, and CircularMapper's
  elongated reference (rCRS plus its first 500 bases) cut it too, and a BAM took its reference bases
  from the `--reference` sequence of its contig's name. Every input is now read, and a CRAM decoded,
  with the bundled rCRS (see Changed).
- `evehap/data/NOTICE` names where the bundled `rCRS.fasta` comes from: it is byte-identical to
  phylotree.org's `resources/rCRS.fasta`, as the Internet Archive has held it since 2012. NOTICE
  said its source was not established.
- A deletion written on both sides of the origin (`16568d 16569d 1d 2d`) is one event, placed like
  its other spellings (`16566-16569d` is placed at `16569d 1d 2d 3d`). It was read as two events that
  could not move, so the same deletion written two ways did not match. Neither bundled tree has a
  deletion there.
- An insertion at the origin is placed past 16569: `16569.1G` and `16568.1G` are `1.1G`, as `16569d`
  is `1d`. The two spellings did not match. Neither bundled tree has an insertion there.
- BAM/CRAM: a read aligned past 16569 (as tools that map to an extended reference leave a read
  across the origin) is read at positions 1 onwards. Its bases past 16569 were dropped.
- BAM/CRAM: an insertion or deletion in the part of a read aligned past 16569 is read at its position
  from 1, and reads aligned past 16569 count in the indel regions near 1. Such an indel stopped the file
  with an IndexError. A deletion of 16569 and 1 in one read, carried by enough reads to be more than an
  error, leaves both positions unobserved. An insertion between 16569 and 1 is unknown, not read as none.
- BAM/CRAM: reads aligned to another sequence of rCRS's length with no `M5` to tell it, such as a
  reference rotated to start elsewhere (GATK's chrM shifted by 8000 bases), are refused. Read as
  rCRS, most positions differed from it and a haplogroup was called.
- A `--tree` file's root is inferred only on enough evidence: at least 10 substitutions that fit one
  root only, and at most 20% as many that fit only the other. Otherwise the tree is refused with
  exit 3 and a message that names `--root`. Exported subtrees with too few such substitutions
  (K1a4c1, L2e1 and M35b2 of the RSRS tree) loaded silently with the rCRS root.
  Trees that loaded before may now need `--root`: most exported subtrees and small hand-written
  trees. In the Python API, `Phylotree.load` raises `RootNotInferredError` for them; pass
  `root_sequence=rcrs_sequence()` (or `rsrs_root_sequence()`, both from `evehap.core.roots`).
- A FASTA that starts with a UTF-8 byte order mark (as some Windows editors save one) is read. Its
  first header was not seen, so the file had no samples.
- `evehap classify` counted one haplogroup too many on stderr (`tree-rcrs.xml (6381 haplogroups`): the
  loader's added top node. It now gives the file's count, as `evehap info` does (6,380).
- `classify --help` and `download --help` print each example on its own line. Click had run
  the tree list and each example together with the next line.
- `--help` no longer says that a backed-off call is at most medium quality (it can be low),
  that `evehap damage` reads only BAM (it reads CRAM too), or that `evehap download` fetches
  the mitoLeaf tree from forensicgenomics.github.io (it comes from the mitoLeaf GitHub
  repository at a pinned commit). The `damage` and `info` help give their exit codes: 2 for a
  path that does not exist or cannot be opened, 1 for a file they cannot read.
- Four error messages say what to do. A file whose format cannot be told names the formats
  read and `--format`. A file given as `--format microarray` that is not one says what was
  expected. A missing bundled file says to reinstall evehap. A download the server answers
  with an HTTP error gives the code and no longer says to check the network connection.
- Text output and `evehap info` say a VCF's coverage is `not measured for VCF input`. They said
  `unknown (variant-only VCF)` for every VCF, though eveHap measures no VCF's coverage, an
  all-sites VCF's and a gVCF's included.

## [1.0.0] - 2026-12-09

### Results change

Classification results are different from 0.1.2. Expect these shifts when you compare runs.

- Wrong calls on low-depth BAM fall sharply. On the project's simulated sets (70,400 samples, both
  trees) they fell from 1,308 to 171. Nearly all of the gain is in BAM below 2x.
- Some calls are now less specific or `NA`. The sample is placed on the deepest branch the data
  supports, and a call with too little evidence is `NA` instead of a guess. The root (`mt-MRCA`,
  `mtMRCA`) is reported only when the sites that define it were seen.
- A call that rests only on hotspot sites (16311C, 16189C, 152C, 195C and similar) is never labelled
  `high`.
- Confidence is on one scale for every input. A VCF and a FASTA of the same sample now score alike.
- A damaged read sample that sits too far from the root gets a `DAMAGE_SUSPECTED` hint that suggests
  `--damage-filter`.

### Fixed

- A tree that cannot be used is refused with exit 3 and a message naming the file: one in which no
  haplogroup defines a mutation (a poly outside `<details>`, an empty `<poly/>`, a JSON node with no `HG`), or
  an XML haplogroup with no name. They loaded and gave `NA` for every sample with exit 0.
- A tree's warning (an XML tree without H2a2a1, whose root cannot be checked) is one `Warning: <file>: ...` line
  on stderr, not Python's warning format with a source path and line.
- A bug that raised a `ValueError` while a tree loaded or `evehap damage` ran was reported as a bad tree
  (exit 3) or a bad file. A tree or alignment file that is refused now raises eveHap's own error, and only
  that is reported as a bad input; any other error is an unexpected error (exit 1).
- Insertions and deletions are read from BAM and CRAM reads. They were ignored before.
- Insertions and deletions are moved to one placement before scoring. A left-aligned VCF, a FASTA
  aligned another way and an HSD range deletion now give the same call as the tree's own spelling.
- Insertions are scored as their own events, and only where the input can show them. Children defined
  by an insertion were called as their parent, or the other way round.
- A deletion beside an ambiguity code or another variant is placed by the sample's own states.
- A FASTA or BAM sample whose insertion sits next to its own substitution in a repeat is read as the
  tree's spelling of that sequence. L2b3a*2 (rCRS tree) was called L2b from FASTA and BAM.
- The mitoLeaf tree is read in its own notation and replayed from rCRS like the bundled trees. Before,
  1,484 of its 18,114 polys were dropped or misread (`A263`, `8281-`, `-5899.1`, `315.1c`) and a
  range deletion such as `522-523d` was read as one position, so rCRS was not called `H2a2a1`.
  `--tree-type mitoleaf` names it, and a `.json` `--tree` without `--tree-type` is read as it, scored
  without weights, since the bundled weights belong to the bundled trees. `--tree-type mitoleaf` with a
  file that is not `.json`, or `rcrs`/`rsrs` with a `.json` file, is refused. `evehap download` fetches the tree from one mitoLeaf commit and
  refuses a file whose sha256 differs. A tree already downloaded that is not the pinned one is fetched
  again, and `classify` warns when a file named `mitoleaf_tree.json` is not it.
- A mitoLeaf JSON tree leaves Haplogrep's hotspot polys out of every sample, as the bundled trees do.
- `evehap info` reads a mitoLeaf JSON tree as it does an XML tree, and both report how many polys
  are never scored (IUPAC codes, mitoLeaf's lower-case polys, insertions of unknown length). The
  `classify` progress line gives the same count.
- The tree is read with every poly parsed: back mutations and range deletions are no longer dropped.
  The RSRS tree is read in rCRS polarity, so RSRS and rCRS trees agree on the same data.
- Back mutations no longer overwrite the weight of their forward mutation. 151 weights of the rCRS
  tree were wrong.
- A tree is scored with its own weights. In the Python API, `Classifier(phylotree)` scored the rCRS
  tree with the RSRS tree's weights; a bundled tree now carries its own, and a tree loaded without
  weights is unweighted. A missing weights file is an error (exit 3 from `classify`), not a silent
  run with every mutation weighed the same, and weights are no longer looked for outside the package.
  In the Python API another XML tree loaded without a weights file is unweighted and raises an
  `UnweightedTreeWarning` (`classify --tree` uses the `--tree-type` weights).
- The BAM consensus needs a major allele of at least 90% of the reads. A tie is no longer broken by
  the alphabet. Duplicate and QC-fail reads no longer vote.
- Recurrent hotspot sites are left out of scoring and reported as `HOTSPOT_VARIANT`.
- A no-call in a VCF is unobserved, not reference. A VCF with no called record is `NA`.
- A VCF record whose GT is 0 and one whose GT is 1 at the same position make the position unobserved.
- Reads are counted in reference orientation, so the damage estimate and `--damage-filter` work on
  reverse-strand reads. The estimate reports counts, intervals and a verdict, and exits 1 when nothing
  was measured.
- The damage estimate (`evehap damage`, `DAMAGE_SUSPECTED`) and the library-type fit count a base only
  at base quality 20 or above, as the BAM consensus does. Low-quality read ends no longer read as damage.
- A genome in hg19 coordinates (`chrM`, NC_001807, 16,571 bp) is refused with a message. So is a BAM
  or VCF whose mtDNA contig is not rCRS.
- A file with both a 16,571-bp `chrM` and an rCRS `chrMT` is read on `chrMT`.
- A CRAM is decoded with the bundled rCRS, with no download and no change to your cache.
- FASTA fragments, reverse complements and records that run past position 16569 are read. A record
  that is not human mtDNA, a protein or a sequence too long to judge is refused before it uses memory.
- A FASTA ambiguity code (R, Y and others) is left out, not read as one base. So is an N or an
  ambiguity code in an HSD line, and an `N` allele in a VCF.
- Every sample of a multi-sample VCF, HSD or FASTA is classified. Before, only the first was.
  `--sample-id` picks one in all three. One bad sample no longer stops the rest of its file.
- A two-base genotype in a consumer array (`AG`, `A/G`) is unobserved, not one base. Array positions
  are compared with rCRS, so an rCRS chip is `H2a2a1`.
- Consumer-array exports are read whole. `i*` probes are kept (only `rs*` ones were). Comma-separated
  files and the chromosome names `chrM`, `M` and `26` are read; such a file gave `unknown`. Positions
  are placed on rCRS by the coordinate table most bases fit, not by the header's build: older 23andMe
  exports use the Yoruba sequence (hg18/hg19 chrM), which the old "-1 above 310" shift misplaced
  between 312 and 3108 and above 16184 (`ARRAY_COORDINATES_SHIFTED`, `ARRAY_REFERENCE_MISMATCH`).
  Half-calls (`A-`, `AN`, `G`/`0`) are read as the base with `ARRAY_HALF_CALLS`. Probes that disagree
  at one position leave it unobserved. stderr reports the rows read, used and skipped by reason.
  Too few bases to tell the table gives `ARRAY_COORDINATES_UNKNOWN`. Genotypes written `A/G` or `G G`
  are read. An export with no mtDNA row is an error that lists the chromosomes it has, not `NO_DATA`.
- HSD ranges as Haplogrep writes them are read, and the sites outside the range are unobserved.
- `missing_mutations` lists what the score counted as missing, also for a variant-only VCF.
- Output no longer depends on the Python hash seed. Equal scores are ordered by evidence, then depth,
  then name.
- Downloads are bounded: a deadline over the whole request, a size limit as the body arrives,
  redirects only to the same host, and no compressed or wrong-shaped body. A failed download exits 1
  and leaves no half file.
- Errors are in plain words and name the file and sample: a damaged BAM, a bad VCF record, a tree that
  is not a tree, an unreadable path. `--top-n` below 1 is refused. A file that cannot be read gives a
  row, not a traceback.
- A BAM or CRAM sample is named by its read groups' `SM` when they name one sample, not by the file
  name. The file name is still used when there is no `SM`, only a placeholder (`SM`, `sample`, `unknown`,
  `NA`), or several; several also give the warning `POOLED_SAMPLES`.
- The input format is read from the file when the extension does not say it: an HSD, FASTA or VCF
  saved as `.txt` is read as one, and a `.txt` or `.csv` that is not an array export is refused, not
  read as an array. An array export whose column header is not a comment line is read as one. `.fas` and `.fsa` are FASTA. A SAM file is refused with how to convert it.
  `--format` accepts only the formats listed.
- BAM, CRAM, VCF and `evehap damage` recognise the same mtDNA contig names (`rCRS` and `NC_012920` were
  known to some only). In a BAM or CRAM a contig of another name is read when it is the only one of
  16,569 bp (its M5 is checked); a VCF's contig must have a known name, in any case, or hold
  the accession NC_012920. A file with no mtDNA contig is
  refused, naming the file. A contig named RSRS is refused, and so is a VCF record whose REF is not
  rCRS's base: the VCF was called against another sequence.
  The message names the first such record and how many there are.
- `evehap --debug` prints the traceback of each error. Without it an unexpected error is one line
  asking for a report, exit 1, not a Python traceback.
- Output piped into a reader that stops early (`| head`) ends quietly with exit 141, as a shell
  reports SIGPIPE, not with an error.
- A FASTA record of more than 10,000,000 bases (a nuclear chromosome or genome given by mistake) is
  refused as it is read, a piece at a time even on one unwrapped line, without holding it in memory. The other records of the file are read.
- An error inside eveHap while the tree loads, while an input is read or classified, or in `evehap
  info`, is reported as an unexpected error (exit 1) that asks for a report, not as a bad tree (exit 3) or
  a bad file. Array rows on the mtDNA chromosome with a position
  that cannot be read are counted: `ARRAY_SKIPPED_ROWS` and a note on stderr.
- Control and invisible characters in a file name or sample id are written escaped in TSV and text.
- The validation scripts start and print `--help`. Their output and the Nextflow manifest named version 0.1.0;
  they now report the package's version.
- Pipelines: each input is passed after `--`, paths are quoted, `--tree-type` is passed, and a
  per-sample TSV with no final newline is merged. Nextflow stages the BAM, CRAM and VCF index beside the
  input. Two inputs with one sample id are refused, not overwritten. The Snakemake SLURM profile works on
  Snakemake 8 and newer (needs `snakemake-executor-plugin-slurm`).
- Pipelines: `tree_type` accepts `mitoleaf`. A downloaded mitoLeaf tree was refused, because the
  pipelines pass `--tree-type rcrs` by default and a JSON tree needs `--tree-type mitoleaf`. The
  documented runs with a downloaded tree now give it.

### Changed

- `MicroarrayAdapter` no longer takes the `rsid_only` keyword. Every probe is read, `i*` ones
  included; passing `rsid_only` is a `TypeError`.
- Pipelines classify each sample once. The per-sample JSON file is now written only with `--json` (Nextflow)
  or `json: true` (Snakemake). Both can install the matching release from bioconda (`-profile conda`,
  `--use-conda`); the docker and singularity profiles need `--container IMAGE`.
- CI also tests on macOS, runs mypy with the dependencies installed, and the CI and release workflows pin
  their actions and have read-only permissions.
- Dependencies: `requirements.txt` lists what eveHap imports (click, pysam, biopython), not pyfaidx, numpy and
  pandas.
- `CITATION.cff` names the maintainer, has the version and drops a DOI that returned 404 (the archive DOI
  comes with the release).
- **The licence is MIT**, from the PolyForm Noncommercial License 1.0.0 of 0.1.1 and 0.1.2 (those releases stay
  under it). `LICENSE` names the copyright holder; the package metadata declares `License-Expression: MIT`.
  Building needs setuptools 77 or newer.
- Python 3.11 or newer and click 8.2 or newer are required. 0.1.2 needed Python 3.8 and click 8.0.
  CI tests 3.11 to 3.14.
- `--tree-type` defaults to `rcrs`. The README commands run as written.
- Every row has new fields. TSV has `input` as its first column, and `tree`, `status` and `error` as
  columns. `tree` sits directly after `method`, so readers that count columns past `method` must shift
  by one. JSON has the same keys. Text has `Input:`, `Tree:`, `Status:` and `Error:` lines.
- Exit codes are documented in `classify --help`: 0 when every input and sample was classified (`NA`
  counts), 1 when any was not, 2 for a usage error, 3 when the tree or reference cannot be read, 130
  after Ctrl-C. Rows finished before Ctrl-C are written, also when Ctrl-C comes while the tree loads. Ctrl-C in `info` and
  `damage` also exits 130.
- **`confidence` is renamed `score`**, and documented as a score in [0, 1], not a probability. The
  TSV column and the text line are `score` / `Score:`, and so are the progress line and the QC report;
  JSON has `score` and keeps `confidence` as the same number for older readers. `quality` is read from
  the printed score by fixed thresholds (0.9, 0.7), with capped calls at most 0.899, so the two never
  disagree. Readers of the TSV `confidence` column must use `score`.
- Confidence prints to three decimals in every format, and `quality` is read from that printed value.
  Text no longer prints a percentage. Coverage prints to five decimals and mean depth to two decimals
  rounded down. A mean depth of 0 prints as `0.00`; an empty field now means "not measured".
- A file written with `-o` is written whole or not at all: a failed write or Ctrl-C leaves the old file
  as it was. Replacing a file is said on stderr, and its directory must be writable.
- A file written with `-o` ends with exactly one newline, as stdout does. Text on stdout no longer
  ends with a blank line.
- `input` and `sample_id` print as typed, with runs of spaces kept. A tab or line break still becomes
  one space.
- `-o` is checked before any work: a missing directory, a directory or an unwritable path is a usage
  error.
- `--damage-filter` works on reads, not on the profile. It masks terminal bases in reads by the
  library's damage pattern. `--library-type double-stranded|single-stranded` sets it, and a mismatch
  gives `LIBRARY_MISMATCH`.
- `evehap damage` prints rates by read position and a verdict: ancient, no terminal damage
  detected, or inconclusive. It names the library type that fits the reads.
- BAM and CRAM take `--min-depth` and `--min-major-fraction`.
- VCF takes `--include-filtered` for records whose FILTER is not PASS.
- `HETEROPLASMY` is raised for reads that disagree and for a VCF or array genotype with two alleles.
  An IUPAC code in a FASTA or an HSD line raises the new `AMBIGUOUS_BASE` warning instead.
- `HETEROPLASMY` from reads needs a site at least 10 reads deep with at least 3 reads of the minor
  allele. A 1:1 split at depth 2, or one stray read in five, raised it on nearly every low-depth BAM.
  Shallower mixed sites are still left out of scoring, and are counted in `unresolved_mixed_sites`.
  Which sites are scored, and so every call, is unchanged.
- A tree file that is not valid names what is wrong. A node name with leading or trailing spaces, a
  control character or a format character is refused.
- Every `evehap` command in the README runs, and a test checks it. Every Nextflow and Snakemake run in
  the README and `pipelines/README.md` builds a classify command that runs.
- The README matches the program, and tests check it: every TSV column in order, every JSON key, the
  text and JSON examples and every warning code's meaning; the simulation tables and the real-data table
  against their committed results, and the key counts in the real-data text (not every figure in
  it); every threshold kept as a module-level or class constant, with its value
  (values written inline and function defaults are not checked).
- The README's "Real data" section gives the validation results (1000 Genomes, NYGC 30x, HGDP, AADR) as
  agreement with Haplogrep 3, eveHap's own FASTA calls or AADR, with n and 95% intervals.

### Added

- The truth simulation is a regression suite (`tests/truth/simulation`): 70,400 samples built from
  both bundled trees in FASTA, VCF, HSD and BAM over breadth, depth, base error, damage and read
  length. A 680-sample slice runs with the tests and bounds wrong and exact calls per cell; the full
  run (`python -m tests.truth.simulation`) wrote `tests/truth/simulation/results/`.
- `evehap/data/NOTICE`: the upstream MIT notice and, for each bundled data file, its source, commit, sha256,
  licence and citation. It ships in the wheel and the sdist, and `evehap version` prints the sources.
- Warning `AMBIGUOUS_BASE`: an ambiguity code in a FASTA or HSD sample was left out.
- Other warnings: `BACKED_OFF`, `NO_DATA`, `NO_CALLED_RECORDS`, `NO_MATCH`, `OUT_OF_RANGE_RECORDS`,
  `REVERSE_COMPLEMENTED`, `ROTATED`, `FRAGMENT_ENDS_ONLY`, `HSD_NO_RANGE`, `HSD_SKIPPED_POLYS`,
  `TOO_FEW_SITES`, `ROOT_ASSUMED`, `ROOT_PARTLY_SHOWN`, `ROOT_TOO_DISTANT`, `NO_SUPPORTED_NODE`,
  `LIBRARY_MISMATCH` and `DAMAGE_SUSPECTED`. The README explains each one.
- A call that was backed off to an ancestor reports its lineage evidence, and a JSON field
  `backed_off_to` names an unconfirmed root.
- Row fields `mixed_sites` (the sites behind `HETEROPLASMY` or `AMBIGUOUS_BASE`),
  `unresolved_mixed_sites` and `low_depth_positions` (positions read by fewer than 10 reads, which
  `LOW_DEPTH` now names). TSV has them as columns after `error`.
- TSV columns `damage_filtered` and `damage_masked_bases`, and a `Damage filter:` line in text
  output. They were in JSON only.
- Every row says what kind of call it is and what it rests on: `call_status` (`called`,
  `resolved_to_ancestor`, `no_call`), the call's defining states on the path from the root and on its
  own branch (`path_sites`, `path_observed`, `path_supporting`, `path_conflicting` and the `branch_`
  four), and `tied_nodes`.
- `coverage` is defined once for every input (the share of the 16,569 positions the input gives a base
  or deletion for) and documented per format in the README; a VCF reports none, not 1.0. The share of
  the call's own defining sites seen is `path_observed / path_sites`.
- A TSV field a spreadsheet would run as a formula (starting with `=` or `@`, or with `+` or `-` and
  holding `(`, `!`, `|`, `=` or `@`) is written with a leading `'`; `-1` and `+ctrl` are kept as
  they are. An `NA` row from reads reports its mean depth. `evehap info` on
  a VCF says "Positions with a record", not "Positions covered", beside its unknown coverage.
- Every row records what it was made with: the eveHap version, the sha256 of the tree, weights and
  reference files, the reference's name, and the options that can change a call. TSV has them as the
  last columns, JSON as an object under `provenance`; failed rows carry them too.
- A truth simulation test suite: samples built from the bundled trees, read through every input
  format, with floors for degraded input.

### Removed

- `--method traversal`. `kulczynski` is the only method.
- The warnings `MISSING_KEY_MUTATIONS`, `CONFLICTING_MUTATIONS` and `DAMAGE_DETECTED`. Nothing raised
  them.
- `filter_profile` and `filter_profile_strict`, which deleted true variants. Filtering is on reads.
- The `TreeTraverser` and `auto` method selection (still described in SPEC.md and a classifier docstring).

## [0.1.2] - 2026-12-07 (tagged 2026-12-02; published to PyPI on 2026-12-07)

### Fixed

- BAM calls from the installed package now match a checkout. The fallback reference path pointed at
  a repository-root `data/` directory that a wheel or conda package does not have, so the adapter
  used an empty reference. 0.1.1 gave wrong calls at `high` quality (J1c2 as L3, B4a1a1 as R).
  Upgrade from 0.1.1.
- The rCRS FASTA index ships in the package, so a read-only install runs.
- `--version` and `evehap version` report the real version. 0.1.1 printed 0.1.0.

### Added

- A tagged release is published to PyPI by trusted publishing.

## [0.1.1] - 2026-01-19

- First tagged release. Its package reported its version as 0.1.0.

[Unreleased]: https://github.com/trianglegrrl/eveHap/compare/v1.3.2...HEAD
[1.3.2]: https://github.com/trianglegrrl/eveHap/compare/v1.3.1...v1.3.2
[1.3.1]: https://github.com/trianglegrrl/eveHap/compare/v1.3.0...v1.3.1
[1.3.0]: https://github.com/trianglegrrl/eveHap/compare/v1.2.0...v1.3.0
[1.2.0]: https://github.com/trianglegrrl/eveHap/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/trianglegrrl/eveHap/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/trianglegrrl/eveHap/compare/v0.1.2...v1.0.0
[0.1.2]: https://github.com/trianglegrrl/eveHap/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/trianglegrrl/eveHap/releases/tag/v0.1.1
