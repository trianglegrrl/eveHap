# AADR ancient individuals: eveHap against the haplogroups AADR lists

eveHap read the mtDNA reads of 100 ancient individuals from the Allen Ancient DNA Resource. Its
calls are compared with the mtDNA haplogroup AADR lists for each individual. **This is agreement,
not accuracy.** The AADR column ("mtDNA haplogroup if >2x or published") holds published calls or
AADR's own automatic calls, made with other software, mostly in PhyloTree Build 17 names. It is
not ground truth.

The reads were fetched on 2026-12-08 on the GCP VM (`popmix-fast`). eveHap was re-run on
2026-12-30 from the same slices, all six files at commit
`331e8ff15900e5b71e275b78a804892e21595e17` (2.0.0rc2), with the reviewed harness, after the
count rule on complete input (TASKS.md A42; `../a42/README.md`; see `../1kg-phase3/README.md`
for how eveHap was run; commands in `../rerun.sh`). No row differs in call, quality label or
warnings from the run before it at `20131fb91948e0836c34c640e6d42c20f03b3b5a` (2.0.0rc1,
2026-12-30, the release candidate's proof, `../rc1/README.md`): with default options 90 of
the 100 individuals show less than 99% of the genome, one more has a mean depth under 15, and
none of the 9 that are complete input moved.
No call, quality label or figure of that run differed from the runs before it, in this file's
git history:
the two files without the filter at `b9cabb9938a51fa792f591f90daaf69e458c3c20` (2026-12-08),
and the four `--damage-filter` files at `cf626c1da15fa7040ab11697a175aa2ad2c6d30b`
(2026-12-09), which leaves a site's damage-type minority bases out of its counts (TASKS.md
I14). The one difference in the rows: without the filter, 11 of the 100 now carry the warning
`SAMPLE_NAME_IS_FILE_NAME`, which did not exist at `b9cabb9`.
Ancestry is read from the tree's mt-MRCA node (`provenance.scoring_root`).

## Sources

- **Metadata.** AADR v66.p1, Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0 1.0. The file is
  `v66.p1_1240K.aadr.PUB.anno` (https://dataverse.harvard.edu/api/access/datafile/13994515,
  13,443,726 bytes). Its MD5 `a2db1ac16f0f3558ed66fb251e1d5c7d` matches Dataverse's. Its sha256 is
  `4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a` (`MANIFEST.tsv`).
  v66.p1 withdrew the 161 present-day genomes of Jacobs et al. 2019 that v62.0 and v66.0 hold:
  `aadr_select.py` refuses an older annotation and drops a withdrawn individual, and
  `tests/test_withdrawn_data.py` fails if a tracked file names one (`../../aadr_withdrawn.py`).
- **Reads.** The AADR genotype files carry no mtDNA, so the reads come from ENA. AADR gives each
  individual's ENA project. ENA's portal API (metadata only) gives each project's runs and
  submitted files.

## Choosing the 100 (`aadr_select.py`, `ranked.tsv`)

1. **Candidates.** Of the 23,089 individuals in the file, 12,966 have a haplogroup and an ENA
   project. Those are 502 projects, 382 of which return runs. An individual is a candidate when
   exactly one run matches its Individual ID (by sample title or alias), that run has a submitted
   BAM with its `.bai`, and the individual is in one project only. That gave 2,483 candidates.
2. **Ranking.** Candidates were shuffled (seed 20261207) and dealt round-robin over library types:
   ds.half, ds.minus, ss (single-stranded), and other. The type is read from the individual's
   library type in the `.anno` (column 45), which lists one entry per library
   (`aadr_select.py` `kind`): ss if any entry holds `ss`, else ds.minus if any holds `minus`,
   else ds.half if any holds `half`, else other (unlisted, or such as `ds.plus`). So a group
   can hold individuals with libraries of other types: of the 100, 4 of the 26 ds.minus
   individuals also have half-UDG libraries, and 3 of the 26 ss individuals also have ds.half
   ones (`LibraryType` in `expected.tsv`). The names are AADR's: ss single-stranded, ds
   double-stranded, `half` and `minus` partial and no UDG treatment, `ss.USER` USER-treated
   (UDG). The header text of that column is not in the committed files. Within a type the
   smaller BAM came first, with at most 10 individuals per project. 469 were ranked.
3. **Slicing (`aadr_slice.sh`, `slices.tsv`).** Candidates were tried in rank order until 100
   were sliced:
   - The BAM header was read remotely.
   - The contig named MT, chrM, chrMT, M, NC_012920.1 or rCRS with length 16,569 was sliced
     through the `.bai`, with no whole-BAM download.
   - 200 were tried: 100 sliced; 66 slices, 29 `.bai` downloads and 5 headers failed. Almost all
     failures were ENA refusing connections (`Connection refused`, `retrieval of region #0
     failed`), so they bear no relation to the data.
   - The 100 are from 36 projects: 26 ds.half, 26 ds.minus, 26 ss and 22 other.
   - Transfer was about 0.87 GB: 69 MB of slices and 799 MB of `.bai` files, 321 MB of them
     for the 66 slices that failed. The cap was 100 GB.
4. **Expected file (`expected.tsv`).** Each individual's AADR haplogroup and library type.
   eveHap names a BAM by its read groups' sample (`SM`) when they name exactly one, and by
   the file name otherwise. For 27 of the 100 that name is not the AADR Individual ID (e.g.
   `AL_JK_2067_S0_L005_R1_001.fastq` for JK2067). So `SampleID` is eveHap's name, read from each
   BAM's header with eveHap's own rule, and `Individual` is the AADR ID. Each damage-filter run
   is scored only against its own libraries (`expected.ds`/`expected.ss` subsets in
   `../rerun.sh`).

Every individual was read with default options, and again with `--damage-filter`. The filter's
`--library-type` was `single-stranded` for ss libraries and `double-stranded` for the rest.
`run.sh` holds the first-run commands, `../rerun.sh` the re-run.

## Results

Each cell gives n, %, and the 95% Wilson interval. "Ancestor" means eveHap is less specific than
AADR; "descendant" means it is more specific. "Not in tree" counts AADR names the tree does not
hold; they are outside n.

| Tree | Library | `--damage-filter` | n | Exact | Ancestor | Descendant | Other lineage | No call | Not in tree |
|---|---|---|---|---|---|---|---|---|---|
| rsrs | all | off | 93 | 54 (58%, 48–68) | 22 (24%, 16–33) | 10 (11%, 6–19) | 4 (4%, 2–11) | 3 (3%, 1–9) | 7 |
| rsrs | ds.half | off | 25 | 12 (48%, 30–67) | 7 (28%, 14–48) | 4 (16%, 6–35) | 2 (8%, 2–25) | 0 (0%, 0–13) | 1 |
| rsrs | ds.half | on | 25 | 13 (52%, 33–70) | 8 (32%, 17–52) | 3 (12%, 4–30) | 1 (4%, 1–20) | 0 (0%, 0–13) | 1 |
| rsrs | ds.minus | off | 25 | 10 (40%, 23–59) | 6 (24%, 11–43) | 4 (16%, 6–35) | 2 (8%, 2–25) | 3 (12%, 4–30) | 1 |
| rsrs | ds.minus | on | 25 | 11 (44%, 27–63) | 4 (16%, 6–35) | 5 (20%, 9–39) | 2 (8%, 2–25) | 3 (12%, 4–30) | 1 |
| rsrs | ss | off | 24 | 20 (83%, 64–93) | 3 (12%, 4–31) | 1 (4%, 1–20) | 0 (0%, 0–14) | 0 (0%, 0–14) | 2 |
| rsrs | ss | on | 24 | 20 (83%, 64–93) | 3 (12%, 4–31) | 1 (4%, 1–20) | 0 (0%, 0–14) | 0 (0%, 0–14) | 2 |
| rsrs | other | off | 19 | 12 (63%, 41–81) | 6 (32%, 15–54) | 1 (5%, 1–25) | 0 (0%, 0–17) | 0 (0%, 0–17) | 3 |
| rsrs | other | on | 19 | 15 (79%, 57–91) | 3 (16%, 6–38) | 1 (5%, 1–25) | 0 (0%, 0–17) | 0 (0%, 0–17) | 3 |
| rcrs | all | off | 97 | 58 (60%, 50–69) | 22 (23%, 15–32) | 10 (10%, 6–18) | 4 (4%, 2–10) | 3 (3%, 1–9) | 3 |
| rcrs | ds.half | off | 26 | 13 (50%, 32–68) | 7 (27%, 14–46) | 4 (15%, 6–34) | 2 (8%, 2–24) | 0 (0%, 0–13) | 0 |
| rcrs | ds.half | on | 26 | 14 (54%, 35–71) | 8 (31%, 17–50) | 3 (12%, 4–29) | 1 (4%, 1–19) | 0 (0%, 0–13) | 0 |
| rcrs | ds.minus | off | 25 | 10 (40%, 23–59) | 6 (24%, 11–43) | 4 (16%, 6–35) | 2 (8%, 2–25) | 3 (12%, 4–30) | 1 |
| rcrs | ds.minus | on | 25 | 11 (44%, 27–63) | 4 (16%, 6–35) | 5 (20%, 9–39) | 2 (8%, 2–25) | 3 (12%, 4–30) | 1 |
| rcrs | ss | off | 26 | 22 (85%, 66–94) | 3 (12%, 4–29) | 1 (4%, 1–19) | 0 (0%, 0–13) | 0 (0%, 0–13) | 0 |
| rcrs | ss | on | 26 | 22 (85%, 66–94) | 3 (12%, 4–29) | 1 (4%, 1–19) | 0 (0%, 0–13) | 0 (0%, 0–13) | 0 |
| rcrs | other | off | 20 | 13 (65%, 43–82) | 6 (30%, 15–52) | 1 (5%, 1–24) | 0 (0%, 0–16) | 0 (0%, 0–16) | 2 |
| rcrs | other | on | 20 | 16 (80%, 58–92) | 3 (15%, 5–36) | 1 (5%, 1–24) | 0 (0%, 0–16) | 0 (0%, 0–16) | 2 |

Files:

- `bam.{rsrs,rcrs}.json`: every individual, default options.
- `bam.{rsrs,rcrs}.damage-filter.ds.json`: the ds and other libraries, with the filter.
- `bam.{rsrs,rcrs}.damage-filter.ss.json`: the ss libraries, with the filter.

### What the rows show

- **The samples are small, so the intervals are wide.** Ancient libraries also vary greatly in
  how much mtDNA they hold:
  - 49 of 100 rows warn `LOW_DEPTH` and 9 warn `LOW_COVERAGE`.
  - The 3 no-calls (`NO_SUPPORTED_NODE`) are ds.minus libraries.
  - Some slices are a few kilobytes: 1240K-capture BAMs with few off-target mtDNA reads. AADR's
    haplogroup for such an individual may come from other data.
- **The damage filter helps the ds and other libraries.** Against the default options, on rcrs:
  - ds.half: one more exact call (14 of 26). The filter's read-end mask gains I15556 (H10d) and
    I11040 (W) and loses I12980 (D4j1b called D4j, at low depth).
  - ds.minus: one more exact call (11 of 25). X16 (J1c4) and scy193 (U5a2a1) become exact; Tep001
    (AADR K1a) becomes K1a+195, more specific.
  - other: three more (16 of 20), UKR171 (U5a1a2b), UKR169 (H1an1) and poz534 (H5a1).
  - ss: no change.

  Since the change of TASKS.md I14 the filter also leaves out, at any distance from the read end,
  a site's minority bases that are a damage-type change from its majority. Before it, the filter
  gave one more exact call each for ds.half and ds.minus and none for other: 38 of 71 ds and
  other on rcrs, now 41 (`docs/validation/i14-aadr-ds-diagnosis.md`).
- **Other-lineage calls are 4 of 97 on rcrs and 4 of 93 on rsrs.** They are the same four
  individuals on both trees, among them `T2` against `H6a1a` (I2051) and `H1+152` (rsrs
  `H1+152!`) against `K1a4a1b` (JK2067). They are worth a look.
- **AADR names missing from the trees:** 7 of 100 on rsrs, 3 on rcrs. Examples are `A2cb`,
  `M42a1b2`, and `NA`, which AADR writes for one individual.
