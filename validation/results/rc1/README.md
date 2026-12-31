# Release proof for 2.0.0rc1

What was run to prove the release candidate, where, when and at which commit, and what it
gave. Agreement with another tool is concordance, not accuracy.

- **Commit.** `20131fb91948e0836c34c640e6d42c20f03b3b5a`, the commit that sets the version to
  2.0.0rc1. The installed package reported `2.0.0rc1`.
- **Machine.** The GCP VM `popmix-fast` (44 cores, Linux x86_64, Python 3.12.3), in a fresh
  virtual environment made for this commit.
- **When.** 2026-12-29 22:54 UTC to 2026-12-30 01:41 UTC, 2 h 47 min in all, as one job.

**Caveat: `20131fb` is 4 commits behind `c8cf496`, the tip of the branch when these results
were committed.** The four (`7d7e7c6`, `370aaaa`, `559ae68`, `c8cf496`, all TASKS.md K10)
change `.github/workflows/release.yml`, `AGENTS.md`, `TASKS.md` and `tests/test_workflows.py`,
and nothing under `evehap/`, `validation/` or `tests/truth/`. So the code that makes calls is
the code proved here, but the suite below ran without the tests those commits add to
`tests/test_workflows.py`, and nothing here was run at the later commits.

## Steps, clock times and results

Times are UTC, from the job's log. The log itself is not committed.

| Step | Start | End | Took | Result |
|---|---|---|---|---|
| Virtual environment and install | 22:54:28 | 22:54:43 | 15 s | `2.0.0rc1` installed |
| Test suite, 40 workers | 22:54:43 | 23:01:08 | 6 min 25 s | 6,823 passed, 81 skipped, 0 failed |
| Real data on the bundled trees, 59 commands | 23:01:54 | 23:09:03 | 7 min 9 s | 15,344 rows, 0 calls moved |
| AADR BAMs on the mitoLeaf tree, 10 commands a commit | 23:09:03 | 23:09:25 | 22 s | 100 rows, 0 calls moved |
| Inputs copied from the bucket | 23:09:25 | 23:19:26 | 10 min 1 s | |
| Validation, `../rerun.sh` on all five sets | 23:19:55 | 01:17:27 | 1 h 57 min 32 s | the JSON files beside this directory |
| Truth simulation, 40 workers | 01:17:29 | 01:41:25 | 23 min 56 s | 80,000 calls, 0 rows differ |

The local copies of the bucket inputs were deleted when the validation ended.

### Test suite

`pytest` on 40 workers, 6,904 tests collected: 6,823 passed, 81 skipped, 43 warnings, in
383.42 s.

### Real data on the bundled trees, against the proof before it

The 2,534 samples of the 1000 Genomes phase 3 chrMT FASTA and VCF on `rcrs`, `rsrs` and
`rcrs17`, and 140 BAMs (100 AADR, 20 HGDP, 20 NYGC), compared row by row on every field with
the same commands' output at `24944b6`: 15,344 rows, 0 calls moved. All 15,344 rows differ in
one field, `evehap_version`, and in no other.

### AADR BAMs on the pinned mitoLeaf tree

The 100 AADR BAMs with `--tree-type mitoleaf`, at `cdbaa65` (before the tree was scored with
weights derived from its own branch counts, TASKS.md A35 and A37) against `20131fb`: 100 rows
in each, 0 calls moved. 73 rows are scored with the weights, and 6 of them differ in their
quality label only. 27 rows are reads below the 5x floor, scored with every mutation weighing
the same and marked `UNWEIGHTED_LOW_DEPTH`.

### Validation

`../rerun.sh 1kg-phase3 1kg-nygc nygc-vs-evehap hgdp aadr` with `COMMIT` set to the commit
above, 14 workers, from the inputs, slices and Haplogrep 3.3.2 outputs kept from 2026-12-07
and 08. Each set started at:

| Set | Start | Took |
|---|---|---|
| `1kg-phase3` | 23:19:55 | 2 min 12 s |
| `1kg-nygc` | 23:22:07 | 37 min 55 s |
| `nygc-vs-evehap` (a re-score) | 00:00:02 | 1 s |
| `hgdp` | 00:00:03 | 1 h 15 min 18 s |
| `aadr` | 01:15:21 | 2 min 6 s |

The 17 JSON files replace those in `../1kg-phase3`, `../1kg-nygc` (which holds the
`nygc-vs-evehap` files too), `../hgdp` and `../aadr`, in the form they had: the harness's own
output with the VM user's home directory written `~`. `../1kg-nygc/evehap.fasta.*.tsv` and
`../1kg-phase3/vcf-vs-fasta.tsv` were made again from them; the sha256 of each `evehap.fasta`
file is the one its results file records for its expected file.

Old is the committed run before this one: `b9cabb9` (1.0.0.dev0, 2026-12-08), and `cf626c1`
(2026-12-09) for the AADR `--damage-filter` files. Each cell is old → new; one number where
the two are equal. n is the same in both runs.

| Results file | n | Exact | Ancestor | Descendant | Other lineage | No call | Calls moved |
|---|---|---|---|---|---|---|---|
| `1kg-phase3/fasta.rcrs.json` | 2534 | 2357 → 2318 | 175 → 173 | 1 → 42 | 1 | 0 | 43 |
| `1kg-phase3/vcf.rcrs.json` | 2534 | 2349 → 2311 | 183 → 181 | 1 → 41 | 1 | 0 | 42 |
| `1kg-phase3/fasta.rsrs.json` | 2534 | 2323 → 2295 | 165 → 159 | 38 → 72 | 8 | 0 | 40 |
| `1kg-phase3/vcf.rsrs.json` (not a valid comparison) | 2534 | 1351 → 1360 | 310 → 301 | 852 | 21 | 0 | 39 |
| `1kg-nygc/bam.rcrs.vs-haplogrep3-fasta.json` | 500 | 452 | 32 | 15 | 1 | 0 | 0 |
| `1kg-nygc/bam.rsrs.vs-haplogrep3-fasta.json` | 500 | 445 | 35 | 19 | 1 | 0 | 0 |
| `1kg-nygc/bam.rcrs.vs-evehap-fasta.json` | 500 | 477 → 485 | 1 | 22 → 14 | 0 | 0 | 0 |
| `1kg-nygc/bam.rsrs.vs-evehap-fasta.json` | 500 | 477 → 483 | 2 | 21 → 15 | 0 | 0 | 0 |
| `hgdp/bam.rcrs.vs-haplogrep3-vcf.json` | 828 | 761 | 42 | 23 | 2 | 0 | 0 |
| `hgdp/bam.rcrs.vs-haplogrep3-fasta.json` | 828 | 761 | 42 | 23 | 2 | 0 | 0 |
| `hgdp/bam.rsrs.vs-haplogrep3-fasta.json` | 828 | 740 | 49 | 37 | 2 | 0 | 0 |
| `aadr/bam.rcrs.json` | 97 | 58 | 22 | 10 | 4 | 3 | 0 |
| `aadr/bam.rsrs.json` | 93 | 54 | 22 | 10 | 4 | 3 | 0 |
| `aadr/bam.rcrs.damage-filter.ds.json` | 71 | 41 | 15 | 9 | 3 | 3 | 0 |
| `aadr/bam.rcrs.damage-filter.ss.json` | 26 | 22 | 3 | 1 | 0 | 0 | 0 |
| `aadr/bam.rsrs.damage-filter.ds.json` | 69 | 39 | 15 | 9 | 3 | 3 | 0 |
| `aadr/bam.rsrs.damage-filter.ss.json` | 24 | 20 | 3 | 1 | 0 | 0 | 0 |

What moved, and why:

- **The 164 calls moved on the phase 3 FASTA and VCF are those of TASKS.md A34**, an insertion
  or deletion of several bases counted once. Sample for sample, with the same old and new
  call, they are the 43, 42, 40 and 39 rows `../a34/moved_calls.tsv` lists for these four
  sets. On `rcrs`, 41 FASTA calls (40 VCF) that agreed with Haplogrep 3 are now more specific
  than it, and 2 less specific calls now agree. So agreement with Haplogrep 3 on the FASTA on
  `rcrs` is 2,318 of 2,534, 91.5% (95% Wilson interval 90.3 to 92.5), where it was 2,357,
  93.0%: the figure A34 predicted.
- **No call from reads moved.** The two `vs-evehap-fasta` rows moved because the FASTA calls
  they are scored against did: 8 of the 500 people's FASTA calls on `rcrs` and 6 on `rsrs` are
  among A34's, and each moved to the call the reads already gave.
- **Nothing else moved a call.** TASKS.md A36 (the reference's haplogroup) moved none on these
  sets, as expected.
- **Fields other than the call.** Quality labels differ for 31, 30, 27 and 28 samples of the
  four phase 3 files, 4 and 8 of the NYGC BAMs (`rcrs`, `rsrs`), 1 and 3 of the HGDP BAMs, and
  no AADR row. `BACKED_OFF` is gone from 2 or 3 rows and new on 4 or 5 in each phase 3 file.
  11 AADR rows without the filter gained `SAMPLE_NAME_IS_FILE_NAME`, a warning added since
  `b9cabb9`. The quality labels of the BAMs were not traced to a task here: every commit from
  `b9cabb9` to `20131fb` lies between the two runs.

### Truth simulation

`python -m tests.truth.simulation --workers 40 --commit 20131fb`, seed 20261206: 80,000
samples in 23.8 minutes. 0 rows differ from the run at `24944b6`. Exact 54,965, ancestor
22,146, no call 2,716, wrong 173, wrong and labelled "high" 11.

Its `calls.tsv.gz` holds the same 80,000 rows, byte for byte once decompressed, as the
committed `tests/truth/simulation/results/calls.tsv.gz` (run at `364d33e`), and its `table.txt`
differs from the committed one only in five header lines (commit, version, run time, command,
minutes). The committed simulation files were therefore left as they are.
