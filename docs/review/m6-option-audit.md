# M6: every option against every input format

TASKS.md M6: "An option that a mode would ignore is an error that says why. Audit every option
against every input format." Audited on branch `b-refuse` from `1.3-work` (747c406), 2026-12-11,
by reading the code and by running `evehap classify` on each format with and without each option.

## How it was checked

Inputs, one per format:

| Format | File |
|---|---|
| BAM | `tests/fixtures/ERR1341819.chrM.bam` |
| CRAM | `tests/fixtures/ERR1341839.chrM.bam`'s 30 reads written as a CRAM on contig `MT` against the bundled rCRS (pysam) |
| VCF | two samples, six records on `chrM`, one of them `FILTER=LowQual` |
| gVCF | the same calls as one sample with `<NON_REF>` reference blocks covering 1-16569 |
| FASTA | the first record (HG00130) of `tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz` |
| FASTA, gzipped | the same record, gzipped |
| HSD | `tests/fixtures/synthetic_samples.hsd` (4 lines) |
| Microarray | `tests/fixtures/arrays/yoruba_23andme.txt` |

Each was classified with `-q --output-format json`, then again with one option added (and, for an
option that needs another, against a base run with that other option). Rows were compared on every
field but `provenance` and `tree`. "Refused" is exit 2 before any input is read.

An option is **used** for a format when the code reads it for that format; identical rows on one
small fixture do not make it ignored (`--min-major-fraction 0.6` changes nothing on the 1819 BAM
because no site there sits between 0.6 and 0.9, but it is passed to the BAM consensus). It is
**ignored** when no code path for that format reads it, and the run shows identical rows.
**Partly** is used, but not in the way the name suggests (said in the row).

## `classify`

Columns: BAM, CRAM, VCF, gVCF, FASTA, FASTA gzipped, HSD, microarray.

| Option | BAM | CRAM | VCF | gVCF | FASTA | FASTA.gz | HSD | Array |
|---|---|---|---|---|---|---|---|---|
| `--tree-type` | used | used | used | used | used | used | used | used |
| `--format` | used | used | used | used | used | used | used | used |
| `--output`, `-o` | used | used | used | used | used | used | used | used |
| `--output-format` | used | used | used | used | used | used | used | used |
| `--json-output` | used | used | used | used | used | used | used | used |
| `--tree` | used | used | used | used | used | used | used | used |
| `--root` (with an XML `--tree`) | used | used | used | used | used | used | used | used |
| `--method` | used | used | used | used | used | used | used | used |
| `--top-n` (JSON output) | used | used | used | used | used | used | used | used |
| `--quiet`, `-q` | used | used | used | used | used | used | used | used |
| `--reference` | partly | partly | partly | partly | partly | partly | partly | partly |
| `--damage-filter` | used | used | refused | refused | refused | refused | refused | refused |
| `--library-type` | used | used | refused | refused | refused | refused | refused | refused |
| `--min-depth` | used | used | refused | refused | refused | refused | refused | refused |
| `--min-major-fraction` | used | used | refused | refused | refused | refused | refused | refused |
| `--sample-id` | refused | refused | used | used | used | used | used | refused |
| `--include-filtered` | **ignored** | **ignored** | used | used | **ignored** | **ignored** | **ignored** | **ignored** |
| `--callable-bed` | refused | refused | used | used | refused | refused | refused | refused |

144 cells: 97 used, 8 partly, 33 already refused (exit 2 before this task), 6 ignored.

Notes on the cells that are not plain "used":

- `--reference`, partly, every format: deprecated in 1.1.0 and removed in 2.0 (owner, 2026-12-09).
  It is checked to hold the rCRS and refused (exit 2) if it does not, and it warns on stderr; no
  input is read from it (`evehap/inputs.py` `get_adapter`: every adapter gets the bundled rCRS).
  Left as the owner decided.
- `--method`: `auto` and `kulczynski` are the same method (rows identical, as documented); used.
- `--top-n`: identical rows on the BAM and the array, which have one alternative or none; it is
  passed to `Classifier(top_n=...)` for every format. With TSV or text output and no
  `--json-output` it is already refused (H5, `evehap/cli.py` `_checked_options`).
- `--sample-id` on the one-sample gVCF and FASTA: identical rows because the id named is the only
  sample; another id fails the row, so it is used.
- Already refused (A7, A19, B3, H1, H6): `--damage-filter`, `--library-type`, `--min-depth`,
  `--min-major-fraction` without reads (`evehap/run.py` `_require_reads`), `--sample-id` on a
  one-sample format (`evehap/inputs.py` `refuse_sample_id`), `--callable-bed` on anything but a VCF
  (`evehap/inputs.py` `check_callable_bed`). Each message names the option, the input and its
  detected format, and says to leave the option out.

### Evidence for the ignored cells

`--include-filtered` (read records whose FILTER is not PASS) is passed to `VCFAdapter` only:
`evehap/inputs.py` `get_adapter` gives `include_filtered` to the `vcf` branch and to no other.
BAM, CRAM, FASTA, HSD and array files have no FILTER column. Runs with and without it:

| Input | Without | With `--include-filtered` |
|---|---|---|
| BAM | exit 0, 1 row | exit 0, 1 row, identical |
| CRAM | exit 0, 1 row | exit 0, 1 row, identical |
| FASTA | exit 0, 1 row | exit 0, 1 row, identical |
| FASTA, gzipped | exit 0, 1 row | exit 0, 1 row, identical |
| HSD | exit 0, 4 rows | exit 0, 4 rows, identical |
| Microarray | exit 0, 1 row | exit 0, 1 row, identical |
| VCF (for contrast) | exit 0, 2 rows | 2 of 2 rows differ (7028T read) |
| gVCF (for contrast) | exit 0, 1 row | 1 of 1 row differs |

Worse than doing nothing, it was recorded in each row's provenance as `include_filtered: true`
for inputs it never touched.

## Other commands

| Command | Option | Verdict |
|---|---|---|
| `info` | `--reference` on an input file | partly: checked to hold the rCRS, warns, changes nothing (deprecated; owner, 2026-12-09) |
| `info` | `--reference` on a tree file | already refused |
| `info` | `--root` on a `.xml` tree | used |
| `info` | `--root` on anything else | already refused |
| `damage` | `--library-type`, `--output-format` | used (text and JSON report the chosen model; JSON gives both) |
| `damage` | on a file that is not BAM/CRAM | not an option question: exit 1, "not alignments" |
| `install-skill` | `--dest`, `--force` | used |
| `version` | none | |
| `download` | `--outdir` | used, with `--list` too (it marks the files already there) |
| `download` | `--category`, `--resource`, `--force`, `--check-updates` with `--list` | **ignored** |
| `download` | `--force` with `--check-updates` | **ignored** |
| `download` | `--category` (given) with `--resource` | **ignored** |

Evidence: `evehap/downloads.py` `download` returns after `_list_resources` before it reads
`--category`, `--resource`, `--force` or `--check-updates`; `evehap download -o DIR --list` printed
the same bytes with each of `--force`, `--category phylotree`, `--resource mitoleaf-tree`,
`--check-updates`, and even `--category reference` and `--resource rcrs`, which are refused
without `--list`. `_check_updates` takes no `force`. `_chosen_resources` returns the
`--resource` names without looking at `--category`.

## What this task refuses

Each is a usage error (exit 2) raised before any input is read or any file is downloaded. Options
with a default (`download --category`) are refused only when given on the command line or in the
environment (click's parameter source), never because of their value.

| Combination | Where |
|---|---|
| `classify --include-filtered` with a BAM, CRAM, FASTA (gzipped or not), HSD or array input | `evehap/inputs.py` `refuse_include_filtered` |
| `download --list` with `--category`, `--resource`, `--force` or `--check-updates` | `evehap/downloads.py` `_refuse_ignored` |
| `download --check-updates --force` | same |
| `download --resource` with `--category` | same |

`evehap.classify(path, include_filtered=True)` on an input that is not a VCF raises the same
message as `ValueError` (`OptionError`), as the Python API does for every refusal of
`check_options`.

## Mixed batches

One `classify` call may name inputs of several formats. The rule is the one A7, A19, B3 and H1
already apply: an option that some input cannot use refuses the whole run, naming the first such
input and its format. `--include-filtered` follows it. With more than one input, each of these
refusals says what to do: leave the option out, or classify the inputs that can use it in a run of
their own. Rows never depend on which other files
shared the run, and nothing an option was meant to do is silently skipped for part of a batch. A
batch that mixes formats gives each format's options in a call of its own (one call for the BAMs
with `--damage-filter`, one for the VCFs with `--include-filtered`).

The looser rule (refuse only when the option applies to no input, warn for the rest) was
considered and not taken: it would turn six refusals shipped since 1.0 into warnings, and a
warning on stderr is lost under the pipelines' `-q` logs. It is listed for the owner in TASKS.md.

## Pipelines

Both pipelines run `classify` once per input. Nextflow passed `--damage-filter` and `--sample-id`
to every input, and Snakemake `--damage-filter`, so `damage_filter: true` already failed every VCF
and FASTA sample with exit 2. Nextflow now withholds an option only from an input whose name, in
any case, says it cannot use it, with the suffixes of `evehap/formats.py`: `--damage-filter` from
VCF, FASTA (gzipped too) and HSD names, `--sample-id` from BAM and CRAM names. Any other name
(`.txt`, `.csv`) gets the option, and `classify` refuses it loudly if the content shows it does
not apply: an option is never dropped silently. Snakemake collected only lower-case `.bam`,
`.cram`, `.vcf`, `.vcf.gz`, `.fasta` and `.fa` files (a `.BAM` was not collected: a gap before this
task, left as it was) and passed `--damage-filter` to the `.bam` and `.cram` ones. L14 then made
it collect every suffix evehap reads, in any case, and withhold `--damage-filter` by the same rule
as Nextflow. Neither passes
`--include-filtered`.
