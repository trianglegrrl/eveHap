# evehap damage

Measure ancient DNA damage in a BAM aligned to rCRS: C->T at the 5' end of reads and,
at the 3' end, G->A (double-stranded library) or C->T (single-stranded), less the rate
inside reads. Also says which library type the damage fits and which `classify` options
to use.

## Synopsis

```text
evehap damage [--library-type TYPE] [--output-format FORMAT] BAM_FILE
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `BAM_FILE` | path | required | A BAM aligned to rCRS; a regular file. |
| `--library-type` | choice: `double-stranded`, `single-stranded` | `double-stranded` | Model the rates are measured with. `double-stranded`: C->T at the 5' end, G->A at the 3' end. `single-stranded`: C->T at both ends. The library fit is reported either way and never changes this. |
| `--output-format` | choice: `text`, `json` | `text` | `json` adds both library models, the library fit and the suggested `classify` options. |

## Inputs and outputs

Reads the BAM against the bundled rCRS (bases and mapping quality of Q20 or more). A BAM
with more than 10,000 mapped reads on the mtDNA is sampled: every k-th read, so at most
10,000 reads are analysed. Text output (lines marked `[...]` left out here):

```text
Analyzing: ERR1341839.chrM.bam
Library: double-stranded

Reads analyzed: 26

C->T from the 5' end (position: rate [95% interval] damaged/total):
  1: 26.67% [10.90%-51.95%] 4/15
  [...] positions 2 to 5 and the interior, then the same for G->A from the 3' end
Excess over interior: C->T 26.67% (5'), G->A 50.00% (3')
Verdict: too few reads, or rates too uncertain, to decide

Library fit: cannot tell (substitutions only one library type makes):
  [...] one line per library type, and the rule
```

When the verdict is ancient, a last line reads `Consider: evehap classify ...
--damage-filter` (with `--library-type single-stranded` when that library fits).

JSON keys: `file`, `library_type`, `reads_analyzed`, `verdict`, `models` (for each library
type: `verdict`, `five_prime`, `three_prime`, each with per-position counts, rates and 95%
intervals), `library_fit` (`verdict`, the signals of each type) and `suggested_options`
(a list such as `["--damage-filter"]`, or null).

Exit code 1 when nothing could be measured or `BAM_FILE` is not a regular file; 2 on a
usage error.

## Examples

```bash
# runs
evehap damage ERR1341839.chrM.bam
evehap damage ERR1341839.chrM.bam --output-format json
evehap damage ERR1341839.chrM.bam --library-type single-stranded
```

```bash
# not run: needs your file
evehap damage ancient.bam --output-format json > damage.json
```

## Reading the result

- `verdict`: `ancient` when either end's excess over the interior is above 3% with 95%
  confidence; `no damage` when every end with enough bases (50) is below it; else
  `inconclusive`. A UDG-treated ancient library shows no damage.
- Library fit: `double-stranded`, `single-stranded` or `cannot tell`, from the
  substitutions only one library type makes. A library is named when its own signal is
  above 3% and the other's at or below it, with 95% confidence, each from at least 10
  bases.
- `suggested_options` (or the `Consider:` line) gives the `classify` options; null means
  no damage filter is needed.

## Caveats

- Few reads give wide intervals and an `inconclusive` verdict; the example BAM is one.
  `damage` suggests `classify --damage-filter` only for an `ancient` verdict. With an inconclusive
  one, decide from what you know of the sample (its age, a `DAMAGE_SUSPECTED` row).
- The BAM must be aligned to rCRS coordinates.
- `damage` only measures. Filtering happens in `classify --damage-filter`, which warns
  `LIBRARY_MISMATCH` when the damage fits the other library type.
