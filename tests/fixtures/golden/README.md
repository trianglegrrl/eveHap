# Golden set: 1000 Genomes phase 3 against Haplogrep 3

The data behind `tests/test_golden_haplogrep3.py` (TASKS.md M4). It holds 129 mtDNA sequences
from the public 1000 Genomes phase 3 chrMT FASTA, and Haplogrep 3.3.2's calls for them on eveHap's
two bundled trees. Agreement with Haplogrep 3 is concordance, not accuracy.

Bundling them is an exception, made by the owner on 2026-12-09 (TASKS.md, Decisions), to the rule
that no person's genotypes are committed. It covers open, consented 1000 Genomes data only.

## Files

- `1kg_phase3_chrMT_golden.fasta.gz`: the 129 records, gzip with no time stamp, in the source
  file's order.
- `haplogrep3.rcrs.txt`, `haplogrep3.rsrs.txt`: Haplogrep 3's lines for them, copied unchanged
  from `validation/results/1kg-phase3/haplogrep3.fasta.{rcrs,rsrs}.txt`.
- `haplogrep3.rcrs17.txt`: Haplogrep 3.3.2's calls for the same records on `phylotree-rcrs@17.3`,
  the tree eveHap bundles as `rcrs17` (the same tree and weights sha256; TASKS.md E6). Run on the
  VM on 2026-12-10 on the records prepared as `validation/results/1kg-phase3/run.sh` prepares
  them (ungapped, upper case); its sha256 is in `MANIFEST.tsv`.
- `selection.tsv`: why each record was chosen.
- `explained.tsv`: every disagreement with Haplogrep 3, with the eveHap call and the entry of
  `DEVIATIONS.md` that explains it.
- `MANIFEST.tsv`: the source's URL and sha256, the record count and the fixture's sha256.

## Source

- File: `chrMT_sequences_2534.20160505.fasta.gz`, in
  <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/MT/> (the full URL is
  `source_url` in `MANIFEST.tsv`)
- sha256 of that file: `43751e522a83b79de11347669d35a6f9ea52abdb8da17dfc66e4e3614dad3f39`
  (2,529,808 bytes; EBI publishes no checksum, so this sha256 was taken by us at download, as in
  `validation/results/1kg-phase3/README.md`)
- Terms: IGSR data reuse, under the Fort Lauderdale principles.

The records are written as both tools read them in the C3 validation: gaps (`-`) removed, upper
case, LF line ends. Haplogrep 3 refuses `-`.

## How the records were chosen

`scripts/build_golden_set.py` chooses them from the committed C3 results alone, so anyone can
rebuild the same files from the source. The C3 results are the run at `b9cabb9`:
`validation/results/1kg-phase3/fasta.{rcrs,rsrs}.json` as they are at commit `c8cf496`. Those
files now hold the run at `20131fb` (2.0.0rc1), in which 43 and 40 calls differ (TASKS.md
A34), so check that commit's two files out before rebuilding:

```bash
python scripts/build_golden_set.py chrMT_sequences_2534.20160505.fasta.gz
```

1. Breadth: per macro-haplogroup of Haplogrep 3's rcrs call (27 of them, `L0` to `Z`), `2 + n //
   100` of its `n` samples.
2. Back-off: per tree, 10 samples whose eveHap call is an ancestor of Haplogrep 3's and carries
   `BACKED_OFF`.
3. Every other kind of disagreement: per tree, one sample for each (outcome, Haplogrep 3's call,
   eveHap's call).

Within each group, samples are taken in order of the sha256 of their id. The set is weighted
towards disagreements. Its agreement rates (rcrs 119 of 129, rsrs 82 of 129) are therefore far
below the C3 rates (93.0% and 91.7%). The records were chosen before `rcrs17` was added (from
the rcrs and rsrs calls only); on it, 122 of 129 agree. When the set was built the three were
110, 70 and 116; counting a multi-base indel once moved four records on each tree, to 108, 74
and 114 (TASKS.md A34, DEVIATIONS.md D16); testing a branch of a complete sequence by count
gave 7, 4 and 5 records Haplogrep 3's call (to 115, 78 and 119), and not holding a complete
sequence back below a contradicted ancestor, away from the reference, 4, 3 and 3 more (TASKS.md
A42, DEVIATIONS.md D1 and D4). Weighing eight states of the RSRS tree by the branches that
reach them gave one more rsrs record Haplogrep 3's call, HG03640 (to 82; TASKS.md A44,
DEVIATIONS.md D17).

## What the test requires

On each tree, every call that differs from Haplogrep 3's must be a row of `explained.tsv` with
that eveHap call. A disagreement not listed, a listed one whose call changed, and a listed one
that now agrees each fail, and the one failure lists them all with what to do. Exact agreements
must reach the records less the listed rows. `EXACT_FLOOR` in the test (119, 81 and 122) bounds that
from below: a list that grows past it fails until the floor is lowered on purpose. A listed
sample must be in the set.
