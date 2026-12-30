# Haplogrep 3 on the RSRS tree with same-letter back mutations (DEVIATIONS.md D5)

This rerun tests the cause given in D5 for most rsrs disagreements between eveHap and Haplogrep
3 on the 1000 Genomes phase 3 FASTA. It is concordance, not accuracy.

The RSRS tree often writes a back mutation with the letter it returns to: `182T` on one branch,
`182C!` below it. eveHap replays the path, so below `182C!` it expects 182C. Haplogrep 3 undoes a
change only when the back mutation repeats its letter (`182T!`), so it still expects `182T`.

`rewrite_back_mutations.py` rewrites the bundled RSRS tree (sha256 `6f517e79...`) in the form
Haplogrep 3 reads as eveHap does: `182C!` after `182T` becomes `182T!`, and a back mutation with
nothing to undo, or written `!!`, becomes a forward change (`182T!!` becomes `182T`). It rewrote
342 polys; the result has sha256
`ec9531c7a6e321c2af0d3ad2c27fe25a8c82807955cbb24947eb4a2a247bcaa7`. Haplogrep 3.3.2 then
classified the same 2,534 ungapped records with that tree and the same weights. `run.sh` holds
the commands.

## Files

- `haplogrep3.fasta.rsrs-same-letter.txt`: Haplogrep 3's calls with the rewritten tree (the first
  five columns of its extended report).
- `not-found.rsrs.tsv`: for the polys most often listed, the number of calls whose extended
  report lists the poly as not found, on the bundled tree and on the rewritten one.
- `rewrite_back_mutations.py`, `run.sh`: how to rerun.

## Results

Against eveHap's rsrs calls (`../fasta.rsrs.json`, run at `331e8ff`; Haplogrep 3 was not run
again):

| Haplogrep 3 on | Agrees with eveHap | Disagrees |
|---|---|---|
| the bundled tree | 2,395 | 139 |
| the rewritten tree | 2,445 | 89 |

63 of the 139 disagreements agree with the rewritten tree, and 13 agreements become
disagreements. Against eveHap's calls at `20131fb`, before the count rule on complete input
(TASKS.md A42) moved 102 calls, the table read 2,295 and 239, 2,345 and 189, with 62 of the
239 and 12: HG01205 (`L3b1a+16124T!`) now has the rewritten tree's call, and NA18546 (`B4a5`)
the bundled tree's. Against eveHap's calls at `b9cabb9` (unchanged at 59bfd1f) the table read 2,323
and 211, 2,385 and 149, with 68 of the 211 and 6: counting a multi-base deletion once (TASKS.md
A34) moved 40 calls, and for six of them (HG01073, HG01323, HG01326, HG01369, NA18541,
NA19732) eveHap's call was the rewritten tree's and is now the bundled tree's.

`182T` is listed as not found for 2,263 calls on the bundled tree and 3 on the
rewritten one; `15301A` for 1,245 and 4. Haplogrep 3 no longer calls `H3am` (it did for 9).
`tests/test_same_letter_rerun.py` checks these counts from the committed files (the not-found
counts against `not-found.rsrs.tsv`), and checks that each golden-set row explained by D5 agrees
with the rewritten tree.
