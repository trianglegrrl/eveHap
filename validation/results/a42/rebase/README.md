# A42 on the speed stack: the calls that moved

The depth rule (TASKS.md A42) was rebased onto the speed stack on 2027-01-01 (TASKS.md
A42, the note `_Rebased_`). These are the calls that differ between the stack without the
rule (`e381520`) and with it (`f2ed69c`, the rebased `depth-cumulative` before it was moved
onto `29719c7`, a commit that changes help text and documents only), from
`evehap classify --tree-type T --output-format tsv` on a Mac, every column compared but
`input` and `evehap_version`. Each row is a moved call: the old and new call, score and
quality label, and the columns that differ. The files hold no genotypes; every sample id
is a public 1000 Genomes id already in `../moved_calls.tsv` or `../moved_calls_vm.tsv`.

- `moved.tsv`: the golden set, `tests/fixtures/golden`, 129 records on `rcrs`, `rsrs` and
  `rcrs17` (sets `golden.*`): 12, 7 and 9 rows. The HSD fixture
  (`tests/fixtures/synthetic_samples.hsd`, 4 rows on each tree) moved none.
- `moved.big.tsv`: the 2,534 sequences of 1000 Genomes phase 3 as the ungapped FASTA
  (sha256 `6df01302aaa70a594c3c8e544529f3b5bd200839f82f32691815d833c1db07e4`; sets
  `kg.fasta.*`) and as an HSD file made from it (sha256
  `e2122cd4009ed28b6ce9f7ed09854b0df1357f33ddbf9175796a89fb6c69f7eb`, not committed; sets
  `kg.hsd.*`): 142, 101 and 103 rows from each.

15,603 calls, 720 moved. Against the record of the rule before the rebase
(`../moved_calls.tsv`; `../moved_calls_vm.tsv` for `rcrs17`; less HG04182 on `rsrs`, which
`EHCAW` took back, `../cumulative/moved_calls.tsv`): the same samples with the same old and
new call, score and label; 0 recorded and not moved, 0 moved and not recorded, 0 moved to
another call. The HSD rows have no record of their own; they equal the FASTA's.

Not in these files: the phase 3 VCF, the reads (HGDP, NYGC, AADR) and the truth
simulation, which were not run at the rebase.
