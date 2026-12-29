# Method log: DRAFT

Draft of 2026-12-29 for the owner, not approved. harnesskit reads `METHOD_LOG.md` at the
repository root, so this file does nothing where it is: when its values are decided it moves
there and is committed before `hk lock add`. Each entry says which of its values are not
decided. Analyses D (`low-depth-ancient`) and E (`simulation`) have no entry, since they have
no configuration, and so cannot be locked.

## 1. Head to head on the same people (2026-12-29)
**Analysis:** head-to-head
**Plan:** new
**Now:** Every runnable tool of `harness/bench.toml` classifies the 2,534 people of 1000
Genomes phase 3 from each input kind it reads (FASTA, VCF, PLINK for HiMC), on PhyloTree 17
where it allows it and on its own tree otherwise; eveHap and Haplogrep 3 also on their
default trees. Each call is placed on PhyloTree 17 and on mitoLeaf and related to Haplogrep
3.3.2's call for the same person. HGDP is in GOAL.md and has no configuration yet.
**Reason:** GOAL.md A: to show where tools differ, not who is right.
**Known before the change:** eveHap's concordance with Haplogrep 3.3.2 on these people on
the Forensic Update and RSRS trees (`validation/results/1kg-phase3`), and on PhyloTree 17
for the 129 of the golden set (`tests/fixtures/golden`). No other tool has been run.
**Truth:** haplogrep3-same-tree
**Pass mark:** none. This is concordance, and GOAL.md sets no pass mark on it.
**After a result:** yes

## 2. Mother and child (2026-12-29)
**Analysis:** mother-child
**Plan:** new
**Now:** Every runnable tool classifies the mothers and children of the 602 trios of the
1000 Genomes 30x set from reads, by the route its authors recommend (decision 5), and then
each child's reads thinned to stated depths. Scored as conflicts between mother and child,
and between a thinned child and the tool's own full-depth call for the mother, beside the
detail reached. Not decided: the depths and seeds, the no-call limit, the canary floor.
**Reason:** GOAL.md B: a mother and child on different lineages prove an error without any
tool's tree as the judge.
**Known before the change:** No mother-child run has been made and the trio reads are not
fetched. Three accuracy findings on mitoLeaf are open (TASKS.md A34 to A36).
**Truth:** mother-child, thinned-child-vs-mother
**Pass mark:** eveHap's primary configuration has no significantly more conflicts than any
other tool's (exact McNemar test on the pairs, alpha 0.05, which is not decided), at detail
no lower (decision 1).
**After a result:** no

## 3. Tree or algorithm (2026-12-29)
**Analysis:** tree-or-algorithm
**Plan:** new
**Now:** eveHap on PhyloTree 17 and on mitoLeaf, and Haplogrep 3 on PhyloTree 17, on the
mitoLeaf authors' Haplogrep 3 tree and on Mitotree, on the phase 3 sequences; eveHap and
Haplogrep 3 on both trees on the mother-child reads. The differences between each tool's
copy of a tree are stated beside the result. Nothing built from Mitotree is exported until
the owner says its authors' approval has come (decision 3).
**Reason:** GOAL.md C: the same algorithm on two trees isolates what the finer tree adds.
It decides eveHap's default tree (decision 2).
**Known before the change:** A first look at the two mitoLeaf files (GOAL.md C). Three
accuracy findings on mitoLeaf are open (TASKS.md A34 to A36). No mother-child run.
**Truth:** mother-child, haplogrep3-same-tree
**Pass mark:** mitoLeaf becomes eveHap's default only if eveHap on mitoLeaf has no more
mother-child conflicts than eveHap on PhyloTree 17, at detail no lower; the detail gained is
read from the export (decision 2).
**After a result:** no

## 4. Speed and memory (2026-12-29)
**Analysis:** speed-memory
**Plan:** new
**Now:** Every runnable tool on the phase 3 FASTA and VCF and on the mother-child reads, on
one Linux x86_64 machine (`popmix-fast`, decision 8), one thread on one core, three
repetitions: median wall time, CPU time and peak memory of the process tree, with
preparation and input conversion timed apart. Not decided: the margin, the threads and
repetitions, each time limit.
**Reason:** GOAL.md F.
**Known before the change:** R9 of 2026-12-29 (`validation/results/benchmark/r9`), eveHap at
`fbb3ceb` beside Haplogrep 3.3.2 on one core: level on one sample; eveHap 4.8 times slower
on the VCF and 6.9 times on 2,534 FASTA records; eveHap's peak memory lower throughout. So
it is known that eveHap does not now meet a 10% margin on time against Haplogrep 3. No
other tool has been timed.
**Truth:** none
**Pass mark:** eveHap's median wall time and its peak memory are each within the margin of
every other tool's, per input kind (decision 1). The margin is 10%, GOAL.md's working
figure, which is not decided. The verdict compares classification alone; the whole route
from reads is reported beside it (decision 5).
**After a result:** yes
