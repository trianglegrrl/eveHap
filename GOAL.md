# eveHap 2.0.0: the goal

Status: draft 2, 2026-12-28, not committed. The owner's decisions of that day are recorded
below; the rest is a draft, and no analysis is fixed until it has an entry in the method log.
Read `AGENTS.md` first; its rules hold here.

## The goal

Set by the owner on 2026-12-28: bring eveHap to 2.0.0, and outperform every other mtDNA
haplogroup tool on three measures: speed, memory use (lower) and accuracy. The finer mitoLeaf
tree is expected to help. The claim has to rest on a legitimate comparison.

The verification framework goes in first (the shared `harnesskit`, specified with the yallHap
session and not yet built), then the comparison, then the work the comparison shows is needed.

## Where eveHap stands (the release at commit `19d2ad5`, December 2026)

- It is compared with one tool, Haplogrep 3.3.2, and that is concordance, not accuracy: Haplogrep
  was run on eveHap's own trees and weights, and eveHap's scorer implements Haplogrep's formula
  (`docs/accuracy.md`, `DEVIATIONS.md`).
- The truth simulation (`tests/truth/`) reads the same tree files and reference as eveHap and
  shares three conventions with it (back mutations, the RSRS root, name normalisation). It does
  not cover the Build 17 rCRS tree or mitoLeaf.
- eveHap reads the mitoLeaf tree as an optional download pinned at one commit; the default tree
  is PhyloTree Build 17 on rCRS.
- There is no measurement of any other tool's speed or memory.

## The rules

1. Fix the method before looking at results. Each analysis below gets its tools, data, commands,
   measures and pass mark in the method log, and a lock, before its first scored run. A change
   after that is a new log entry that says what was already known.
2. Do not tune eveHap on the benchmark. If a run exposes a bug: fix it, list every call that
   moved, release, and rerun every analysis on that version.
3. Run every tool as its authors recommend, on a tree and an input they support, and record the
   exact command, version and file checksums.
4. List every tool, including those not run and why. The claim is about all of them.
5. Report what is found. Where another tool wins, say so as plainly as the reverse; the response
   is work on eveHap, never a change to the benchmark.
6. Do not score across trees by comparing names. Place each call on a stated shared tree and
   report the relation; count the calls that cannot be placed. Report detail reached and errors
   separately: a deeper call is not a more accurate one.
7. Accuracy needs truth that no tool's tree defines. Agreement with another tool is concordance.
   For each source of truth, write what it shares with each tool and what it cannot show.
8. Feasibility runs (does a tool install, what does it read, how long does it take) are allowed
   before the method is fixed. They score no accuracy and are marked as pilots.
9. Stop and ask the owner for: a licence or terms question, data that is not public, cost beyond
   the agreed budget, and every outward step.

## The analyses (draft; the pass marks follow the owner's decision 1)

**A. Head to head on the same people.** Every runnable tool on 1000 Genomes phase 3 (2,534) and
HGDP, from the input kinds each supports (reads, VCF, FASTA, array). Pairwise relations between
tools, on each tool's default tree and on PhyloTree 17 where the tool allows it. This shows
where tools differ, not who is right.

**B. Mother and child.** The 1000 Genomes 30x set has 602 trios. A mother and child called on
different lineages prove an error; agreement does not prove both right, and a tool that always
answers at the root never conflicts. So report conflicts together with detail reached. Second
run: thin the child's reads to stated depths and score against the mother's full-depth call.
Pass mark: eveHap's conflict rate is not significantly higher than the best tool's (paired
test, interval stated), at detail no lower.

**C. Tree or algorithm.** eveHap on PhyloTree 17 and on mitoLeaf; Haplogrep 3 on both (the
mitoLeaf authors publish a Haplogrep 3 tree). The same algorithm on two trees isolates what the
finer tree adds: detail gained, and whether conflicts in B rise with it. Each tool reads its
own adaptation of a tree: the Haplogrep 3 mitoLeaf file has the same 6,409 nodes as eveHap's
but turns about 440 ambiguous variants into definite bases, which eveHap leaves unscored (a
first look on 2026-12-28, to be redone with a tested reader). Such differences are counted and
stated beside the result. Haplogrep 3 on Mitotree runs here too, and eveHap on Mitotree once
it can read it (decision 3). This analysis also decides eveHap's default tree (decision 2).

**D. Low depth and ancient reads.** Public high-depth samples down-sampled to stated depths, and
at least 30 published ancient genomes with real damage, across library treatments (AADR v66.p1
or later; no withdrawn genome), since the work is headed for a preprint (decision 7). Truth is
the same person at full depth where every tool agrees; the rest are reported apart.

**E. Simulation from a tree held apart.** Samples drawn by code that shares nothing with any
tool under test, from a tree none of them classifies on, or with the shared items listed.

**F. Speed and memory.** One Linux x86_64 machine, every tool on the same inputs: wall time, CPU
time and peak memory of the whole process tree, start-up apart from per-sample cost, setup and
input conversion apart from classification, threads stated, repeated runs. The margin is
judged on one core (owner, 2026-12-30: "one core"); each tool's all-core figures are reported
beside it. From reads, a tool that cannot read them is run by the route its authors
recommend, and two figures are reported: classification alone, and the whole route (decision
5). Pass mark: eveHap's median wall time
and peak memory are each the lowest or within a margin of the lowest, per input kind. The
margin is fixed in the method log before any run; 10% is the working figure.

## Tools (from a web survey on 2026-12-28; versions and terms to be checked at the source)

- Runnable classifiers: Haplogrep 3, Haplogrep 2, HaploCart (vgan), HaploGrouper, Phy-Mer,
  mixemt, HiMC, MToolBox, Haplocheck.
- Use Haplogrep underneath, so not separate classifiers: mtDNA-Server 2, Mitopore, MitoGEx,
  MitoSuite, MitoMaster, MitoH3.
- Web only, so no fair timing: EMPOP (EMMA, SAM2), mthap, Haplotracker, MitoTool, HaploFind.
- Small new projects (pyhaplogrep, HaploGrouperRS, a YFull-tree script): each is checked against
  the inclusion bar (decision 6) and listed either way.
- Trees: PhyloTree 17; mitoLeaf (6,409 haplogroups against 5,435, per its paper); Mitotree
  (53,588 per its preprint; licence CC BY-NC-ND).
- The one independent multi-tool benchmark found (García-Olivares 2021, 11 tools, 36 donors)
  used the tools' own consensus as truth. None found covers HaploCart.

## What 2.0.0 means

Proposed: every analysis above has run under a locked method on the release candidate; the
README's comparison figures are generated from the result files; every call that moved since
the December 2026 release is listed; and on each pass mark eveHap either meets it or the owner
has seen the shortfall and decided.

## The owner's decisions (2026-12-28)

1. **Pass marks.** Best or tied with the best on each measure, within a stated margin: no
   significantly more mother-child conflicts at no less detail, and time and memory within a
   margin of the fastest and leanest tool. The margin is written in the method log first.
2. **Default tree.** Decided from the results, by a rule fixed before any run: mitoLeaf becomes
   the default only if it adds detail without more mother-child conflicts than PhyloTree 17.
   Until then PhyloTree 17 is eveHap's primary configuration.
3. **Mitotree is in scope.** The owner will write to its authors and get approval before
   release; its licence is CC BY-NC-ND. Nothing built from it is published, committed to a
   public branch or released until the owner says the approval has come.
   _Rulings of 2027-01-02:_
   - R-340, the tag does not wait for the reply. Asked "Can 2.0.0 be tagged without the
     Mitotree authors' reply?", the owner: "It can be tagged without the mitotree reply."
   - R-341, the work is non-commercial. Asked "Is the eveHap work non-commercial, as the
     Mitotree licence (CC BY-NC-ND 4.0) requires?", the owner: "it's non-commercial".
   - R-342, which supersedes R-16 (2026-12-29: "TASKS.md only, not user docs"). Asked "Do you
     want R-16 lifted, so eveHap's user docs may name Mitotree, link to its repository and
     cite it as the README asks?", the owner: "Yes."
   - Still in force: eveHap does not bundle, mirror or convert the tree (the licence allows
     no derivatives), and nothing built from it is published, committed or in a test. The
     archive's `tree.xml` is PhyloTree-style XML, the format eveHap reads: one trial on
     2026-12-29 loaded it in a scratch folder, since deleted, to see that it reads. No
     result on Mitotree is kept or published, and eveHap's calls on it have not been
     measured or compared with any tool's, so no document gives a result on it.
4. **Web-only tools** are left out, each with its reason. No sample is uploaded to a
   third-party site.
5. **Reads.** A tool that cannot read BAM or CRAM is run by the route its own authors
   recommend. Both figures are reported: classification alone, and the whole route from reads.
6. **Inclusion bar.** A tool is run if it runs locally, has a tagged release or a published
   paper, states a licence that allows use, and documents its usage for the input type. Any
   other is listed as excluded with the condition it failed.
7. **A preprint** is planned: at least 30 ancient genomes across library treatments, paired
   statistics with intervals, a results archive, every number in the text generated from the
   export.
8. **Compute.** The `popmix-fast` VM only, started for a heavy run and stopped when it ends; no
   resizing, other machines or new disks without asking; hours reported at each stop.

## Still open

- The margin for time and memory (10% is a working figure, not a decision).
- Whether eveHap's mitoLeaf file and the one published for Haplogrep 3 differ beyond the
  ambiguous variants: 688 back mutations against 630 and 227 insertions against 209 are
  unexplained.
- MitoMaster's method and terms are from a secondary source only; its site refused automated
  reading.
