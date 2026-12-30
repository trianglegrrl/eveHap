# Expected accuracy

Simulated samples have a known haplogroup, so they measure accuracy. Real samples have none, so
they measure agreement with another call. [DEVIATIONS.md](../DEVIATIONS.md) lists every place
where eveHap's call can differ from Haplogrep 3's by design.

## Simulation

These figures come from simulated inputs, not real samples. The simulation chose 400 nodes across
each tree, and built each sample from a node's haplotype. A cell is one condition, depth and read
length, and holds 800 samples, 400 per tree. The full table is
`tests/truth/simulation/results/table.txt`. `python -m tests.truth.simulation --workers 20` reruns
it in about 50 minutes on 20 workers. Each call is one of:

- **Exact**: the node itself.
- **Less specific**: an ancestor of the node. Right, but not as deep as the truth.
- **Wrong**: neither the node nor an ancestor.
- **NA**: no haplogroup called.

**BAM input by depth.** The reads are 150 and 50 bases long, and each depth mixes the seven
conditions of the next table: 11,200 samples per depth.

| Mean depth | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| 0.1x | 8.2% | 71.6% | 0.47% | 19.7% |
| 0.5x | 44.1% | 55.2% | 0.49% | 0.2% |
| 1x | 68.5% | 31.2% | 0.26% | 0.1% |
| 2x | 88.7% | 11.1% | 0.17% | 0.1% |
| 5x | 98.9% | 1.1% | 0.04% | 0.0% |

**BAM input by condition.** Each row mixes all five depths, 0.1x to 5x: 8,000 samples per row.

| Reads | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| No errors, no damage | 63.3% | 33.4% | 0.00% | 3.4% |
| 0.5% sequencing error | 62.7% | 33.3% | 0.26% | 3.7% |
| 2% sequencing error | 60.4% | 34.6% | 0.90% | 4.1% |
| Damage 10% at the first base, no filter | 63.3% | 32.8% | 0.31% | 3.6% |
| The same, with `--damage-filter` | 60.0% | 34.9% | 0.00% | 5.1% |
| Damage 30% at the first base, no filter | 62.3% | 33.8% | 0.51% | 3.4% |
| The same, with `--damage-filter` | 59.6% | 35.3% | 0.03% | 5.0% |

Damage falls by a factor of 0.7 for each base inward. If you suspect damage, use
`--damage-filter`: it gives up some exact calls for far fewer wrong ones.

**BAM input at 10x and 20x.** The reads are 50 bases long. Each row has 1,600 samples, 800 at
10x and 800 at 20x, except the mixtures, which have 800 at 20x.

| Reads | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| No errors, no damage, at 10x and 20x | 100.0% | 0.0% | 0.00% | 0.0% |
| Damage 30% at the first base, at 10x and 20x, no filter | 99.1% | 0.9% | 0.00% | 0.0% |
| The same, with `--damage-filter` | 99.9% | 0.1% | 0.00% | 0.0% |
| Long-tail damage, at 10x and 20x, no filter | 97.4% | 2.6% | 0.00% | 0.0% |
| The same, with `--damage-filter` | 100.0% | 0.0% | 0.00% | 0.0% |
| 15% of the reads from a sister haplogroup, at 20x, no filter | 50.9% | 48.9% | 0.00% | 0.2% |
| The same, with `--damage-filter` | 81.8% | 18.2% | 0.00% | 0.0% |

Long-tail damage is that of libraries without UDG treatment. It is 30% at the first base, falls
by a factor of 0.78 for each base inward, and is never under 1% inside the read. At these depths,
three damaged reads in twenty can put a C or G site under 90%. Without the filter, eveHap leaves
the site unscored and the call backs off. The filter leaves such minority bases out; see
[Ancient DNA damage filtering](method.md#ancient-dna-damage-filtering).

The mixtures are a guard: a true minor haplotype whose C/T or G/A differences the filter reads as
damage. With the filter, the call stays on the major haplotype and none is wrong. More are exact,
because the minority no longer leaves those sites unscored.

Details: a separate run of the same filter cells at commit `c945ea4`, before this rule, when the
filter was the read-end mask only, left 19 of the 1,600 long-tail samples less specific (1.2%),
and 380 of the 800 mixtures.

**Other inputs.** Each cell has 800 samples, and shows the whole genome unless the row says
otherwise.

| Input | Exact | Less specific | Wrong | NA |
|---|---|---|---|---|
| FASTA, VCF, HSD, or BAM at 30x, complete and exact | 100% | 0% | 0% | 0% |
| One to three sites changed (5,600 samples) | 98.9% | 0.9% | 0.18% | 0.0% |
| 50% of positions shown, at random | 71.6% | 28.4% | 0.00% | 0.0% |
| 10% of positions shown | 20.9% | 76.4% | 0.12% | 2.6% |
| 2% of positions shown | 2.6% | 43.2% | 0.12% | 54.0% |
| Coding region only | 84.2% | 15.8% | 0.00% | 0.0% |
| Consumer array positions only | 74.5% | 25.5% | 0.00% | 0.0% |
| HVS-I and HVS-II | 51.9% | 47.9% | 0.00% | 0.2% |
| HVS-I only | 31.0% | 68.6% | 0.00% | 0.4% |

What the tables show:

- At 1x, about two calls in three are exact (68.5%), and about one in 400 is wrong (29 of
  11,200). Most of the rest are an ancestor of the right haplogroup, marked `BACKED_OFF`.
- At 2x, 88.7% are exact and 0.17% wrong. 3x was not simulated; expect a figure between the 2x
  and 5x rows, 88.7% and 98.9% exact.
- At 0.1x most calls are an ancestor or `NA`. Do not use a 0.1x call for anything finer than a
  major clade.
- With half the positions shown, 71.6% of calls are exact and none is wrong. With a tenth, 20.9%
  are exact and 76.4% an ancestor. With 2%, more than half are `NA`.
- Below 50% coverage, eveHap also scales the score down, and the row warns `LOW_COVERAGE`.
- Data that covers only the control region, HVS-I and HVS-II, or only the positions of a consumer
  array gives an exact call for 31% to 75% of samples.
- Less data gives more ancestor calls, not more wrong ones. An ancestor call's `quality` is at
  most `medium`.
- With 10% or more of the genome shown and no changed sites, wrong calls are 0.12% or fewer,
  about 1 in 800. With one to three sites changed, they are 0.18%.

The simulations assume that the tree is right, that the sample sits on a node of the tree, and
that errors are independent. Real samples have private variants, contamination, heteroplasmy
and alignment errors, and will do worse. The figures are those of the run at commit `364d33e`,
after per-event indel counting (TASKS.md A34), recorded in
`tests/truth/simulation/results/table.txt`.

## Real data

These figures measure agreement, not accuracy: no public data set gives true mtDNA
haplogroups. Each run compares eveHap's call with another call on the same sample, one of:

- Haplogrep 3.3.2's call, given eveHap's bundled trees and weights as byte-identical files;
- eveHap's own call from a finished sequence;
- the haplogroup the Allen Ancient DNA Resource (AADR) lists.

Where the two agree, both may be wrong; where they differ, either may be.

eveHap ran at commit `20131fb` on 2026-12-29 and 30, every row in one run, the release
candidate's proof (`validation/results/rc1/README.md`). Each data set's README in
`validation/results/` gives its sources, URLs, checksums and commands, and its JSON files hold
every sample's call. `validation/results/rerun.sh` reruns eveHap on all four data sets, from the
intermediate files each data set's `run.sh` makes. The run before it, at `b9cabb9`
(1.0.0.dev0) on 2026-12-08, is in these files' git history; between the two, the only calls
that moved are those of TASKS.md A34 on the 1000 Genomes FASTA and VCF. No call from reads
moved.

Each cell gives the count, the share of n, and its 95% Wilson interval. "Less specific" means
eveHap calls an ancestor of the other call, "more specific" a descendant, and "other lineage"
neither. For AADR, n leaves out the individuals whose AADR haplogroup the tree does not hold: 3
of 100 on rcrs, 7 on rsrs.

| Data set | eveHap input | Tree | Compared with | n | Exact | Less specific | More specific | Other lineage | No call | Results |
|---|---|---|---|---|---|---|---|---|---|---|
| 1000 Genomes phase 3 | FASTA | rcrs | Haplogrep 3, same FASTA | 2534 | 2318 (91.5%, 90.3–92.5) | 173 (6.8%, 5.9–7.9) | 42 (1.7%, 1.2–2.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0%, 0.0–0.2) | `1kg-phase3/fasta.rcrs.json` |
| 1000 Genomes phase 3 | VCF | rcrs | Haplogrep 3, same VCF | 2534 | 2311 (91.2%, 90.0–92.2) | 181 (7.1%, 6.2–8.2) | 41 (1.6%, 1.2–2.2) | 1 (0.0%, 0.0–0.2) | 0 (0.0%, 0.0–0.2) | `1kg-phase3/vcf.rcrs.json` |
| 1000 Genomes phase 3 | FASTA | rsrs | Haplogrep 3, same FASTA | 2534 | 2295 (90.6%, 89.4–91.6) | 159 (6.3%, 5.4–7.3) | 72 (2.8%, 2.3–3.6) | 8 (0.3%, 0.2–0.6) | 0 (0.0%, 0.0–0.2) | `1kg-phase3/fasta.rsrs.json` |
| 1000 Genomes 30x (NYGC) | BAM | rcrs | Haplogrep 3, phase 3 FASTA | 500 | 452 (90.4%, 87.5–92.7) | 32 (6.4%, 4.6–8.9) | 15 (3.0%, 1.8–4.9) | 1 (0.2%, 0.0–1.1) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rcrs.vs-haplogrep3-fasta.json` |
| 1000 Genomes 30x (NYGC) | BAM | rsrs | Haplogrep 3, phase 3 FASTA | 500 | 445 (89.0%, 86.0–91.5) | 35 (7.0%, 5.1–9.6) | 19 (3.8%, 2.4–5.9) | 1 (0.2%, 0.0–1.1) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rsrs.vs-haplogrep3-fasta.json` |
| 1000 Genomes 30x (NYGC) | BAM | rcrs | eveHap, phase 3 FASTA | 500 | 485 (97.0%, 95.1–98.2) | 1 (0.2%, 0.0–1.1) | 14 (2.8%, 1.7–4.6) | 0 (0.0%, 0.0–0.8) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rcrs.vs-evehap-fasta.json` |
| 1000 Genomes 30x (NYGC) | BAM | rsrs | eveHap, phase 3 FASTA | 500 | 483 (96.6%, 94.6–97.9) | 2 (0.4%, 0.1–1.4) | 15 (3.0%, 1.8–4.9) | 0 (0.0%, 0.0–0.8) | 0 (0.0%, 0.0–0.8) | `1kg-nygc/bam.rsrs.vs-evehap-fasta.json` |
| HGDP high coverage | BAM | rcrs | Haplogrep 3, VCF from the same reads | 828 | 761 (91.9%, 89.9–93.6) | 42 (5.1%, 3.8–6.8) | 23 (2.8%, 1.9–4.1) | 2 (0.2%, 0.1–0.9) | 0 (0.0%, 0.0–0.5) | `hgdp/bam.rcrs.vs-haplogrep3-vcf.json` |
| HGDP high coverage | BAM | rcrs | Haplogrep 3, consensus FASTA from the same reads | 828 | 761 (91.9%, 89.9–93.6) | 42 (5.1%, 3.8–6.8) | 23 (2.8%, 1.9–4.1) | 2 (0.2%, 0.1–0.9) | 0 (0.0%, 0.0–0.5) | `hgdp/bam.rcrs.vs-haplogrep3-fasta.json` |
| HGDP high coverage | BAM | rsrs | Haplogrep 3, consensus FASTA from the same reads | 828 | 740 (89.4%, 87.1–91.3) | 49 (5.9%, 4.5–7.7) | 37 (4.5%, 3.3–6.1) | 2 (0.2%, 0.1–0.9) | 0 (0.0%, 0.0–0.5) | `hgdp/bam.rsrs.vs-haplogrep3-fasta.json` |
| AADR, 100 ancient | BAM, all libraries | rcrs | AADR's listed haplogroup | 97 | 58 (59.8%, 49.8–69.0) | 22 (22.7%, 15.5–32.0) | 10 (10.3%, 5.7–17.9) | 4 (4.1%, 1.6–10.1) | 3 (3.1%, 1.1–8.7) | `aadr/bam.rcrs.json` |
| AADR, 100 ancient | BAM, all libraries | rsrs | AADR's listed haplogroup | 93 | 54 (58.1%, 47.9–67.6) | 22 (23.7%, 16.2–33.2) | 10 (10.8%, 5.9–18.7) | 4 (4.3%, 1.7–10.5) | 3 (3.2%, 1.1–9.1) | `aadr/bam.rsrs.json` |
| AADR, 100 ancient | BAM, double-stranded and other, `--damage-filter` | rcrs | AADR's listed haplogroup | 71 | 41 (57.7%, 46.2–68.5) | 15 (21.1%, 13.2–32.0) | 9 (12.7%, 6.8–22.4) | 3 (4.2%, 1.4–11.7) | 3 (4.2%, 1.4–11.7) | `aadr/bam.rcrs.damage-filter.ds.json` |
| AADR, 100 ancient | BAM, single-stranded, `--damage-filter` | rcrs | AADR's listed haplogroup | 26 | 22 (84.6%, 66.5–93.8) | 3 (11.5%, 4.0–29.0) | 1 (3.8%, 0.7–18.9) | 0 (0.0%, 0.0–12.9) | 0 (0.0%, 0.0–12.9) | `aadr/bam.rcrs.damage-filter.ss.json` |
| AADR, 100 ancient | BAM, double-stranded and other, `--damage-filter` | rsrs | AADR's listed haplogroup | 69 | 39 (56.5%, 44.8–67.6) | 15 (21.7%, 13.6–32.8) | 9 (13.0%, 7.0–23.0) | 3 (4.3%, 1.5–12.0) | 3 (4.3%, 1.5–12.0) | `aadr/bam.rsrs.damage-filter.ds.json` |
| AADR, 100 ancient | BAM, single-stranded, `--damage-filter` | rsrs | AADR's listed haplogroup | 24 | 20 (83.3%, 64.1–93.3) | 3 (12.5%, 4.3–31.0) | 1 (4.2%, 0.7–20.2) | 0 (0.0%, 0.0–13.8) | 0 (0.0%, 0.0–13.8) | `aadr/bam.rsrs.damage-filter.ss.json` |

What the runs show:

- Finished sequences (1000 Genomes phase 3, n=2534): eveHap and Haplogrep 3 agree on 91.5% of
  FASTA calls on rcrs (2,318 of 2,534; 95% interval 90.3 to 92.5). Where they differ, eveHap
  is less specific for 173 and more specific for 42, and every less specific rcrs row carries
  `BACKED_OFF`, `HOTSPOT_VARIANT` or both. Other lineages: 1 of 2534 on rcrs, 8 on rsrs.
  The figure was 93.0% (2,357 of 2,534) at commit `b9cabb9`, before eveHap counted an insertion
  or deletion of several bases once (TASKS.md A34). That change moved 43 calls on this set
  (`validation/results/a34/moved_calls.tsv`): 41 agreements became more specific calls and 2
  less specific calls became agreements, and the run at `20131fb` measures exactly that, 2,318.
  This is agreement with another tool, not accuracy: on the matching VCF 42 samples moved, and
  the 30x reads show the deletion in all 42 (`validation/results/a34/README.md`).
- VCF and FASTA of the same people: eveHap's calls from the VCF and from the FASTA differ for 6
  of 2534 people on rcrs (8 on rsrs), listed in `validation/results/1kg-phase3/vcf-vs-fasta.tsv`.
  6 of the 6 VCF calls on rcrs are less specific (`T2` for `T2b`, 3 people). Haplogrep 3's
  differ for 5.
- The VCF on the rsrs tree is left out because it is not a valid comparison. Given this
  rCRS-based VCF with the RSRS tree, Haplogrep 3 calls `mtMRCA` for 836 of 2534 people and
  agrees with its own FASTA call for 1454. That measures Haplogrep 3's input handling, not
  eveHap: eveHap's VCF and FASTA calls on rsrs agree for 2526. The scored file,
  `1kg-phase3/vcf.rsrs.json`, is kept as a record.
- 30x reads (NYGC, n=500): from reads, eveHap gives the call it gives from the finished
  sequence for 97.0% of people, and a less specific one for 1 of 500 (rcrs). 14 calls from reads
  are more specific; they were 22 before A34 moved 8 of the FASTA calls to the call the reads
  give. The curated FASTA has no insertions and writes deletions as gaps, so it may
  lack mutations the reads show. Against Haplogrep 3, the BAM calls disagree as the FASTA calls
  do.
- 30x reads, heteroplasmy (NYGC): 280 of 500 rows warn `HETEROPLASMY`. At chrM depths in the
  thousands, eveHap reports, and does not score, sites where one base has less than 90% of the
  reads.
- HGDP reads (n=828): 91.9% agree with Haplogrep 3 on rcrs, and 0.2% are another lineage.
  eveHap is more specific where it reads indels that the bcftools calls drop (`R0a+60.1T` for
  `R0a`). 458 of 828 rows warn `HETEROPLASMY`.
- Ancient DNA (AADR, 100 individuals): about 60% agree with AADR, with wide intervals. AADR's
  haplogroups are published or automatic calls, not truth. The next section has the details.

### Ancient DNA (AADR)

AADR names library types as follows: ss is single-stranded, ds double-stranded, and half and
minus mean partial or no UDG treatment. The runs group the individuals by the library types AADR
lists for them: individuals listed with an ss library, else with a ds.minus one, else ds.half,
else other. Other holds 22 individuals with no library type listed, or another type. The table's
"double-stranded and other" rows hold them with ds.half and ds.minus.

Some individuals have both kinds: 4 of the 26 ds.minus individuals also have half-UDG libraries,
and 3 of the 26 ss individuals also have ds.half ones.

On rcrs without the filter, exact calls are 22 of 26 ss, 13 of 26 ds.half and 10 of 25 ds.minus.
`validation/results/aadr/README.md` gives their intervals. The gap does not show that damage
spoils the calls: it follows how much mtDNA the reads hold, and UDG treatment.

- `LOW_DEPTH` or `LOW_COVERAGE` is on 5 of 26 ss rows, 16 of 26 ds.half and 15 of 26 ds.minus.
- Among the rows with neither warning, exact calls are 19 of 21 ss, 7 of 10 ds.half and 4 of 10
  ds.minus.
- Every ss individual has a UDG-treated library (AADR's `ss.USER`).
- The 3 no-calls are all ds.minus.
- 49 of the 100 warn `LOW_DEPTH`; some slices hold only a few kilobytes of mtDNA reads.
- Other lineages: 4 of 97 on rcrs, 4 of 93 on rsrs.

With `--damage-filter`, exact calls among the double-stranded and other rows go from 36 to 41 of
71 on rcrs (39 of 69 on rsrs), and ss is unchanged. On rcrs the filter makes I15556, X16, scy193,
I11040, UKR171, UKR169 and poz534 exact. Tep001 (AADR K1a) becomes K1a+195, more specific, and
I12980 (D4j1b, at low depth) becomes D4j. Every AADR row ran at `20131fb`; no AADR call differs
from the runs before it (`cf626c1` with the filter, after TASKS.md I14, and `b9cabb9` without).

What the filter cannot fix, from `docs/validation/i14-aadr-ds-diagnosis.md`:

- X05, AADR T2a1b1a1, is called T2a1b1. No read covers 9117, the only site of the branch above
  T2a1b1a1. A haplogroup whose parent's own sites are all unobserved needs two observed sites of
  its own, as [Scoring and back-off](method.md#scoring-and-back-off) says. T2a1b1a1 has one, 12741T,
  read in 10 of 10 reads. That is a coverage gap, not damage.
- I11542, J2b1a2a, is called J2b1a: no read covers any site below the call.
- I2051 (H6a1a, called T2), JK2067 (K1a4a1b, called H1+152) and Falkenstein (U5a2c, called U5b2):
  the reads are one lineage, and not AADR's. They disagree with AADR's label or with the record of
  which sample the reads are. Damaged reads show they are not a modern contaminant. So the "other
  lineage" count above measures those disagreements, not contamination.
- UKR171, UKR169 and UKR006 have no library type in AADR. So they are in the "double-stranded and
  other" rows, read with the double-stranded filter. `evehap damage` fits all three as
  single-stranded.
