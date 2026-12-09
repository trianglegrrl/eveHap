# I14: AADR double-stranded libraries, the back-offs diagnosed

TASKS.md I14 lists about six AADR double-stranded (ds) rows, all with enough reads, where the
call stops short of AADR's haplogroup and the row warns `HETEROPLASMY`. It also lists two
other-lineage calls at good depth. This report asks one question about each row: are the minor
alleles behind the miss ancient-DNA damage, or something else?

The method is in the last section. In short: eveHap at 1.1-work `99ac279` (the code is the same at
`735da09`) on the VM-kept AADR slices, the rCRS tree, and the back-off traced through
`evehap.core.backoff`. pysam tabulated each read at the deciding positions, against the library's own
damage profile. Everything below is an aggregate. No reads are given, and no genotypes beyond the
deciding positions.

## Summary

| Sample | AADR library | AADR | eveHap (1.1) | What decides it | Verdict | `--damage-filter` (ds) |
|---|---|---|---|---|---|---|
| I15556 | ds.half | H10d | H10a | 533G read in 11 of 13 reads; both minor A reads are G>A within 2 bases of the read's 3' end | **damage** | fixes it: H10d |
| X16 | ds.minus | J1c4 | J1c | J1c9 ties J1c4 on one read at 6887T: C>T within 2 bases of the 5' end | **damage** | fixes it: J1c4 |
| scy193 | ds.minus | U5a2a1 | U5a2a | Both U5a2a1 sites are mixed. 13827 has 3 minor reads of 19, all G>A, all 29+ bases from either end | **damage** (inside the reads, not at the ends) | no change |
| X05 | ds.minus | T2a1b1a1 | T2a1b1 | 12741T in 10 of 10 reads (no minor allele); the parent branch's only site, 9117, has no reads | **other**: coverage, the A25 rule | no change |
| I11542 | ds.half | J2b1a2a | J2b1a | No reads at 16311, 6216 or 6893 (every site below J2b1a) | **other**: coverage | no change |
| I2051 | ds.half | H6a1a | T2 | 0 of 31 reads carry an H6a1a-lineage state; 91 of 91 carry the T2 state | **label** (or sample provenance) | no change |
| JK2067 | ds.minus (half, minus) | K1a4a1b | H1+152 | 2 of 349 reads carry a K1a4a1b-lineage state; H1's 3010A in 15 of 15 reads, 152C in 7 of 8 | **label** (or sample provenance), with a trace of K reads at most | no change |

`HETEROPLASMY` decides none of the seven. In X05, I11542 and I2051 no deciding position carries a
minor allele. Where a minor allele does decide (I15556, X16, scy193), it is the damage change,
C>T or G>A in the read's own orientation. With the current code, X16's row no longer warns
`HETEROPLASMY`. I15556's deciding site is an `unresolved_mixed_sites` site (2 minor reads), not a
heteroplasmic one.

## Library damage profiles

Rates are C>T at the read's 5' end and G>A at its 3' end, in the read's orientation. "Bases 0, 1,
5, 10" count from that end; "inner" is 25 or more bases in. They were measured over every site
whose consensus is clear (3 or more reads, a 75% major base), the deciding sites left out. The
mixed-site columns count sites with 10 or more reads, 3 or more minor reads and a major share
below 0.9 (eveHap's `HETEROPLASMY` test). They split those sites by whether every minor read is a
damage-type change (C>T or G>A in read orientation, at any distance from the end).

| Sample | Reads | C>T 5' (0 / 1 / 5 / 10 / inner) | G>A 3' (0 / 1 / 5 / 10 / inner) | Share of mismatches that are C>T or G>A | Mixed sites, damage-type only / all |
|---|---|---|---|---|---|
| I15556 | 4,517 | 0.158 / 0.001 / 0.001 / 0.002 / 0.001 | 0.179 / 0.003 / 0.001 / 0.001 / 0.001 | 0.76 | 3 / 3 |
| X16 | 756 | 0.161 / 0.053 / 0.040 / 0.030 / 0.009 | 0.971 / 0.073 / 0.046 / 0.004 / 0.014 | 0.92 | 0 / 0 |
| scy193 | 2,981 | 0.183 / 0.135 / 0.075 / 0.030 / 0.012 | 0.184 / 0.122 / 0.065 / 0.028 / 0.010 | 0.92 | 66 / 71 |
| X05 | 1,926 | 0.121 / 0.081 / 0.041 / 0.022 / 0.014 | 0.989 / 0.053 / 0.038 / 0.028 / 0.013 | 0.93 | 16 / 16 |
| I11542 | 1,308 | 0.272 / 0.002 / 0.002 / 0.002 / 0.001 | 0.206 / 0.002 / 0.002 / 0.002 / 0.000 | 0.81 | 3 / 3 |
| I2051 | 1,577 | 0.136 / 0.002 / 0.005 / 0.001 / 0.001 | 0.081 / 0.002 / 0.001 / 0.001 / 0.001 | 0.43 | 0 / 0 |
| JK2067 | 4,677 | 0.041 / 0.001 / 0.001 / 0.001 / 0.001 | 0.037 / 0.008 / 0.001 / 0.001 / 0.000 | 0.34 | 0 / 1 |

The three ds.half libraries (I15556, I11542, I2051) show what half-UDG treatment leaves: damage
at the last base only, then about 0.1%. The ds.minus libraries scy193, X05 and X16 carry damage
deep into the read. scy193's C>T rate is 3% at base 10 and still 1.2% 25 or more bases in.
`evehap damage` calls all seven "ancient", and its library fit says double-stranded for every one
but JK2067 ("cannot tell"). X05 and X16 (Saag et al. 2019, the same project) also show G>A at the
very last 3' base in 97-99% of reads. That is a library or processing artefact, and the 3-base
read-end filter masks it.

## Per sample

### I15556 (ds.half): H10d called H10a. Verdict: damage

- **Deciding position: 533 (A>G, the only site of H10d's branch).** 13 reads: 11 G, 2 A, a major
  share of 0.846, under 0.9. The site is unobserved, and H10d loses to H10a, which 4216C (4 of 4
  reads) supports.
- **Minor allele:** both A reads are forward reads with the A within 2 bases of the 3' end. In
  read orientation that is G>A at the 3' end, the ds damage change. The library's G>A rate at
  the last base is 17.9%, and 0.1% inside the read. Under damage and error alone, P(2 or more
  such reads among 13) = 0.043. Damage explains the minor allele.
- **Contamination:** none seen. 0 of 5 damage-proof reads at the sample's differences from rCRS
  show rCRS's base. Too few to bound it tightly (95% CI 0-43%).
- **`--damage-filter` (ds):** masks both reads. 533G is then 11 of 11, and the call is H10d. So
  does the minority-only prototype at any window (below).

### X16 (ds.minus): J1c4 called J1c. Verdict: damage

- **Deciding positions:** J1c4 is the best node (12083G, 1 read, a transversion; 9632, 3
  reads, unresolved). It ties with J1c9, and the call backs off to their common ancestor, J1c.
  **J1c9 rests on 6887T, one forward read, C>T within 2 bases of its 5' end**: the ds damage
  change. The library's C>T rate at that base is 16%.
- The minor allele at 9632 (1 A read of 3) is also a damage-type change: C>T in read
  orientation, 4 bases from the 5' end. It does not decide the call.
- **Contamination:** 0 of 18 damage-proof reads show rCRS's base (95% CI 0-18%).
- **`--damage-filter` (ds):** masks the 6887 read and breaks the tie. The call is J1c4. This is
  one of the two exact calls the filter adds on ds in the README.

### scy193 (ds.minus): U5a2a1 called U5a2a. Verdict: damage, inside the reads

- **Deciding positions:** the scorer ties U5a2a and U5a2a1, and the call is their ancestor,
  U5a2a. U5a2a1's two branch sites are both unscored as mixed. At 13827 (A>G) there are 19 reads:
  16 G and 3 A (0.84). At 13928 (G>C) there are 16 reads: 13 C, 2 T and 1 G (0.81).
- **Minor alleles:** at 13827 all 3 A reads are forward reads with G>A in read orientation, each
  29 or more bases from either end. That is not the read-end pattern: under the library's damage
  and error rates at those distances, P(3 or more) = 0.007. At 13928 the 2 T reads are C>T in
  read orientation, one within 2 bases of the 5' end and one 10 or more in. The G read is a
  transversion.
- **But the library is full of such sites.** Of its 71 mixed sites, 66 (93%) have only
  damage-type minor reads. 92% of all its mismatches are C>T or G>A, and the C>T rate 25 or more
  bases into a read is 1.2%. A per-site p of 0.007 is what about one in 150 sites shows by chance,
  and 15,572 sites were read. So 13827 is a damage site from the library's long tail, not an end
  artefact. The minor alleles do not fit contamination either: 1 of 116 damage-proof reads at the
  sample's differences from rCRS shows rCRS's base (0.9%, 95% CI 0.15-4.7%; 0.09 expected from
  errors, p = 0.09). A contaminant at the 16% that 13827 would need would show there.
- **`--damage-filter` (ds):** no change (5,563 bases masked). The minor reads at 13827 lie outside
  the 3-base window. Only the prototype that drops damage-type minor reads at any distance
  resolves it: U5a2a1, exact.

### X05 (ds.minus): T2a1b1a1 called T2a1b1. Verdict: other (coverage, A25 rule)

- **Deciding positions:** T2a1b1a1 is the best node. Its one branch site, 12741T, is read
  in 10 of 10 reads, with no minor allele. Its parent T2a1b1a changes one site, 9117C, and **no
  read covers 9117**. The read-input rule of TASKS.md A25 (`MIN_SUPPORT_BELOW_UNOBSERVED = 2`)
  needs two strong states below an unobserved branch, and T2a1b1a1 has only one. The call backs
  off to T2a1b1, whose branch sites (2141C, 13966G) are read in 3 of 3 and 11 of 11.
- **Damage:** cannot explain this. 12741T is in all 10 reads, at both ends and in the middle,
  in both orientations (7 reverse), and 10 of 10 damaged reads is out of the question at these
  rates. The 16 `HETEROPLASMY` sites lie elsewhere, and all 16 have only damage-type minor reads.
- **Contamination:** 0 of 50 damage-proof reads show rCRS's base (95% CI 0-7.1%).
- **`--damage-filter`:** no change, nor any prototype. This is the A25 rule working as designed at
  a coverage gap (mean depth 7.3, with 9,372 positions under 10 reads).

### I11542 (ds.half): J2b1a2a called J2b1a. Verdict: other (coverage)

- **Deciding positions:** J2b1a ties with J2b1a+16311, J2b1a2 and J2b1a2a. Their sites, 16311,
  6216 and 6893, **have no reads**. J2b1a itself rests on 16278T (3 of 3 reads).
- **Damage:** none at any deciding position. The 3 `HETEROPLASMY` sites lie elsewhere, and all
  3 are damage-type only.
- **`--damage-filter`:** no change. Mean depth is 4.8x (`LOW_DEPTH`): a depth limit, not a
  method fault.

### I2051 (ds.half): H6a1a called T2. Verdict: label (or sample provenance)

- **Diagnostic positions:** the states on the path from H6a1a and T2's common ancestor down to
  each of them.
  - H6a1a's side: 7 sites, 6 read. 0 of 31 reads carry the H6a1a-lineage state (95% CI 0-11%).
  - T2's side: 17 sites, 13 read. 91 of 91 reads carry the T2 state (95% CI 96.0-100%).
  - No site shows both states. 0 of 50 damage-proof reads at the sample's differences from rCRS
    show rCRS's base (95% CI 0-7.1%).
- **Authenticity:** the reads are damaged at the ends (C>T 13.6% at the 5' base, 0.1% inside), as
  a half-UDG ancient library should be. The T2 reads are the ancient ones, not a modern
  contaminant over an H6a1a individual.
- **Verdict:** this slice is one T2 individual, and eveHap's call is what the reads say. AADR
  lists 479x mtDNA for I2051, but this ENA run gives 8x. AADR's H6a1a probably comes from other
  data (another library or capture) or is a label error. Either way, eveHap has nothing to fix.

### JK2067 (ds.minus; AADR lists half and minus): K1a4a1b called H1+152. Verdict: label (or sample provenance)

- **Diagnostic positions:**
  - K1a4a1b's side: 22 sites, 21 read. 2 of 349 reads carry the K-lineage state (0.57%, 95% CI
    0.16-2.1%). One is a T>C at 16224 (not damage-type); the other is C>T in read orientation,
    10 or more bases from the 5' end, at 12372.
  - H1+152's side: 3010A in 15 of 15 reads, 152C in 7 of 8.
  - No site meets the mixed test.
- **Authenticity:** damage is low but present (C>T 4.1% at the 5' base, 0.1% inside). With over
  99% of reads H1, the damaged reads must be mostly H1.
- **Verdict:** the slice is an H1 individual, with at most about 2% of K1a4a1b reads. A K1a4a1b
  individual contaminated by a modern H1 would need the H1 reads undamaged, and they are not.
  The read groups name a FASTQ file, not the individual (I15), and the run may not be the library
  AADR called. This is a label or provenance issue, not an eveHap bug. The any-distance prototype
  moves the call to H1+16189: still H1, still another lineage than AADR's.

## Other ds-or-unlabelled rows outside the I14 list (for completeness)

- **Falkenstein** (ds.minus, AADR U5a2c, eveHap U5b2): U5a sites 14793 and 16256 are read in 17
  and 30 reads, all in the non-U5a state. On U5a2c's lineage, 2 of 99 reads carry its states.
  A label issue, like I2051.
- **UKR171, UKR169, UKR006** (AADR lists no library type): `evehap damage` fits all three as
  **single-stranded**. Their 1,305, 599 and 692 `HETEROPLASMY` sites are 92-96% damage-type only.
  The any-distance prototype makes UKR171 and UKR169 exact (U5a1a2b, H1an1). UKR006 stays U5a1:
  its branch has 2 conflicts at good depth (1303A, 11296T), not damage.

## Does a fix help? A prototype on all 100 AADR slices

eveHap's code was not changed. Outside it, a script rewrote each slice and set base quality 0 on
every base that differs from its site's consensus by a damage-type change (read orientation: C>T
within N bases of the 5' end, or G>A within N of the 3' end). eveHap's Q20 then drops those
bases. Bases that agree with the consensus are never touched, so a true C>T variant carried by
most reads keeps its support. N = 3, 10 and any distance were run, and unchanged eveHap read the
result. The rows are scored against AADR on rCRS, with the README's groups.

Exact calls (out of n; the rows whose AADR haplogroup the tree holds):

| Group | n | Plain | `--damage-filter` ds | Minority-only, 3 bases | 10 bases | Any distance |
|---|---|---|---|---|---|---|
| ss | 26 | 22 | 22 | 22 | 22 | 22 |
| ds.half | 26 | 13 | 14 | 14 | 14 | 14 |
| ds.minus | 25 | 10 | 11 | 10 | 10 | 11 |
| other | 19 | 13 | 13 | 13 | 13 | 16 |
| ds + other | 70 | 36 | 38 | 37 | 37 | **41** |
| ds + other, no LOW_DEPTH/LOW_COVERAGE | 29 | 17 | 18 | 18 | 17 | **20** |

- **Any distance, 70 ds and other rows:** 6 exact calls gained (I15556, X16, scy193, UKR171,
  UKR169, and poz534 at low depth) and 1 lost (McNemar exact p = 0.125). The lost one is Tep001:
  AADR's K1a becomes K1a+195, more specific and not wrong (AADR is not truth). Less specific
  drops from 19 to 14, and other lineage from 4 to 3. No ss row changes.
- **`--damage-filter` ds:** +3 (I15556, X16, I11040) and 1 exact lost (I12980: D4j1b becomes
  D4j, low depth). That is net +2 exact.
- **Read-end-only versions (3 or 10 bases):** add one exact each. The I14 rows that damage decides
  are not all read-end effects. In non-UDG ds libraries, damage reaches 10-30 bases in.

Genome-wide, the mixed sites in the ds.minus slices are almost all damage. 2,684 of 2,791 sites
(96%) have only damage-type minor reads, and so do 2,770 of 2,996 in "other" (92%). In ds.half it
is 24 of 46 (52%), and in ss 90 of 193 (47%).

## Recommendation

1. **There is no bug in the mixed-site code.** It does what the README says: a site under 0.9 is
   not scored. In the two rows where read-end damage tipped a site or a tie (I15556, X16),
   `--damage-filter` already gives AADR's call. The README's AADR section should say that the
   filter's two ds gains are exactly these rows.

2. **A method improvement is worth making, gated on `--damage-filter`.** With the filter on,
   drop minority bases that are a damage-type change from the site's majority base. That means
   C>T in read orientation and G>A for double-stranded libraries, or C>T at either end for
   single-stranded. Drop them from the major-fraction and heteroplasmy counts, at any distance
   from the read end: the 3-base mask is too short for non-UDG libraries. Do not apply it
   without the filter: in modern data a 10-20% C/T minor allele can be real heteroplasmy. On the
   100 AADR slices this prototype gains 6 exact calls among the 70 ds and other rows. It turns
   one exact call more specific (Tep001, K1a+195), makes no call wrong or less specific, and
   changes no ss row. It complements, not replaces, the
   read-end mask, which also removes damaged majority bases at low depth.

3. **Method limits to document, not fix:**
   - X05: the A25 rule backs off below a branch with no reads. That is intended, and its cost
     shows on real data.
   - I11542: no reads at any site below the call.
   - I2051, JK2067 and Falkenstein: the reads are one lineage, not AADR's. The README's
     "other lineage" count for AADR is label or provenance disagreement, not contamination.
   - The UKR libraries AADR leaves untyped are single-stranded by `evehap damage`. Reading them
     as ds is why the README's "double-stranded and other" row contains them.

4. **The test that would prove the fix on the simulation's damage axis.** The current `d_dmg*`
   cells run 0.1-5x with damage confined to the last 10 bases (0.10 or 0.30 x 0.7^i). There, a
   minor allele rarely reaches 3 reads at 10 or more deep, so the mixed-site path is never
   exercised. Add:
   - `d_dmg30_{10,20}x_50` and `d_dmgtail_{10,20}x_50`. The tail profile is the non-UDG one seen
     here: 0.30 x 0.78^d plus a 1% C>T/G>A floor inside the read. Run each with and without
     `--damage-filter`.
   - `d_clean_{10,20}x_50` as the baseline.
   - A heteroplasmy guard cell: 20x with a true 15% minor haplotype from a sister node. This
     proves the change does not call through real mixtures.

   The fix passes if:
   - in the damaged cells with the filter on, less specific falls to within the clean cell's
     interval;
   - wrong stays at 0.00% (Wilson upper bound under 0.5% at n = 800);
   - clean, ss and FASTA, VCF and HSD cells are unchanged;
   - the guard cell's wrong rate does not rise.

   The existing `b1_ct_bam30` cell should also stay exact. A real-data check on the same 100 AADR
   slices should reproduce the 36 to 41 exact calls above.

## After the fix

The rule went into 1.1.0 (TASKS.md I14, b-damage): with `--damage-filter`, a site's damage-type
minority bases leave its counts at any distance from the read end. Two calls moved at hotspots
under it, as under the prototype: JK2067 from H1+152 to H1+16189 (still another lineage than
AADR's), and Tep001 from K1a to K1a+195 (more specific than AADR).

## Method

- **Code.** eveHap from `git archive 1.1-work` (`99ac279`) in a new venv on popmix-fast. The
  input was the kept AADR slices in `a-valid14/work/aadr/bams` and the labels in
  `work/aadr/expected.tsv`. Each sample was run through:
  - `evehap classify --output-format json --top-n 8`: plain, `--damage-filter`, and
    `--damage-filter --library-type single-stranded`;
  - `evehap damage --output-format json`.
- **Back-off trace.** A `Classifier` subclass kept the profile, scores and rooting that
  `_place` received. The walk was redone with `backoff.branch_evidence`,
  `_below_unobserved_branch` and the tie's common ancestor, for every node from the tied best
  nodes and AADR's label up to the call.
- **Reads.** pysam, with eveHap's thresholds (mapping and base quality 20; no secondary,
  supplementary, duplicate or QC-fail reads). Distances are measured in the read's orientation,
  soft clips counted, as `--damage-filter` counts them. The library profile has a 0.5 pseudocount.
  "P under damage" is the Poisson-binomial tail, giving each read the library's rate for that
  change at its distance from the end.
- **Contamination.** Reads at the sample's differences from rCRS that show rCRS's base. Only
  reads where that change cannot be damage were kept: neither C>T nor G>A in read orientation.
  The expected count is the library's own rate for the change.
- **Lineage fractions.** Read counts at the branch states between the expected and called
  haplogroups' common ancestor and each of them.
- **Intervals.** Wilson 95% intervals.
- **Prototype.** As described above: mask, then unchanged `evehap classify`.
- **Kept data.** Intermediate JSON (aggregates) stays on the VM in `~/evehap/i14/out` and
  `~/evehap/i14/mout`. No reads left the VM.

## Limitations

- **AADR's haplogroups are not truth.** "Exact" means agreement. The label verdicts (I2051,
  JK2067) say the reads are one lineage. They cannot say whether AADR's call, the ENA run or the
  sample record is wrong.
- **The counts are small.** Per-site counts are 3-19 reads. The p-values for single sites are
  indicative only. The scy193 verdict rests on the genome-wide composition of its mixed sites, not
  on 13827 alone.
- **The prototype is an approximation of the fix.** It decides the consensus from the same reads
  and masks only minority bases, so a true low-level C/T heteroplasmy would be hidden. That is
  why it should be gated on `--damage-filter`. Its gain on 70 rows (6 against 1) is suggestive,
  not significant (p = 0.125). The simulation cells above are the proof.
- **The contamination estimate uses rCRS's base as the contaminant's.** That fits a European H
  contaminant. It also uses only damage-proof reads, which leaves few reads in H samples (5 in
  I15556).
