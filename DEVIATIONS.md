# Where eveHap differs from Haplogrep 3

eveHap uses Haplogrep 3's trees, weights, hotspot list and Kulczynski score. Its call can still
differ from Haplogrep 3's on the same input. This file lists every place where it does so by
design. Each entry says what differs, why, and which tests pin it.

Agreement with Haplogrep 3 is concordance, not accuracy: where the two differ, either may be
wrong.

A disagreement found in validation is explained here or is a bug, recorded in `TASKS.md`. The
golden tests (`tests/test_golden_haplogrep3.py`, TASKS.md M4) classify 129 public 1000 Genomes
sequences on both trees. Every disagreement with Haplogrep 3 in that set is listed in
`tests/fixtures/golden/explained.tsv`, with the entry below that explains it. The test fails on
any disagreement not in that list. `tests/test_deviations.py` checks that every test cited here
exists. A test is cited as its file, then `::` and its name: together they are its pytest node
id.

The figures for the 1000 Genomes phase 3 FASTA (2,534 people) are from
`validation/results/1kg-phase3`, run at commit `331e8ff` (2.0.0rc2). On the rcrs tree, 2,451
calls agree exactly with Haplogrep 3; on the rsrs tree, 2,395. Before the count rule on complete
input (D1 and D4, TASKS.md A42) they were 2,318 and 2,295, the run at `20131fb` (2.0.0rc1).
Before a multi-base insertion or deletion counted once (D16) they were 2,357 and 2,323, the run
TASKS.md calls C3 (`b9cabb9`). Both earlier runs are in those files' git history.

## What is not a deviation

These are the same in both tools:

- The trees, and the weights of the `rcrs` and `rcrs17` trees (byte-identical files; see the
  validation README). The `rsrs` tree's weights differ in eight lines (D17).
- The Kulczynski score.
- Haplogrep's 13 hotspot polys (`315.1C`, `16519C` and others), which both tools leave out of
  every sample. eveHap adds the warning `HOTSPOT_VARIANT`.
- An `N` in a FASTA record: the position is unobserved in both. Haplogrep 3 takes `N` positions
  out of the sample's range (haplogrep-core 3.0.1, `FastaImporter.readCigar`; see D14 for the
  source).

## Calls

### D1. Back-off to the deepest supported ancestor

**What differs.** Haplogrep 3 reports the best-scoring haplogroup. eveHap reports it only if the
sample shows a defining site of its own branch and no contradicted one. One contradicted site is
tolerated when at least three of the branch's sites support it. On complete input (at least 99%
of the genome shown and, for BAM or CRAM, a mean read depth of at least 15x) the branch is
supported when more of its sites are for it than against, whatever their number (TASKS.md A42).
Otherwise eveHap walks up the tree to the first ancestor whose branch is supported. When several
nodes tie for the best score, the walk starts at their common ancestor; Haplogrep 3 reports one
of the tied nodes. The row carries `BACKED_OFF`, and the JSON names the node in
`backed_off_from`.

When that walk finds no supported node, eveHap tests the reference's own haplogroup (H2a2a1 on
the bundled trees: the scored node that expects no mutation) by the same rules, and reports it
if it passes and the row would list at most three private variants (`extra_mutations`) against
it, with `REFERENCE_HAPLOGROUP_FALLBACK` (TASKS.md A36). Its score is about 0.5 and its quality
`low`. A sample with more stays `NA`: rCRS carrying only an L0 haplogroup's HVS-I variants is not
the reference's haplogroup. Haplogrep 3 was not run on such a sample here.

**Why.** A best-scoring node whose own sites were not seen is a guess. It was wrong 21-30% of the
time on simulated data with 50-60% coverage (TASKS.md A1). The reference's haplogroup can explain
none of a sample's variants, so the score ranks it below any node that carries one of them: rCRS
with 2759C started its walk at L0a1a1, 80 mutations away, and got no call (TASKS.md A36).

One site against and three for were chosen on simulated sets with gaps, errors and low depth
(TASKS.md A1). On a complete sequence a site against a branch is the sample's own state, a
private back mutation or a recurrent site, and the same two values cost depth: all 173 rcrs rows
in which eveHap was less specific than Haplogrep 3 were back-offs from Haplogrep 3's node, which
eveHap also scored best, and in none did the sample lack every site of that node's branch
(TASKS.md A42).

**Effect.** In the committed files (`331e8ff`), `BACKED_OFF` is on all 37 rcrs rows where
eveHap is less specific than Haplogrep 3, and on 33 of the 58 rsrs ones. The other 25 are not
back-offs: eveHap's best-scoring node is the call, and the scores differ for reasons such as D5
and D6. Before A42, in the run at `20131fb`, the rows were 173 and 159, with `BACKED_OFF` on all
173 and on 134 (the other 25 are the same 25 samples): of them 136 rcrs rows now have Haplogrep
3's call, and on rsrs 100 have it and 1 is below it (64 and 82 less specific rows by the count
alone; 27 and 24 more by D4's change; `validation/results/a42/`).
The committed files keep only the warnings, not the node backed off from. That was read
once, from `backed_off_from` in the JSON of a rerun of eveHap at 59bfd1f on the VM (not
committed), whose calls equalled C3's for all 2,534 records on both trees: all of C3's 175 rcrs
disagreements in which eveHap is less specific were back-offs from Haplogrep 3's own call, and
131 of its 211 rsrs disagreements. 173 of those 175 rows are the same rows with the same calls
at `20131fb` (the other 2 now agree, D16); `backed_off_from` was not read again there, nor at
`331e8ff`.
Golden set, at `20131fb`: 18 rcrs rows (17 back-offs from Haplogrep 3's call, and HG00543), 10
rsrs rows and 12 rcrs17 rows (11 back-offs from Haplogrep 3's call, and HG00543).
Golden set now: 5 rcrs rows, 2 rsrs rows (HG02397, HG03354) and 2 rcrs17 rows, each a back-off
from Haplogrep 3's call; HG00543 is no longer one (its call is B5a2, eveHap's best-scoring node;
TASKS.md A42), and nor is HG00844 on rsrs, whose call, C7a, is eveHap's best-scoring node since
the RSRS tree's weights changed (D17).

**Pinned by.**

- `tests/test_truth/test_back_off.py`
  - `::test_a_backed_off_call_says_so`
- `tests/test_core/test_backoff.py`
  - `::test_a_branch_with_nothing_observed_is_not_supported`
  - `::test_one_conflict_is_tolerated_on_a_well_supported_branch`
  - `::test_placement_names_every_node_tied_for_the_best_score`
- `tests/test_golden_haplogrep3.py`
  - `::test_calls_agree_with_haplogrep3_or_are_explained`
- `tests/test_core/test_backoff_reference.py`
  - `::test_rcrs_with_private_variants_of_another_node_is_h2a2a1`
  - `::test_the_fallback_is_marked`
  - `::test_sparse_reads_showing_one_site_of_h2a2a1_stay_a_no_call`
- `tests/test_core/test_backoff_complete_input.py`
  - `::test_two_sites_for_a_branch_and_one_against_is_the_node`
  - `::test_one_site_for_a_branch_and_two_against_is_still_the_parent`
  - `::test_a_sequence_under_the_coverage_floor_keeps_the_standing_rule`

### D2. `NA` instead of a forced call

**What differs.** Haplogrep 3 always reports a haplogroup. eveHap reports `NA` in three cases:

- `TOO_FEW_SITES`: fewer than 20 informative tree positions were observed.
- `NO_SUPPORTED_NODE`: the back-off (D1) reached the root and the root is not confirmed (D3),
  and the sample does not pass as the reference's own haplogroup either (D1).
- `ROOT_TOO_DISTANT`: the sample differs from a confirmed root at more sites than any branch of
  either tree changes (33 per whole genome).

**Why.** With too little data, or a sequence that is not on the tree, a forced call looks more
certain than it is (TASKS.md A1, A26).

**Effect.** No 1000 Genomes FASTA call is `NA`.

**Pinned by.**

- `tests/test_core/test_classifier.py`
  - `::TestClassifier::test_classify_low_coverage`
- `tests/test_truth/test_root_not_confirmed.py`
  - `::test_json`
- `tests/test_truth/test_no_observations.py`
  - `::test_input_with_no_observation_gives_the_na_row`
- `tests/test_core/test_backoff_root.py`
  - `::test_a_sequence_further_from_the_root_than_any_branch_is_not_the_root`

### D3. The root is reported only when it is seen

**What differs.** eveHap reports the root (`mt-MRCA` on rcrs, `mtMRCA` on rsrs) only when each
branch just below it (L0 and L1'2'3'4'5'6) has two sites observed in the root's state and none in
its own. Only sites that the branch's descendants keep count. A root shown at only some of those
sites is at most "medium", with `ROOT_PARTLY_SHOWN`. Haplogrep 3 reports the root whenever it
scores best.

**Why.** A sample with too little evidence for any branch scores best at the root. Reporting the
root for such a sample would claim an ancestral sequence that was never seen (TASKS.md A26).

**Effect.** None on the 1000 Genomes FASTA.

**Pinned by.**

- `tests/test_core/test_backoff_root.py`
  - `::test_a_sample_showing_only_the_root_states_is_not_the_root`
  - `::test_the_root_with_both_child_branches_ancestral_is_the_root`
  - `::test_a_root_shown_at_only_some_kept_sites_is_not_high`

### D4. No call below a contradicted ancestor

**What differs.** eveHap refuses a node that sits below an ancestor branch with no strong support
and a conflict at a state that the tree changes on fewer than 10 branches. The call backs off above
that ancestor. Haplogrep 3 scores the node on the whole path and can report it.

**Why.** rCRS with 73G was called H3+73, although the sample contradicts H3's 6776C. One site that
is rare on the tree outweighs a recurrent one (TASKS.md A30). On the simulation, wrong calls fell
from 201 to 156, at a cost of 122 exact calls, none of them on complete data.

On complete input (D1) the rule applies only to a sample that is no nearer the node the back-off
starts from (the best-scoring node, or the common ancestor of those tied) than the reference:
it has no more variants than it has differences from that node's expected states (TASKS.md
A42). The reference's haplogroup expects nothing and scores at most 0.5, so without the rule the
rCRS with 5459T is D4a1g, from which it differs at 34 sites, and the rCRS with 5563A and 14106C
is L0a1b2. Away from the reference the rule cost depth: on the 2,534 complete 1000 Genomes
sequences it was the reason for 27 of the 64 rcrs rows and 24 of the 82 rsrs rows in which
eveHap was less specific than Haplogrep 3, and all 27 and 23 of the 24 now have the call of
their best-scoring node (`validation/results/a42/a30_rows.tsv`); they have 11 to 78 variants
and differ from that node at 1 to 13 sites. So a complete sample nearer a node than the
reference is a deviation of this kind only under the exception that follows.

One exception keeps the back-off for such a sample (TASKS.md A42, owner decision of
2026-12-31, coord ruling R-247, "fourth candidate"). The node is refused when both hold: no
site for it below the contradicted ancestor, on its own branch or one between the two, is at
a state the tree changes to on fewer than 10 branches; and the sites for it do not outnumber
the sites against over the stretch the rule would have backed off. It was made for two people,
on `rsrs` scored with Haplogrep's weights file. HGDP01386, from reads, shows H's sites and 182T
(H3am's one site, on 10 branches) and lacks 6776C (H3's one site, on 3): the exception made it
H, as Haplogrep 3 calls it, not H3am. The twenty-fourth `rsrs` row was HG04182, which has
16311C (on 138 branches) and lacks D4j's 11696A (on 6): the exception made it D4 again, where
Haplogrep 3 calls `D4j+16311T!` from the FASTA on `rsrs` and D4 on `rcrs`. Against the rule
without the exception, 3 of 18,347 real calls and 0 of 80,000 simulated ones differed, with
those weights (`validation/results/a42/cumulative/README.md`).

With the RSRS tree's own weights (D17) neither reaches the exception: 182T and 16311C no longer
weigh as rare changes, so D4 scores best for HG04182 and H for HGDP01386's pattern (H's sequence
with 182T; its reads have not been run again). The exception now changes none of the 2,534
phase 3 FASTA calls on `rcrs`, `rsrs` or `rcrs17`. It still acts on made sequences, each node
with its parent's branch put back: 8 of 5,432 on `rsrs`, 1 of 6,378 on `rcrs` and 2 of 5,433 on
`rcrs17` (the review of TASKS.md A44). One of the 8 is pinned on the tree's own weights:
H2a5b1's sequence without H2a5b's 8843C is H2a5, as Haplogrep 3 calls it, where H2a5b1 scores
best. The two people's patterns are pinned with Haplogrep's file given.

The owner chose on 2026-12-30 to drop the rule on complete input, and approved a guard for
samples beside the reference as a count: at most three private variants at the reference's
haplogroup. The count was built first and let the rCRS with four private variants through (with
5563A, 14106C and two variants no node has it was L0a1b2, pinned as no call). The comparison
replaces it, and she accepted it the same day (asked "Do you accept the comparison form of
the guard?", she answered "yes"; TASKS.md A42, coord ruling R-148). The quality labels of the
calls it moves are as built, with no cap and no new warning (her ruling R-145: "as built").

**Pinned by.**

- `tests/test_core/test_backoff_contradicted_ancestor.py`
  - `::test_rcrs_with_73g_is_not_below_h3`
  - `::test_a_node_below_a_contradicted_ancestor_backs_off_above_it`
- `tests/test_core/test_backoff_complete_input.py`
  - `::test_the_contradicted_ancestor_rule_stands_beside_the_reference`
  - `::test_reads_under_the_depth_floor_keep_the_contradicted_ancestor_rule`
  - `::test_a_sequence_under_the_coverage_floor_keeps_the_contradicted_ancestor_rule`
  - `::test_h_with_h3ams_site_and_without_h3s_is_h`
  - `::test_d4j_with_16311c_and_without_d4js_site_is_d4`
  - `::test_h_with_h3ams_site_is_h_with_haplogreps_rsrs_weights`
  - `::test_d4j_with_16311c_is_d4_with_haplogreps_rsrs_weights`
  - `::test_one_recurrent_site_below_a_contradicted_ancestor_is_not_the_node`
  - `::test_a_stable_site_on_a_branch_between_keeps_the_node`
  - `::test_two_recurrent_sites_below_a_contradicted_ancestor_are_the_node`

### D5. Back mutations are replayed to the state they leave

**What differs.** eveHap replays each node's path from the root, position by position: the latest
change wins. A back mutation (`X!`) written with the current letter undoes the change that set it
(`182T` then `182T!`). One written with another letter sets that letter (`182T` then `182C!`, the
RSRS tree's usual form). A later change at a position replaces an earlier one. Haplogrep 3 keeps
the polys as written. On the RSRS tree, `182C!` does not remove `182T` from its expected list.

**Why.** The tree's sequence at a node is what the sample is compared with. A poly that a later
branch reverses is not expected of the sample.

**Effect.** On the rsrs tree, Haplogrep 3's extended report lists `182T` as not found for 2,263 of
its 2,534 calls, and `15301A` for 1,245. Neither state is on the path once `182C!` and `15301G!`
are replayed. A node written with a back mutation that removes such a state then outscores its
parent: Haplogrep 3 calls `H3am` (`182T!!`) for H3 samples. We tested the cause by running Haplogrep
3.3.2 again on a copy of the rsrs tree with these back mutations rewritten in its same-letter
form, plus `X!!` and back mutations with nothing to reverse rewritten as forward changes
(`182T`). 63 of the 139 rsrs disagreements then agree with eveHap, and 13 agreements become
disagreements. Before the count rule on complete input (TASKS.md A42) they were 62 of 239, and
12. Against C3's calls, before D16, they were 68 of 211, and 6: for six samples
moved by D16 (HG01073, HG01323, HG01326, HG01369, NA18541, NA19732) eveHap's call was the
rewritten tree's and is now the bundled tree's. The script, the commands and Haplogrep 3's calls
are in `validation/results/1kg-phase3/rsrs-same-letter/`. Golden set: 38 rsrs rows, each one of
the 63 (`explained.tsv` notes it); HG02419 was a 39th and is now a row of D17.

**Pinned by.**

- `tests/test_core/test_polys.py`
  - `::test_back_mutation_with_the_current_letter_undoes_it`
  - `::test_back_mutation_with_another_letter_sets_it`
  - `::test_back_mutation_restores_the_earlier_state`
  - `::test_later_forward_mutation_overrides_earlier`
- `tests/test_same_letter_rerun.py`
  - `::test_the_rerun_agrees_on_63_of_the_139_disagreements`
  - `::test_every_golden_row_put_down_to_d5_agrees_on_the_rewritten_tree`
- `tests/test_golden_haplogrep3.py`
  - `::test_calls_agree_with_haplogrep3_or_are_explained`

### D6. The RSRS tree is scored on differences from rCRS

**What differs.** eveHap reads every sample against rCRS. For the RSRS tree, it writes each node's
replayed sequence (D5) as its differences from rCRS, and scores those. Haplogrep 3 scores on
differences from the RSRS. A node state equal to rCRS weighs nothing on either side of eveHap's
score. In Haplogrep 3, a node state equal to the RSRS weighs nothing instead.

**Why.** One reference for every input format and both trees (the adapters, the back-off and the
evidence counts all work in rCRS coordinates and states).

**Effect.** It moves near ties. Golden set: 4 rsrs rows, in all of which eveHap calls an
ancestor of Haplogrep 3's call and does not back off: its best-scoring node is the call.
Haplogrep 3 scores eveHap's call within 0.003 of its own, and calls it on the rcrs tree. This
attribution comes from Haplogrep 3's extended report. No rerun was made to confirm it, as there
was for D5. Two more rows were put down to this entry until the RSRS tree's weights changed
(D17): HG03640, which now agrees with Haplogrep 3, and HG01515, now a row of D17.

**Pinned by.**

- `tests/test_core/test_polys.py`
  - `::test_states_equal_to_the_reference_are_not_expected`
  - `::test_untouched_root_differences_are_expected`
  - `::test_reverting_to_a_root_state_that_differs_from_the_reference_is_expected`
- `tests/test_golden_haplogrep3.py`
  - `::test_calls_agree_with_haplogrep3_or_are_explained`

### D7. Tree polys with no definite state are not expected

**What differs.** An insertion of unspecified length (`5899.XC`), an IUPAC code (`16172Y`) and a
bare position (`8289`) in the tree are parsed, counted and never scored. Haplogrep 3 counts them
as expected and not found. That lowers the score of every node below them.

**Why.** No sample can show them as written, so they can only count against a node.

In a mitoLeaf tree an ambiguity code of two or three bases, or a lower-case base, is not such
a poly: mitoLEAF's notation defines it as either of the states it contains, and eveHap scores
it so (TASKS.md A43, `docs/design/motif-ambiguity.md`). The bundled XML trees' 15 codes are
left as above.

**Effect.** Golden set: 1 rcrs row and 1 rcrs17 row (NA19011). Haplogrep 3 calls `M7a+16324`
because it counts `M7a1`'s `5899.XC` as not found (on rcrs, 0.9283 against 0.9296). eveHap calls
`M7a1`. Build 17's `M7a1` lists the same `5899.XC`.

**Pinned by.**

- `tests/test_core/test_polys.py`
  - `::test_unscored_polys_are_not_expected`
- `tests/test_truth/test_unevaluated_depth.py`
  - `::test_vcf_parent_of_unscored_child_is_called_itself`
- `tests/test_golden_haplogrep3.py`
  - `::test_calls_agree_with_haplogrep3_or_are_explained`

### D8. Indels are compared at one placement

**What differs.** eveHap moves every deletion and insertion, in the tree and in the sample, to its
3'-most placement against rCRS before scoring (a deletion only across positions the sample shows
as reference). It aligns FASTA records with its own aligner. Haplogrep 3 aligns FASTA with its
own method and applies its alignment rules (`rules.csv`).

**Why.** One event written at two placements, such as the 9-bp deletion at 8271-8280 or 8281-8289,
otherwise counts as two different polys (TASKS.md A13).

**Effect.** No golden-set disagreement is attributed to it.

**Pinned by.**

- `tests/test_core/test_indels.py`
  - `::test_nine_base_deletion_written_at_the_first_copy_moves_to_8281`
- `tests/test_truth/test_indel_placement.py`
  - `::test_fasta_aligner_spelling_is_read_as_the_tree_event`

## Reporting

### D9. Scores and quality labels: back-offs and hotspot-only support are never "high"

**What differs.** Haplogrep 3 reports a numeric quality. eveHap reports a score and a label
("high", "medium", "low"). Two kinds of call are at most "medium":

- A backed-off call (D1).
- A call whose own branch is supported only at hotspot states (states the tree changes on 20 or
  more branches, such as 16311C, 16189C, or H1's 3010A on the rcrs tree).

A backed-off call's score is its own branch's share of supporting sites, at most the best node's
score. Below 50% coverage every score is scaled down, and the row warns `LOW_COVERAGE`: by 0.7
from 25% to 50%, by 0.5 from 10% to 25%, by 0.3 below 10% (`COVERAGE_FACTORS` in
`evehap/core/reported.py`; the score in `classify --help`). That factor is eveHap's own, not
taken from Haplogrep 3. None of this changes a call, only how certain it reads.

**Why.** One wrong base at a hotspot moves a call to a twig that scores near 1. On the simulation,
the cap took "high" wrong calls from 20 to 10 (TASKS.md A17, G9).

**Pinned by.**

- `tests/test_core/test_reported_hotspot_support.py`
  - `::test_a_call_resting_on_a_hotspot_state_is_not_high`
- `tests/test_core/test_reported.py`
  - `::test_coverage_adjustment_is_unchanged`
- `tests/test_truth/test_back_off.py`
  - `::test_a_backed_off_call_is_no_more_certain_than_the_best_scoring_node`

## Input

### D10. VCF: records whose FILTER is not PASS are skipped

**What differs.** eveHap skips a VCF record whose FILTER is not `PASS` (or `.`), and treats its
position as unobserved, unless `--include-filtered` is given. Haplogrep 3 read the 1000 Genomes VCF,
in which every record has FILTER `fa`, and called it.

**Why.** A filtered call is one its caller did not trust.

**Pinned by.**

- `tests/test_adapters/test_vcf_calls.py`
  - `::test_filtered_record_is_skipped_counted_and_unobserved`
  - `::test_include_filtered_reads_filtered_records`

### D11. VCF: a GT 0 record is a reference call (A23, A33)

**What differs.** eveHap reads a record with GT 0 as the sample having the reference at that
position, not as absent data. A GT 0 record and a GT 1 record for the same ALT conflict: the
position is unobserved. Since A33, a GT 0 record conflicts only with a record that calls exactly
its ALT. In the 1000 Genomes VCF, overlapping records each change 16189, so a GT 0 record at one
of them no longer refuses the base that another calls.

**Why.** A GT 0 and a GT 1 record at one position used to give the ALT (A23). Read base by base,
the GT 0 rule then left 16189 unobserved for 189 people, whose VCF and FASTA calls differed. After
A33, they differ for 7, and those 7 differences are in the data.

**Pinned by.**

- `tests/test_adapters/test_vcf_calls.py`
  - `::test_reference_and_alt_records_at_one_position_conflict`
  - `::test_reference_call_at_an_overlapping_mnp_does_not_refuse_one_of_its_bases`

### D12. Reads: mixed sites and thin evidence

Haplogrep 3 does not read BAM or CRAM, so these rules have no Haplogrep counterpart on the same
input. They are listed because they change the call from what the consensus sequence would give.

**What differs.**

- A site where the commonest base has less than 90% of the reads (`--min-major-fraction`) is not
  called and not scored. It is reported as heteroplasmy (`HETEROPLASMY`, `mixed_sites`) only when
  at least 10 reads deep with at least 3 reads of the minor allele
  (`evehap/core/mixed_sites.py`); a shallower or thinner one is counted in
  `unresolved_mixed_sites` instead.
- A haplogroup whose parent's own sites were all unobserved needs two observed sites of its own.

**Why.** At low depth, one wrong base on one read would otherwise place the sample.

**Pinned by.**

- `tests/test_adapters/test_bam_consensus.py`
  - `::test_mixed_site_below_the_fraction_is_reported_not_scored`
- `tests/test_mixed_sites.py`
  - `::test_a_deep_mixture_with_enough_minor_reads_is_heteroplasmy`
  - `::test_a_shallow_or_thin_mixture_is_unresolved_not_heteroplasmy`
- `tests/test_core/test_backoff_unobserved_parent.py`
  - `::test_one_state_below_an_unobserved_parent_branch_does_not_place_a_bam_sample`

### D13. Ancient DNA damage filtering

**What differs.** With `--damage-filter` (BAM/CRAM only), eveHap:

- Ignores a base within 3 of a read end that may be damage. As the bases are stored in the BAM:
  in a double-stranded library, a T near the alignment's left end or an A near its right end,
  on either strand; in a single-stranded library, a T near either end of a forward read and an
  A near either end of a reverse read (a T at either end in the read's own orientation).
- Does not let a C>T or G>A change seen on fewer than two reads, within 20 bases of a read end,
  support a branch alone.
- Since 1.1.0, at any distance from the read end, drops a site's minority bases that are a
  damage-type change from its majority base: C>T or G>A in the read's orientation for a
  double-stranded library, C>T only for a single-stranded one. They no longer pull the site under
  90% (D12).

The minority rule cannot tell damage from a real minor allele. A true C>T or G>A heteroplasmy, a
mixture of two people or contamination is dropped too, whatever its share short of a tie (11
reads of C and 9 of T call C), and no longer shows as a mixed site or `HETEROPLASMY`. There is
no cap on the share dropped: the owner decided on 2026-12-09 to add none until users ask for one
(TASKS.md I14, Decisions).

Without the flag nothing is filtered. Haplogrep 3 has no damage filter.

**Why.** Deamination makes C>T and G>A changes near read ends. Without the filter, they place
ancient samples on wrong twigs, or leave damaged C and G sites unscored in libraries without UDG
treatment (TASKS.md A7, A25, I14).

**Pinned by.**

- `tests/test_truth/test_damage_filter_flag.py`
  - `::test_filter_removes_damage_from_a_damaged_bam`
- `tests/test_core/test_library_type.py`
  - `::TestSingleStrandedFilter::test_forward_read`
  - `::TestSingleStrandedFilter::test_reverse_read`
  - `::TestSingleStrandedFilter::test_double_stranded_ignores_the_strand`
- `tests/test_core/test_backoff_damage.py`
  - `::test_one_read_with_the_c_to_t_near_a_read_end_does_not_place_the_sample`
- `tests/test_adapters/test_bam_damage_minority.py`
  - `::test_double_stranded_drops_a_damage_type_minority_on_either_strand`
  - `::test_single_stranded_drops_only_c_to_t_in_the_reads_orientation`
  - `::test_without_the_filter_a_damage_type_minority_stays_a_mixed_site`
  - `::test_a_minority_just_short_of_a_tie_is_dropped_too`
  - `::test_a_tie_drops_nothing`

### D14. Mixed and ambiguous sites in VCF, FASTA and HSD input

**What differs.** eveHap never reads a mixed site as the reference: it calls the allele that has
at least 90% of the evidence, or leaves the site unscored. Haplogrep 3 reads some mixed sites as
the reference.

- VCF. eveHap reads allele depths (`AD`) first: the commonest allele is called when it has at
  least 90% of the reads, and a site under that is left unscored as a mixed site. Without `AD`,
  the header may name a caller whose FORMAT `AF` meaning is known (mutserve, Mutect2, mity); `AF`
  from any other caller is not read. A genotype of two or more base alleles with neither (`0/1`,
  `1/2`) is a mixed site too: unscored, counted in `mixed_sites` and warned `HETEROPLASMY`
  (owner, 2026-12-09). A genotype with a missing allele (`./1`) or a non-base allele (`*`,
  `<NON_REF>`) is unobserved, and not reported.
  `AD` overrides `GT`: `1/1` with depths `990,10` is a reference call. Haplogrep 3 reads no `AD`.
  It turns only a homozygous ALT genotype into a variant, and a heterozygous one only when it has
  FORMAT `AF` and the first `AF` value is at least `--hetLevel` (0.9), whatever the caller. Any
  other genotype adds nothing, and with the whole genome as the range the position is read as
  the reference.
- FASTA. A two- or three-base ambiguity code (`R`, `Y` and the others) is a mixed site,
  unobserved (`AMBIGUOUS_BASE`). Haplogrep 3 writes it as a variant with that letter (`16172Y`)
  and keeps the position in the range. How Haplogrep 3 then scores such a variant was not
  checked.
- HSD. An ambiguity token (`188R`), or a code and a base listed at one position, is a mixed site,
  unobserved; an `N` token is unobserved. How Haplogrep 3 reads such tokens was not checked.

Haplogrep 3's behaviour is read from its source, not tested: Haplogrep 3.3.2 uses haplogrep-core
3.0.1 (its `pom.xml`), and the code is `src/importer/VcfImporter.java` (`load`),
`src/util/ExportUtils.java` (`vcfTohsd`) and `src/importer/FastaImporter.java` (`readCigar`) at
genepi/haplogrep-core commit `4e03d6c` ("Prepare release v3.0.1").

**Why.** A site with two alleles is not evidence for either. Reading it as the reference
contradicts a sample whose majority allele is the ALT (TASKS.md A4, G4).

**Effect.** None in the golden set, whose records hold only A, C, G and T.

**Pinned by.**

- `tests/test_adapters/test_vcf_calls.py`
  - `::test_mixed_genotype_without_depths_is_a_mixed_site`
  - `::test_a_genotype_with_an_unknown_allele_is_unobserved`
  - `::test_sixty_forty_site_is_heteroplasmic_and_unobserved`
  - `::test_ad_overrides_gt`
  - `::test_format_af_of_a_known_caller_is_used_when_ad_is_absent`
  - `::test_format_af_of_an_unknown_caller_leaves_a_mixed_genotype_a_mixed_site`
- `tests/test_adapters/test_fasta_ambiguity.py`
  - `::test_an_ambiguity_code_is_a_mixed_site_not_a_call`
- `tests/test_adapters/test_hsd_ambiguity.py`
  - `::test_an_ambiguity_token_is_a_mixed_site_not_a_call`
  - `::test_a_code_and_a_base_at_one_position_are_a_mixed_site`
  - `::test_an_n_token_is_unobserved`

### D15. VCF: a position a gVCF or a callable-regions BED does not observe is unobserved

**What differs.** In a gVCF, eveHap reads a position as observed only when a reference block
(ALT `<NON_REF>`, `<*>` or none, with INFO `END`, and a reference genotype whose `GQ` and least
depth, where given, are not 0) or a record covers it (a reference call on a record needs the same
evidence); with `--callable-bed`, only the BED's positions are observed. Every other position is
unobserved: not scored, and not read as the reference. A plain
VCF without a BED is read as before, every unlisted position as the reference. Haplogrep 3 reads a
VCF with the whole genome as the range (D14's source), so an unlisted position is the reference
whatever the file says about it. How Haplogrep 3 reads a gVCF's blocks was not checked.

**Why.** A gVCF says which positions were seen; a gap between its blocks, or a block with no
reads, is a position not sequenced, and reading it as the reference could support a wrong call
(TASKS.md A3, H1).

**Effect.** None in the golden set (FASTA) or the 1000 Genomes VCF, which is not a gVCF.

**Pinned by.**

- `tests/test_adapters/test_vcf_gvcf.py`
  - `::test_a_position_in_no_block_and_no_record_is_unobserved`
  - `::test_a_block_without_evidence_for_the_reference_observes_nothing`
  - `::test_a_plain_vcf_still_reads_an_unlisted_position_as_the_reference`
- `tests/test_adapters/test_callable_bed.py`
  - `::test_a_position_outside_the_bed_is_unobserved`
  - `::test_a_call_outside_the_bed_is_not_scored`
- `tests/test_vcf_coverage_calls.py`
  - `::test_a_state_in_no_block_is_not_missing`
  - `::test_a_state_outside_the_bed_is_not_missing`

### D16. An insertion or deletion of several bases counts once

**What differs.** The trees state a deletion as one deleted position for each base (`8281d` to
`8289d`), and Haplogrep 3's weights files give each of those positions its own weight (5.0 each
for the 9-bp deletion, 45 in all, where the rarest substitution weighs 10). eveHap counts the
positions of one run of deleted positions, and the insertions at one anchor, as one event: they
share one weight (the mean of the bases' weights) in the score, and are one site for or against
a branch in the back-off. Part of a deletion earns that share of the weight; in the back-off an
event counts for a branch when at least one of its bases is seen for it and at most one against.
That Haplogrep 3 counts each base is read from its weights files and its calls (its `rcrs` calls
and scores for NA18541, HG01369 and NA19732 are those eveHap gave when it counted each base),
not from its source.

**Why.** A deletion is one mutational event. Counted by base, a sample read without the 9-bp
deletion missed nine sites of a node that has it and showed nine for a node that reverses it, which
outweighed the coding mutation that places it (TASKS.md A34: ten GenBank records called B4b1a2g
on the mitoLeaf tree, and one called A2h for A2af1b).

**Effect.** On the 1000 Genomes phase 3 FASTA, 43 `rcrs` calls and 40 `rsrs` calls moved, each to
a lineage with a multi-base deletion where the record has the reference bases. The phase 3 VCF
calls those deletions for most carriers and gives the moved samples an explicit reference genotype
there. The 30x reads of all 42 samples moved on the VCF show the deletion in essentially every
read spanning it, so that reference genotype is wrong for each and the deeper call is the sample's
lineage. Haplogrep 3 has the old call for 41 of the 43 and the new one for 2; on `rsrs` the old
for 24, the new for 6 and neither for 10 (`validation/results/a34/`). In the golden set four
records moved on each tree: HG01323 (L3e1e to L3e1e2), HG01369 (C to C1d1d), NA18541 (R+16189 to
B4i1) and NA19732 (C to C1c). On `rcrs` and `rcrs17` the last three now differ from Haplogrep 3
(three rows each in `explained.tsv`) and HG01323 now agrees; on `rsrs` all four now agree.

**Pinned by.**

- `tests/test_core/test_indel_events.py`
  - `::test_a_missing_9bp_deletion_weighs_as_one_event`
  - `::test_a_coding_mutation_outweighs_the_reversal_of_a_9bp_deletion`
  - `::test_the_reversal_of_a_9bp_deletion_is_one_supporting_state`
  - `::test_a_deletion_with_one_base_undeleted_still_supports`
- `tests/test_core/test_indel_events_bundled.py`
  - `::test_every_node_with_a_multi_base_indel_scores_one_from_its_own_states`
- `tests/test_golden_haplogrep3.py`
  - `::test_calls_agree_with_haplogrep3_or_are_explained`

### D17. On the RSRS tree, eight states are weighed by the branches that reach them

**What differs.** Haplogrep 3 scores the RSRS tree with its `weights.txt`, which eveHap bundles
unchanged as `weights-rsrs.txt`. eveHap scores it with `weights-rsrs-branch-counts.txt`, the same
file with eight lines replaced (103A, 182T, 195C, 10398G, 13650T, 16189C, 16278T, 16311C; from
8.1 to 10.0 each, to between 1.6 and 7.6). BAM or CRAM reads whose mean depth is below 5x are
still scored with Haplogrep's file, and their row carries `LOW_DEPTH_WEIGHTS`. On the `rcrs`
and `rcrs17` trees the weights are Haplogrep's for every input.

**Why.** Haplogrep's file weighs a poly by how often the tree writes it. The RSRS tree reaches
these states mostly through back mutations written another way: `16311C` is written twice and
reached on 138 branches, 136 of them written `16311T!`, and weighed 8.8. eveHap scores
differences from rCRS (D6), where `16311C` is a site of the sample, so one of the tree's most
recurrent states counted as one of its rarest: a sample that lacks H1's only site and has
16311C was called `H1+16311T!`. Each of the eight now weighs what the file's own rule gives for
the branches on which the tree reaches it (`docs/design/rsrs-weights.md`, TASKS.md A44; the
owner's ruling of 2027-01-01). Reads below 5x keep Haplogrep's file because on the 40,000-sample
truth simulation of the tree the new weights moved 17 read calls, all at a nominal 0.1x to 2x,
and wrong calls there went from 73 to 75, while on complete input they took 10 wrong VCF calls
to exact and made none worse.

**Effect.** On the 1000 Genomes phase 3 sequences (2,534 people, FASTA, HSD and VCF alike) 20
`rsrs` calls move, listed in `validation/results/a44/`: 14 leave Haplogrep 3's `rsrs` call and 3
reach it, so exact agreement with it goes from 2,394 to 2,383; none leaves Haplogrep 3's call
on its `rcrs` tree, whose weights follow the counts, and 11 reach it. By hand, 16 of the 20 new
calls are better supported by the sample's own variants, 3 lose a level to the parent of two
rival nodes (L3d2b to L3d2) and 1 is a toss-up. Of read sets, 2 of 828 HGDP and 3 of 500 NYGC
calls move and 0 of 100 AADR, 27 of which are below 5x; on the 40,000-sample truth simulation
12 VCF calls move, all to the exact node, and no other (`validation/results/a44/README.md`, on
the VM, 2027-01-02). In the golden set two `rsrs` calls move: HG03640
now agrees with Haplogrep 3 (M45), and HG02419 moves from a descendant of Haplogrep 3's call to
its sister `L2a1+143A +16309A!`. Three rows of `explained.tsv` name this entry: HG02419, and
HG01515 and HG00844, whose calls (H, an ancestor of Haplogrep 3's `H1+16189!`, and C7a, an
ancestor of its C7a2) are now eveHap's best-scoring nodes where they were back-offs.

**Pinned by.**

- `tests/test_core/test_rsrs_branch_weights.py`
  - `::test_only_the_eight_lines_differ_from_haplogreps`
  - `::test_the_tree_reaches_the_state_on_that_many_branches`
  - `::test_a_complete_sequence_gets_the_hand_checked_call`
  - `::test_reads_below_the_floor_keep_the_call_they_had`
- `tests/test_golden_haplogrep3.py`
  - `::test_calls_agree_with_haplogrep3_or_are_explained`
