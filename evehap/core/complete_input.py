"""Which input is complete: the input the back-off tests a branch on by count (TASKS.md
A42, owner decision of 2026-12-30).

On a complete sequence a site observed against a branch is a real state of the sample (a
private back mutation, a recurrent site), not a gap or a misread base, so the back-off
(``evehap.core.backoff``) reports a node whose branch has more sites for it than against,
where it asks three sites for beside one against on any other input
(``BranchEvidence.is_supported``, chosen on simulated sets: TASKS.md A1).

Why: on the 2,534 complete sequences of 1000 Genomes phase 3, eveHap 2.0.0rc1 was less
specific than Haplogrep 3 for 173 (``rcrs`` tree), every one a back-off from Haplogrep 3's
node, which was eveHap's best-scoring node, and in none did the sample lack every site of
that node's branch: 91 had one site against and fewer than three for, 56 two or more
against, 26 were below a contradicted ancestor (TASKS.md A30, which still applies). On the
80,000-sample truth simulation the count test moved 25 of 12,926 complete samples (23 from
an ancestor to the exact node, 1 to a nearer ancestor, 1 from no call to exact) and made no
call worse (``validation/results/a42/``).
"""

from evehap.core.profile import READS_FORMAT, AlleleProfile
from evehap.core.profile_facts import ProfileFacts, mean_depth_of

#: Share of the 16,569 positions a sample must show to count as complete: the profile's
#: ``coverage_fraction`` as scored. On the fast slice of the truth simulation (680 samples)
#: the complete cells show 0.9977 to 1.0 (FASTA and HSD 16,568 positions, 3107 never being
#: called; a 30x BAM a few fewer) and no other cell more than 0.88 (BAM at 2x; the array
#: cell 0.24 at most). The coding region alone is 0.93. A plain VCF states no coverage and
#: is taken as showing every position, as everywhere else (TASKS.md G3). Not derived from
#: real data.
MIN_COMPLETE_COVERAGE = 0.99
#: Mean read depth (the row's ``depth``: over the positions observed) from which BAM or
#: CRAM input counts as complete; input that is not reads is not asked its depth. Between
#: the simulation's nominal depths, so that no cell straddles it: the 20x and 30x cells are
#: at or above it, 10x and below are not. The classifier cannot see damage or a mixture, so
#: the 20x cells with either count as complete where their coverage does. Not derived from
#: real data.
MIN_COMPLETE_READ_DEPTH = 15.0


def is_complete(reads: bool, coverage: float, depth: float | None) -> bool:
    """Whether a sample is complete input, from what the classifier knows of it.

    Args:
        reads: Whether the input is reads (BAM or CRAM)
        coverage: ``AlleleProfile.coverage_fraction`` of the profile as scored
        depth: ``AlleleProfile.mean_depth``; only asked of reads

    Returns:
        True when at least MIN_COMPLETE_COVERAGE of the genome is shown and, for reads,
        the mean depth is at least MIN_COMPLETE_READ_DEPTH
    """
    if coverage < MIN_COMPLETE_COVERAGE:
        return False
    return not reads or (depth is not None and depth >= MIN_COMPLETE_READ_DEPTH)


def profile_is_complete(profile: AlleleProfile, facts: ProfileFacts | None = None) -> bool:
    """``is_complete`` of a profile as the classifier scores it. ``facts`` is
    ``profile_facts(profile)`` if the caller has it: the depth is then the one read there
    (TASKS.md R15). A profile that is not reads is not asked its depth, so its
    observations are not read for one.

    Raises:
        ValueError: If ``facts`` were read from another profile
    """
    reads = profile.source_format == READS_FORMAT
    depth = mean_depth_of(profile, facts) if reads else None
    return is_complete(reads, profile.coverage_fraction(), depth)
