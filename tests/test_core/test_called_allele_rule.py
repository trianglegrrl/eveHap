"""Where the scorer and back-off read an observation directly, it is the call (review BB).

``scorer.py`` (sample variants), ``backoff.py`` (damage-like support, extra bases),
``root_damage.py`` and ``hotspots.py`` read ``obs.major_allele`` of an observed position;
``tree_spellings`` reads ``AlleleProfile.called_allele``. They agree because they never
read a position without an observation, and at an observed one ``called_allele`` is its
major allele, whatever minor alleles it lists: a BAM site with one discordant read. An
ambiguity code in FASTA input is not an observation (review-cc: it was read as the
alphabetically first of its bases, a guess); it is a mixed site, uncalled. Pinned here
for profiles the adapters make.
"""

from __future__ import annotations

from pathlib import Path

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.test_adapters.test_bam_indels import _manual

REF = rcrs_sequence()


def _agree(profile: AlleleProfile) -> bool:
    return all(
        profile.called_allele(p, REF) == obs.major_allele == profile.get_allele(p)
        for p, obs in profile.observations.items()
    )


def test_an_ambiguity_code_is_not_called() -> None:
    sequence = REF[:72] + "R" + REF[73:16188] + "Y" + REF[16189:]
    reference = str(TREE_TYPES["rcrs"]["reference"])
    profile = FASTAAdapter(reference_path=reference)._profile("s", sequence)
    assert profile.heteroplasmic_sites[73].alleles == {"A": 0.5, "G": 0.5}
    assert profile.called_allele(73, REF) is None
    assert profile.called_allele(16189, REF) is None
    assert _agree(profile)


def test_a_bam_site_with_a_minor_allele_is_called_as_its_major(tmp_path: Path) -> None:
    other = REF[:149] + "T" + REF[150:300]
    reads = [(0, [(0, 300)], REF[:300])] * 19 + [(0, [(0, 300)], other)]
    profile = BAMAdapter().extract_profile(_manual(tmp_path / "s.bam", reads))
    assert set(profile.observations[150].alleles) == {"C", "T"}
    assert _agree(profile)
