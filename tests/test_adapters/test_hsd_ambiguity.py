"""An HSD ambiguity token is not a call (review-cc item 4): ``188R`` could not be read,
so it was skipped (HSD_SKIPPED_POLYS) and, inside the range, the position was read as
the reference base, a guess. The owner's rule is that a position with no clear call is
unobserved; a two- or three-base code is kept as a mixed site (HETEROPLASMY), and N as
unobserved."""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.fasta import IUPAC_CODES
from evehap.adapters.hsd import SKIPPED_WARNING, HSDAdapter
from evehap.core.polys import DELETED
from evehap.core.roots import rcrs_sequence

REF = rcrs_sequence()
#: D is left out: in HSD it marks a deletion
AMBIGUITY_CODES = sorted(c for c, bases in IUPAC_CODES.items() if len(bases) > 1 and c != "D")
SITE = 1000


def _profile(tmp_path: Path, tokens: list[str], coverage: str = "1-16569"):
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", coverage, "?", *tokens]) + "\n")
    return HSDAdapter().extract_profile(str(path))


@pytest.mark.parametrize("coverage", ["1-16569", "?"], ids=["range", "no-range"])
@pytest.mark.parametrize("code", [*AMBIGUITY_CODES, *(c.lower() for c in AMBIGUITY_CODES[:2])])
def test_an_ambiguity_token_is_a_mixed_site_not_a_call(
    tmp_path: Path, code: str, coverage: str
) -> None:
    profile = _profile(tmp_path, ["73G", f"{SITE}{code}"], coverage)
    assert SITE not in profile.observations
    assert profile.called_allele(SITE, REF) is None
    assert set(profile.heteroplasmic_sites[SITE].alleles) == set(IUPAC_CODES[code.upper()])
    assert SKIPPED_WARNING not in profile.input_warnings
    assert profile.observations[73].major_allele == "G"


def test_an_n_token_is_unobserved(tmp_path: Path) -> None:
    profile = _profile(tmp_path, ["73G", f"{SITE}N"])
    assert SITE not in profile.observations
    assert SITE in profile.unobserved_positions
    assert SITE not in profile.heteroplasmic_sites
    assert SKIPPED_WARNING not in profile.input_warnings


@pytest.mark.parametrize("mark", ["d", "D"])
def test_a_d_is_a_deletion_not_the_ambiguity_code_d(tmp_path: Path, mark: str) -> None:
    profile = _profile(tmp_path, [f"{SITE}{mark}"])
    assert profile.called_allele(SITE, REF) == DELETED
    assert SITE not in profile.heteroplasmic_sites
