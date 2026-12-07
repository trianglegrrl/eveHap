"""An HSD ambiguity token is not a call (review-cc item 4): ``188R`` could not be read,
so it was skipped (HSD_SKIPPED_POLYS) and, inside the range, the position was read as
the reference base, a guess. The owner's rule is that a position with no clear call is
unobserved; a two- or three-base code is kept as a mixed site (HETEROPLASMY), and N as
unobserved."""

from __future__ import annotations

import signal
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


# --- other tokens eveHap cannot read (review-ee A2) ---


@pytest.mark.parametrize(
    "token, position",
    [("73G!", 73), ("16129A!", 16129), ("(16519C)", 16519), ("188U", 188), ("2706G!!", 2706)],
)
def test_a_token_that_cannot_be_read_leaves_its_position_unobserved(
    tmp_path: Path, token: str, position: int
) -> None:
    """Skipped, it left the position in the range read as the reference base."""
    profile = _profile(tmp_path, ["263G", token])
    assert position not in profile.observations
    assert profile.called_allele(position, REF) is None
    assert position in profile.unobserved_positions
    assert SKIPPED_WARNING in profile.input_warnings
    assert profile.called_allele(position + 1, REF) == REF[position]
    assert profile.observations[263].major_allele == "G"


def test_a_token_naming_no_position_changes_no_position(tmp_path: Path) -> None:
    profile = _profile(tmp_path, ["263G", "xyz"])
    assert SKIPPED_WARNING in profile.input_warnings
    assert profile.unobserved_positions == set()


@pytest.mark.parametrize("tokens", [["188R", "188G"], ["188G", "188R"], ["188Y", "188G"]])
def test_a_code_and_a_base_at_one_position_are_a_mixed_site(
    tmp_path: Path, tokens: list[str]
) -> None:
    """``188R 188G`` read 188 as G and as a mixed site, unobserved, at once. A code says
    the site is mixed and the base is one reading of it or against it: no clear call, in
    either order. The site is reported, not scored."""
    profile = _profile(tmp_path, tokens)
    assert 188 not in profile.observations
    assert profile.called_allele(188, REF) is None
    assert 188 in profile.heteroplasmic_sites


@pytest.mark.parametrize("tokens", [["188N", "188G"], ["188G", "188N"]])
def test_a_base_and_an_n_at_one_position_are_the_base(tmp_path: Path, tokens: list[str]) -> None:
    """N says nothing; the base is the call, as a VCF's G record beside an N record is."""
    profile = _profile(tmp_path, tokens)
    assert profile.called_allele(188, REF) == "G"
    assert 188 not in profile.unobserved_positions


def test_a_junk_token_with_a_huge_span_is_clamped_before_it_is_walked(tmp_path: Path) -> None:
    """``1-99999999X`` took 1.3 s, as the span was built before positions past 16569 were
    dropped (review-ff); 20 digits would never end. Its positions are 1-16569, at once."""
    signal.signal(signal.SIGALRM, _too_slow)
    signal.alarm(10)  # unclamped, the span holds 10**20 positions
    try:
        profile = _profile(tmp_path, ["1-99999999999999999999X"])
    finally:
        signal.alarm(0)
    assert profile.unobserved_positions == set(range(1, 16570))


def _too_slow(*_: object) -> None:
    raise TimeoutError("the span was walked, not clamped")
