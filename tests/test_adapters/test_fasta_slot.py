"""A record with a base at 3107 starts from a dictionary that has a place for it (TASKS.md
R26): the reference has no observation there (its placeholder N), so the base was added
last and the whole dictionary rebuilt to put it in column order.

The order of a profile's observations is the reference reader's, which makes them column by
column; every reading here is held to it, content and order.
"""

from __future__ import annotations

from typing import Any

import pytest

from evehap.adapters import fasta_profile
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_engines import describe
from evehap.adapters.fasta_switch import ENGINE_ENV, FAST, REFERENCE
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA
from tests.fasta_records import SHARP_S, records

REF = rcrs_sequence()
L = len(REF)
#: The 0-based index of position 3107, where the rCRS has its placeholder N
AT = 3106


@pytest.fixture(autouse=True)
def _engine_not_set(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv(ENGINE_ENV, raising=False)


def _with(base: str, genome: str = REF) -> str:
    """The genome with ``base`` at 3107."""
    return genome[:AT] + base + genome[AT + 1 :]


def _read(record: str, engine: str = FAST, force: bool = False) -> AlleleProfile:
    adapter = FASTAAdapter(str(RCRS_FASTA), force_alignment=force)
    adapter.engine = engine
    return adapter._profile("s", record)


def _outcome(record: str, engine: str, force: bool) -> tuple[str, Any]:
    """The profile's description and its observations in their order, or the refusal."""
    try:
        profile = _read(record, engine, force)
    except Exception as error:  # noqa: BLE001 - a refusal is compared, of any type
        return "refusal", (type(error).__qualname__, str(error))
    return "profile", (describe(profile), list(profile.observations.items()))


def _rebuilds(monkeypatch: pytest.MonkeyPatch, record: str, force: bool = False) -> int:
    """How often a reading of ``record`` rebuilds its dictionary in column order."""
    calls = []
    real = fasta_profile._in_column_order

    def counting(*args: Any) -> Any:
        calls.append(args)
        return real(*args)

    with monkeypatch.context() as patch:
        patch.setattr(fasta_profile, "_in_column_order", counting)
        _read(record, FAST, force)
    return len(calls)


# --- the template --------------------------------------------------------------------------------


def test_the_rcrs_has_one_position_without_an_observation() -> None:
    """By hand: the rCRS has one N, its placeholder at 3107."""
    assert (REF.count("N"), fasta_profile._shared("fasta").slots) == (1, frozenset({3107}))


def test_the_template_has_every_position_in_order() -> None:
    assert list(fasta_profile._shared("fasta").slotted) == list(range(1, L + 1))


def test_the_template_s_only_empty_place_is_3107() -> None:
    slotted = fasta_profile._shared("fasta").slotted
    assert [position for position, obs in slotted.items() if obs is None] == [3107]


def test_the_template_holds_the_shared_observations() -> None:
    shared = fasta_profile._shared("fasta")
    assert all(shared.slotted[position] is obs for position, obs in shared.pairs)


@pytest.mark.parametrize("force", [False, True])
def test_a_genome_with_a_base_at_3107_is_not_rebuilt(
    monkeypatch: pytest.MonkeyPatch, force: bool
) -> None:
    assert _rebuilds(monkeypatch, _with("T"), force) == 0


def test_a_genome_with_a_base_at_3107_and_a_deletion_is_not_rebuilt(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = _with("T")
    assert _rebuilds(monkeypatch, record[:9000] + record[9001:]) == 0


def test_a_fragment_with_a_base_at_3107_is_still_rebuilt(monkeypatch: pytest.MonkeyPatch) -> None:
    """The template is the whole reference from position 1: a part is put in order as
    before."""
    assert _rebuilds(monkeypatch, _with("T")[2000:5000]) == 1


def test_a_rotated_genome_with_a_base_at_3107_is_still_rebuilt(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = _with("T")
    assert _rebuilds(monkeypatch, record[5000:] + record[:5000]) == 1


def test_a_base_at_3107_is_between_3106_and_3108() -> None:
    """By hand: the observations are in position order."""
    positions = list(_read(_with("T")).observations)
    assert positions[AT - 1 : AT + 2] == [3106, 3107, 3108]


def test_the_base_at_3107_is_the_record_s() -> None:
    assert _read(_with("T")).get_allele(3107) == "T"


def test_the_rcrs_itself_has_no_observation_at_3107() -> None:
    assert 3107 not in _read(REF).observations


def test_the_template_is_not_written_to() -> None:
    """One record's base at 3107 is not the next record's."""
    _read(_with("T"))
    _read(_with("G"), force=True)
    assert fasta_profile._shared("fasta").slotted[3107] is None


def test_a_record_after_one_with_a_base_at_3107_has_its_own() -> None:
    first, second, third = _read(_with("T")), _read(_with("G")), _read(REF)
    assert (first.get_allele(3107), second.get_allele(3107), 3107 in third.observations) == (
        "T",
        "G",
        False,
    )


def test_two_records_observations_are_two_dictionaries() -> None:
    first, second = _read(_with("T")), _read(_with("T"))
    del first.observations[5]
    assert 5 in second.observations


# --- every reading against the reference reader, content and order -------------------------------


def _aimed() -> dict[str, str]:
    found: dict[str, str] = {}
    for base in ("T", "a", "N", "n", "R", "-", "?", SHARP_S, "\u00e9"):
        w = _with(base)
        found.update(
            {
                f"{base!r} at 3107": w,
                f"{base!r}, a base inserted before 3107": w[:AT] + "C" + w[AT:],
                f"{base!r}, two bases inserted before 3106": w[: AT - 1] + "CC" + w[AT - 1 :],
                f"{base!r}, a base inserted after 3107": w[: AT + 1] + "T" + w[AT + 1 :],
                f"{base!r}, 3105 and 3106 deleted": w[: AT - 2] + w[AT:],
                f"{base!r}, 3108 to 3110 deleted": w[: AT + 1] + w[AT + 4 :],
                f"{base!r}, five deleted well before": w[:3090] + w[3095:],
                f"{base!r}, its neighbours N": w[: AT - 2] + "NN" + base + "NN" + w[AT + 3 :],
                f"{base!r}, a hundred N on each side": w[:3006]
                + "N" * 100
                + base
                + "N" * 100
                + w[3207:],
                f"{base!r}, its neighbours gaps": w[: AT - 2] + "--" + base + "--" + w[AT + 3 :],
                f"{base!r}, its neighbours codes": w[: AT - 1] + "R" + base + "Y" + w[AT + 2 :],
                f"{base!r}, the only character not N": "N" * AT + base + "N" * (L - AT - 1),
                f"{base!r}, rotated to 5001": w[5000:] + w[:5000],
                f"{base!r}, written from 3107": w[AT:] + w[:AT],
                f"{base!r}, written from 3108": w[AT + 1 :] + w[: AT + 1],
                f"{base!r}, written from 8285": w[8284:] + w[:8284],
                f"{base!r}, a fragment across the origin": w[16000:] + w[:576],
                f"{base!r}, a fragment round 3107": w[2900:3300],
                f"{base!r}, a fragment that ends at 3107": w[: AT + 1],
                f"{base!r}, a fragment that ends at 3106": w[:AT],
                f"{base!r}, a fragment that starts at 3107": w[AT:],
                f"{base!r}, a fragment that starts at 3108": w[AT + 1 :],
                f"{base!r}, without its first 200": w[200:],
                f"{base!r}, without its last base": w[:-1],
                f"{base!r}, lower case": w.lower(),
                f"{base!r}, four bases more": w + "ACGT",
            }
        )
    found["3107 left out"] = REF[:AT] + REF[AT + 1 :]
    found["T at 3107 and at 3111"] = _with("T")[:3110] + "T" + REF[3111:]
    return found


AIMED = _aimed()


@pytest.mark.parametrize("force", [False, True])
@pytest.mark.parametrize("name", sorted(AIMED))
def test_a_record_reads_as_by_the_reference_reader_in_the_same_order(
    name: str, force: bool
) -> None:
    assert _outcome(AIMED[name], FAST, force) == _outcome(AIMED[name], REFERENCE, force)


def _empty_places(record: str, force: bool) -> list[int]:
    try:
        profile = _read(record, FAST, force)
    except Exception:  # noqa: BLE001 - a refused record has no profile to look at
        return []
    return [position for position, obs in profile.observations.items() if obs is None]


@pytest.mark.parametrize("force", [False, True])
def test_no_aimed_record_s_profile_holds_an_empty_place(force: bool) -> None:
    assert {name: _empty_places(AIMED[name], force) for name in AIMED} == dict.fromkeys(AIMED, [])


def test_no_generated_record_s_profile_holds_an_empty_place() -> None:
    generated = records(1, slow=False)
    empty = {r.name: _empty_places(r.sequence, r.force) for r in generated}
    assert empty == {r.name: [] for r in generated}


def test_a_covered_position_is_one_with_an_observation() -> None:
    """N at 3107, the ordinary genome: nothing is there, in either set."""
    profile = _read(_with("N"), force=True)
    assert (3107 in profile.observations, 3107 in profile.covered_positions) == (False, False)
