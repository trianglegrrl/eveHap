"""A FASTA's length-variant windows on the bundled trees: the readings the guard keeps,
the ones it lets change, and who is read at all (TASKS.md A38, A39;
``docs/design/fasta-alignment.md``, "The guard").

SWGDAM's 36 examples (``tests/test_empop_notation_examples.py``) cannot tell a guard from
none: every one of them is a reading that changes. These are readings of real records that
must stand, each found when a version of the rule without its part of the guard changed
it, and the readings of Bandelt and Parson's rule 2 that must change. A sequence is built
from tokens (``spelled``), read by the FASTA reader and spelled on the tree.
"""

from pathlib import Path

import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_switch import FAST, REFERENCE
from evehap.adapters.hsd import HSDAdapter
from evehap.core.length_variants import MOST_INSERTED
from evehap.core.profile import AlleleProfile
from tests.empop_notation_forms import spelled
from tests.length_variant_reading import (
    DATA,
    aligned,
    classifier,
    joined,
    profile_of,
    read,
    tokens_of,
)

#: Readings of least differences that a cheaper series of length changes must not replace,
#: with the tree and the record each was seen on
KEPT = [
    pytest.param("rcrs", "456T 460C", id="NA18613: not 455.1T 460C 463d"),
    pytest.param("rcrs", "454C 455C 460C", id="HG01079: not 454d 455d 460C 463.1CC"),
    pytest.param("rcrs", "310C 316C", id="NA21113: not 310C 315.1C 316d"),
    pytest.param("rsrs", "309T", id="HG03237: not 309d 310.1T"),
    pytest.param("rsrs", "568T", id="NA19201: not 568d 569T 573.1C"),
    pytest.param("rcrs", "8277C 8279C 8280C", id="EF660935.1: not nine C and nine deleted"),
    pytest.param("rcrs", "16182C 16183T 16188T 16189C", id="CHN.ASN.000303: 16189C stays"),
    pytest.param("rsrs", "16182C 16183T 16188T 16189C", id="CHN.ASN.000303 on rsrs"),
]


@pytest.mark.parametrize(("tree", "tokens"), KEPT)
def test_a_reading_of_least_differences_stands(tree: str, tokens: str) -> None:
    assert read(tokens, tree) == joined(tokens)


@pytest.mark.parametrize(("tree", "tokens"), KEPT)
def test_the_reader_wrote_that_reading(tree: str, tokens: str) -> None:
    """Otherwise the test above holds for another reason than the guard."""
    assert aligned(tokens) == joined(tokens)


def test_six_c_t_six_c_is_a_shorter_and_a_longer_tract() -> None:
    """Bandelt and Parson 2008, rule 2: the T of 310 is fixed and length is scored at 309
    and 315. The reader writes the T moved, ``309T 310C``: as many steps."""
    assert (aligned("309d 315.1C"), read("309d 315.1C")) == (["309T", "310C"], ["309d", "315.1C"])


def test_the_tract_of_a39_is_two_hotspots() -> None:
    """TASKS.md A39: eight C, T, six C, which the reader writes ``309.1CT 310C``."""
    assert (aligned("309.1C 315.1C"), read("309.1C 315.1C")) == (
        ["309.1CT", "310C"],
        ["309.1C", "315.1C"],
    )


def test_an_insertion_longer_than_any_the_trees_have_is_left_whole() -> None:
    """The model made scattered pieces of a long insertion in 50-70; it is no length
    variant of the T tract, and stays as the reader wrote it."""
    bases = ("ACGGT" * MOST_INSERTED)[: MOST_INSERTED + 6]
    tokens = " ".join(f"62.{i}{base}" for i, base in enumerate(bases, start=1))
    assert read(tokens) == aligned(tokens)


def test_that_insertion_is_one_run_of_bases() -> None:
    bases = ("ACGGT" * MOST_INSERTED)[: MOST_INSERTED + 6]
    tokens = " ".join(f"62.{i}{base}" for i, base in enumerate(bases, start=1))
    assert [len(token.partition(".1")[2]) for token in aligned(tokens)] == [len(bases)]


# --- an unread base (TASKS.md A38)

#: JQ044839.1's tract: ``CCCCCCCNC`` for the rCRS's ``CCCCCTCCCC`` at 16184-16193
TRACT_WITH_N = spelled("16189C 16193d")[:16190] + "N" + spelled("16189C 16193d")[16191:]


def _tract_profile() -> AlleleProfile:
    return FASTAAdapter(reference_path=str(DATA / "reference" / "rCRS.fasta"))._profile(
        "sample", TRACT_WITH_N
    )


def test_the_sequence_built_has_the_tract_of_a38() -> None:
    assert TRACT_WITH_N[16183:16192] == "CCCCCCCNC"


def test_the_reader_writes_that_tract_as_a_deleted_16189() -> None:
    assert tokens_of(_tract_profile()) == ["16189d"]


def test_an_uninterrupted_tract_with_an_unread_base_carries_16189c() -> None:
    read_profile = classifier("rcrs").read_length_variants(_tract_profile())
    assert tokens_of(read_profile) == ["16189C"]


def test_nothing_is_claimed_where_the_unread_base_may_sit() -> None:
    """The deletion is at 16193 if the N is a C and at 16191 if it is a T (``16192T``)."""
    read_profile = classifier("rcrs").read_length_variants(_tract_profile())
    unread = [p for p in range(16184, 16194) if p not in read_profile.observations]
    assert unread == [16191, 16192, 16193]


def test_the_unread_positions_are_not_covered() -> None:
    read_profile = classifier("rcrs").read_length_variants(_tract_profile())
    assert {16191, 16192, 16193}.isdisjoint(read_profile.covered_positions)


# --- who is read


def test_the_profile_given_is_not_changed() -> None:
    profile = profile_of("310d")
    classifier("rcrs").read_length_variants(profile)
    assert tokens_of(profile) == ["310d"]


def test_a_profile_that_needs_nothing_is_handed_back() -> None:
    profile = profile_of("263G 315.1C 16189C")
    assert classifier("rcrs").read_length_variants(profile) is profile


def test_an_hsd_line_is_read_as_written(tmp_path: Path) -> None:
    """Re-aligning an HSD line is TASKS.md B25; until then its row carries
    ``HSD_UNALIGNED_INDEL`` where the tree writes the bases another way."""
    path = tmp_path / "line.hsd"
    path.write_text(
        "SampleID\tRange\tHaplogroup\tPolymorphisms\nsample\t1-16569\t?\t513d\t514d\n",
        encoding="utf-8",
    )
    profile = HSDAdapter().extract_profile(str(path))
    assert classifier("rcrs").read_length_variants(profile) is profile


def test_the_same_bases_from_a_fasta_are_spelled() -> None:
    assert read("513d 514d") == ["513A", "523d", "524d"]


@pytest.mark.parametrize("engine", [FAST, REFERENCE])
def test_both_fasta_readers_are_spelled(engine: str) -> None:
    """SWGDAM example 27 through each reader: the spelling is made of the profile, so the
    reference reader stays in step without a line of its own."""
    reader = FASTAAdapter(reference_path=str(DATA / "reference" / "rCRS.fasta"))
    reader.engine = engine
    profile = reader._profile("sample", spelled("310C 315d"))
    assert tokens_of(classifier("rcrs").read_length_variants(profile)) == ["310C", "315d"]
