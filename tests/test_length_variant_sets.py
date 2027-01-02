"""Three published sets of alignments against what a FASTA is read as (TASKS.md A39;
``docs/design/fasta-alignment.md``, "Three acceptance sets").

The sets are in ``tests/length_variant_sets.py``. A sequence is built from the published
tokens, read by the FASTA reader, and its length-variant windows spelled
(``Classifier.read_length_variants``); what comes out is compared with the published
tokens. Every case that does not come out as published is named here with its reason,
and the test is that no other does, so a case that starts to pass or to fail is seen.
"""

import csv
import re

import pytest

from evehap.core.length_variants import WINDOWS
from tests.empop_notation_forms import is_plain, spelled
from tests.length_variant_reading import DATA, aligned, joined, read
from tests.length_variant_sets import BANDELT_TABLE_1, HUBER_JQ703076, HUBER_REALIGNMENTS

#: No branch of either bundled tree has 57A, so the model has no reason to take the A out
#: of the insertion: ``56.1A`` stays. EMPOP's rates, from its database, do
NO_57A = {"56.1A", "56.1A 57G"}
#: On the rsrs tree, also: ``310.1T`` is J2a1a1a's own mutation there, and a sample with it
#: is read in that tree's notation (forcing ``311T 315.1C`` loses J2a1a1a, KF162800.1);
#: and that tree has ``57.1T`` states that win over ``60.1T``
RSRS_OWN_STATES = {"56.1G 58C", "56.1C 57G", "310.1T 315.1C", "310.1T"}
HUBER_MISSES = {"rcrs": NO_57A, "rsrs": NO_57A | RSRS_OWN_STATES}
#: Bandelt's Table 1 writes this tract ``16183C 16189C 16191T 16193.1C``; SWGDAM's example
#: 10 (2024) writes the same shape ``16189C 16191d 16192T 16193.1C 16193.2C``, and the tree
#: has 16192T on 35 branches and 16191T on none. The later source and the tree are followed
BANDELT_MISSES = {"USA.AFR.000831"}
#: Haplogrep writes two T inserted in the T tract of 57-60 after 56; they are placed 3',
#: after 60, as Huber's 3.1 has it (``60.1T``)
RULES_MISSES = {"56.1TT 63d 64d"}


def _misses(cases: list[tuple[str, str]], tree: str) -> set[str]:
    """The names of the (name, published tokens) cases not read as published."""
    return {name for name, tokens in cases if read(tokens, tree) != joined(tokens)}


@pytest.mark.parametrize("tree", ["rcrs", "rsrs"])
def test_huber_s_realignments_are_read_as_realigned(tree: str) -> None:
    """With the mitotype below, 15 of 17 on rcrs and 11 on rsrs (the pass marks were 14
    and 10)."""
    cases = [(earlier, now) for earlier, now in HUBER_REALIGNMENTS]
    assert _misses(cases, tree) == HUBER_MISSES[tree]


@pytest.mark.parametrize(("earlier", "now"), HUBER_REALIGNMENTS)
def test_huber_s_two_notations_are_the_same_bases(earlier: str, now: str) -> None:
    assert spelled(earlier) == spelled(now)


@pytest.mark.parametrize("tree", ["rcrs", "rsrs"])
def test_huber_s_mitotype_in_50_to_70_is_read_as_printed(tree: str) -> None:
    assert read(HUBER_JQ703076, tree) == joined(HUBER_JQ703076)


@pytest.mark.parametrize("tree", ["rcrs", "rsrs"])
def test_bandelt_s_table_1_is_read_as_its_phylogenetic_column(tree: str) -> None:
    """29 of 30 (the pass mark was 27)."""
    assert _misses(list(BANDELT_TABLE_1), tree) == BANDELT_MISSES


def test_no_profile_of_bandelt_s_the_reader_has_right_is_broken() -> None:
    right = [
        (name, tokens) for name, tokens in BANDELT_TABLE_1 if aligned(tokens) == joined(tokens)
    ]
    assert _misses(right, "rcrs") == set()


def _rules() -> list[tuple[str, str]]:
    """Haplogrep's alignment rules (``rules.csv``: what an aligner writes, what PhyloTree
    writes) that start in a window, are plain tokens and keep the bases."""
    with open(DATA / "phylotree" / "rules.csv", newline="", encoding="utf-8") as handle:
        rows = [row[:2] for row in csv.reader(handle)][1:]
    kept = []
    for written, expected in rows:
        single = " ".join(single_tokens(written) + single_tokens(expected))
        if not is_plain(single) or not _same_bases(written, expected):
            continue
        first = int(re.match(r"\d+", written)[0])  # type: ignore[index]
        if any(window.first <= first <= window.last for window in WINDOWS):
            kept.append((written, expected))
    return kept


def single_tokens(tokens: str) -> list[str]:
    """``309.1CC`` as ``309.1C 309.2C``: the tokens ``spelled`` reads."""
    out = []
    for token in tokens.split():
        anchor, _, rest = token.partition(".")
        if rest and len(rest) > 2:
            start = int(rest[0])
            out += [f"{anchor}.{start + i}{base}" for i, base in enumerate(rest[1:])]
        else:
            out.append(token)
    return out


def _same_bases(written: str, expected: str) -> bool:
    return spelled(" ".join(single_tokens(written))) == spelled(" ".join(single_tokens(expected)))


def test_there_are_42_rules_to_check() -> None:
    assert len(_rules()) == 42


def test_haplogrep_s_rules_are_read_as_they_expect() -> None:
    """41 of 42 (the pass mark)."""
    misses = {
        written
        for written, expected in _rules()
        if read(" ".join(single_tokens(written))) != joined(" ".join(single_tokens(expected)))
    }
    assert misses == RULES_MISSES
