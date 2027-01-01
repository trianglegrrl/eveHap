"""EMPOP and ISFG notation through the CLI (TASKS.md B23; evehap/skill/empop-notation.md).

Each form of the notation is written on an HSD line and run through ``evehap classify``;
the same variants are also given as a FASTA. What a form means comes from the published
rules, not from eveHap:

- ISFG: Parson et al. 2014, Forensic Sci Int Genet 13:134-142,
  doi:10.1016/j.fsigen.2014.07.010, section 3.2 and recommendation 8.
- EMPOP: the manual, https://empop-use.readthedocs.io/en/latest/using_empop/ (4.1.2, 4.1.3,
  4.1.6), and EMPOP's example file ``AUT273_spec.emp`` (https://empop.online/downloads).
- SWGDAM: Interpretation Guidelines for Mitochondrial DNA Analysis, 2024-09-09, section 4,
  and the nomenclature examples of its Supplemental Information (numbered as there).
- SAM: Röck et al. 2011, doi:10.1016/j.fsigen.2010.10.006 (the 3' placement examples).
- SAM 2: Huber, Parson and Dür 2018, Forensic Sci Int Genet 37:204-214,
  doi:10.1016/j.fsigen.2018.09.001, sections 2.1 and 3.1 (the accepted manuscript).
- Bandelt and Parson 2008, Int J Legal Med 122:11-21, doi:10.1007/s00414-006-0151-5: the
  three guidelines ISFG 3.2 takes over (p. 18).
- The haplogroup a motif belongs to comes from the tree, replayed by ``tests/truth``.

A form eveHap does not read as the rules mean is a strict ``xfail`` carrying the gap's number
in TASKS.md B23: its fix turns the test green and the strict mark then fails until removed.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.truth.haplotype import all_haplotypes, rcrs_sequence
from tests.truth.writers import hsd_tokens, write_fasta

WHOLE = "1-16569"
SKIPPED = "HSD_SKIPPED_POLYS"
NINE = " ".join(f"{p}d" for p in range(8281, 8290))


def motif(node: str, without: str = "") -> str:
    """The tree's motif of ``node`` as HSD tokens, less the tokens of ``without``."""
    left_out = set(without.split())
    tokens = hsd_tokens(all_haplotypes("rcrs")[node])
    return " ".join(token for token in tokens if token not in left_out)


#: The motifs the forms are added to: a haplogroup of the bundled tree, less the variant
#: under test where that variant is part of the motif
BASES = {
    "H": motif("H"),
    "F": motif("F", "249d"),
    "B4": motif("B4", NINE),
    "C1": motif("C1", "290d 291d"),
    "H3at": motif("H3at"),
    "I": motif("I", "573.1C"),
    "rCRS": "",
}


@dataclass(frozen=True)
class Same:
    """``written`` on ``base`` means what ``canonical`` means, by ``source``. ``gap`` is why
    eveHap does not read it so today (TASKS.md B23), or empty."""

    base: str
    written: str
    canonical: str
    source: str
    gap: str = ""


SAME = [
    # substitutions
    Same("H", "G3010A", "3010A", "EMPOP 4.1.3: 73G, A73G"),
    Same("H", "3010G", "", "the rCRS base as a suffix is the reference"),
    Same("H", "G3010", "", "ISFG 3.2: the rCRS variant is notated as prefix (T152)", "gap 4"),
    # deletions
    Same("F", "249DEL", "249d", "ISFG rec. 8; EMPOP example file"),
    Same("F", "249del", "249d", "ISFG rec. 8"),
    Same("F", "249Del", "249d", "EMPOP 4.1.3: 'del' is case insensitive"),
    Same("F", "249-", "249d", "ISFG rec. 8; EMPOP 4.1.3; SWGDAM 4.6", "gap 1"),
    Same("F", "A249-", "249d", "EMPOP 4.1.3", "gap 1"),
    Same("F", "249delA", "249d", "EMPOP 4.1.3", "gap 1"),
    Same("F", "A249del", "249d", "ISFG 3.2: A249DEL", "gap 1"),
    Same("H", "523DEL 524DEL", "523d 524d", "EMPOP example file"),
    Same("H", "523- 524-", "523d 524d", "SAM: 523- 524-", "gap 1"),
    Same("C1", "290DEL 291DEL", "290d 291d", "ISFG 3.2: A290DEL A291DEL"),
    Same("C1", "290- 291-", "290d 291d", "ISFG rec. 8", "gap 1"),
    Same("B4", " ".join(f"{p}DEL" for p in range(8281, 8290)), NINE, "SWGDAM example 36"),
    Same("B4", " ".join(f"{p}-" for p in range(8281, 8290)), NINE, "ISFG rec. 8", "gap 1"),
    Same("B4", "8281-8289d", NINE, "Haplogrep's range spelling"),
    Same("B4", "8281-8289del", NINE, "the range spelling with ISFG's del"),
    # deletions: 3' placement
    Same("F", "248d", "249d", "ISFG 3.2 rule 3: indels 3' in a repeat (AA at 248-249)"),
    Same("B4", "8272-8280d", NINE, "SWGDAM example 36: the 3' copy of the repeat"),
    Same("H", "515d 516d", "523d 524d", "SAM: 515-516 is written 523- 524-"),
    Same("C1", "289d 290d", "290d 291d", "ISFG 3.2 rule 3 (AAA at 289-291)"),
    # deletions: the phylogenetic alignment of the same sequence
    Same("F", "247d", "247A 249d", "ISFG Table 1; SWGDAM example 25"),
    Same("H", "513d 514d", "513A 523d 524d", "SWGDAM supplement, sample 2", "gap 7"),
    # insertions
    Same("H", "-315.1C", "315.1C", "ISFG 3.2: -315.1C; EMPOP 4.1.3", "gap 2"),
    Same("H", "315+C", "315.1C", "EMPOP 4.1.3", "gap 2"),
    Same("H", "309+CC", "309.1C 309.2C", "EMPOP 4.1.3", "gap 2"),
    Same("H3at", "-2156.1A", "2156.1A", "ISFG 3.2; EMPOP 4.1.3", "gap 2"),
    Same("H", "309.1CC", "309.1C 309.2C", "Haplogrep's spelling of two inserted bases"),
    Same("I", "573.1CCC", "573.1C 573.2C 573.3C", "Haplogrep's spelling of three"),
    Same("H", "524.1AC", "524.1A 524.2C", "EMPOP example file: 524.1A 524.2C"),
    # insertions: 3' placement
    Same("H", "302.1C", "309.1C", "ISFG 3.2: 302.1C or 309.1C, aligned 3'"),
    Same("H", "310.1C", "315.1C", "ISFG 3.2 rule 3"),
    Same("I", "567.1C", "573.1C", "ISFG 3.2 rule 3; EMPOP 4.1.6: 573, junctions 567-574"),
    Same("H3at", "2150.1A", "2156.1A", "ISFG 3.2 rule 3 (A tract ending at 2156)"),
    Same("H", "42.1C", "44.1C", "SAM: 42.1C is written 44.1C"),
    # C tracts: the phylogenetic alignment of the same sequence
    Same("H", "309.1CT 310C", "309.1C 315.1C", "ISFG 3.2 rule 2; Dür 2021 2.4.2", "gap 6"),
    Same("H", "16183d 16189C 16193.1C", "16183C 16189C", "ISFG 3.2 rule 2; SWGDAM 4.2.2", "gap 7"),
    # SAM 2's conventions for the unstable regions (Huber 2018, section 3.1) and spellings
    Same("H", "490insT", "490.1T", "Huber 2018 2.1: 490insT and 490+T are alternatives", "gap 2"),
    Same("H", "490+T", "490.1T", "Huber 2018 2.1", "gap 2"),
    Same("H", "16183d 16189C", "16183C 16189C 16193d", "Huber 2018 3.1", "gap 7"),
    Same("H", "310.1T 315.1C", "311T 315.1C 315.2C", "Huber 2018 3.1; SWGDAM 32", "gap 7"),
    Same("H", "456T 456.1T", "455.1T 456T", "Huber 2018 3.1: between the junctions"),
    Same("H", "961C 965.1C", "960.1C 961C", "Huber 2018 3.1"),
    Same("H", "56.1A", "57A 60.1T", "Huber 2018 3.1: 60.1T in region 50-70", "gap 7"),
    # ranges
    Same("rCRS", "3107N", "", "SWGDAM 4.2.5: 3107 is a placeholder, not reported"),
]


@dataclass(frozen=True)
class Listed:
    """``written`` on ``base`` puts ``token`` in the result's ``field``; ``haplogroup`` is
    the tree's node for the motif with the variant."""

    base: str
    written: str
    field: str
    token: str
    haplogroup: str


LISTED = [
    Listed("H", "3010A", "found_mutations", "3010A", "H1"),
    Listed("F", "249d", "found_mutations", "249d", "F"),
    Listed("C1", "290d 291d", "found_mutations", "291d", "C1"),
    Listed("B4", NINE, "found_mutations", "8289d", "B4"),
    Listed("H3at", "2156.1A", "extra_mutations", "2156.1A", "H3at"),
    Listed("I", "573.1C 573.2C 573.3C", "extra_mutations", "573.1CCC", "I"),
]


@dataclass(frozen=True)
class Mixture:
    """``written`` is a mixture at ``position``: ``firm`` must be in neither mutation list.
    ``alleles`` are the bases the mixed site reports, if it must report one."""

    base: str
    written: str
    position: int
    firm: str
    alleles: str
    source: str
    gap: str = ""


MIXTURES = [
    Mixture("H", "152Y", 152, "152C", "CT", "ISFG rec. 8: capital IUPAC codes"),
    Mixture("H", "T152Y", 152, "152C", "CT", "ISFG 3.2: the rCRS base as prefix"),
    Mixture("H", "3010R", 3010, "3010A", "AG", "ISFG 3.2: A and G is R"),
    Mixture("H", "152N", 152, "152C", "", "ISFG rec. 8: N is all four bases or no call"),
    Mixture("H", "152c", 152, "152C", "", "ISFG 3.2; EMPOP 4.1.3: 152C and 152del", "gap 3"),
    Mixture("H", "3010a", 3010, "3010A", "", "ISFG rec. 8: lower case is base and gap", "gap 3"),
    Mixture("H3at", "2156.1a", 2156, "2156.1A", "", "ISFG 3.2: 315.1c", "gap 3"),
]

#: Forms that say nothing readable, or contradict themselves: each must be refused aloud
#: (HSD_SKIPPED_POLYS), never read. (base, written, source, gap)
REFUSED = [
    ("H", "3010A/G", "not a notation: a mixture is an IUPAC code", ""),
    ("I", "573.XC", "PhyloTree's motif notation, not a sample's", ""),
    ("H", "A3010G", "EMPOP 4.1.3: a preceding base must match the rCRS (G at 3010)", "gap 5"),
    ("H3at", "2156.2A", "EMPOP 4.1.3: 309.2C is not possible without 309.1C", "gap 5"),
    ("H", "152C 152T", "two firm bases at one position: a mixture is one IUPAC code", "gap 5"),
]

#: (range column, positions covered), hand-counted: 16024-16569 is 546 positions, 1-576 is
#: 576; 16024-16365 is 342 and 73-340 is 268
RANGES = [
    ("16024-576", 546 + 576),
    ("16024-16569;1-576", 546 + 576),
    ("16024-16569 1-576", 546 + 576),
    ("16024-16365 73-340", 342 + 268),
    ("16024-16365;73-340", 342 + 268),
]

#: A sequence and its published alignment: (name, first position, the rCRS there, the
#: sample there, the alignment in HSD spelling, source, gap). ``-`` pads as in the source
ALIGNMENTS = [
    ("sw11", 16180, "AAAACCCCCTCCCCATG", "AAAACCCCCCCCC-ATG", "16189C 16193d", "SWGDAM 11", ""),
    ("sw25", 240, "AACAATTGAATGTCTG", "AACAATTAA-TGTCTG", "247A 249d", "SWGDAM 25", ""),
    ("sw34", 570, "CCCC-ACAGTTT", "CCCCCCCAGTTT", "573.1C 574C", "SWGDAM 34", ""),
    (
        "sw36",
        8270,
        "CACCCCCTCTACCCCCTCTAGAG",
        "TACCCCCTCTA---------GAG",
        f"8270T {NINE}",
        "SWGDAM 36",
        "",
    ),
    (
        "isfg309",
        302,
        "ACCCCCCC-TCCCCC-G",
        "ACCCCCCCCTCCCCCCG",
        "309.1C 315.1C",
        "ISFG 3.2 rule 2; Dür 2021 2.4.2",
        "gap 6",
    ),
    (
        "isfg16193",
        16180,
        "AAAACCCCCTCCCC-ATG",
        "AAAACCCCCCCCCCCATG",
        "16189C 16193.1C",
        "ISFG 3.2 rule 2; SWGDAM 4.2.2",
        "gap 6",
    ),
    (
        "sw09",
        16180,
        "AAAACCCCCTCCCC-ATG",
        "AAACCCCCTCCCCCCATG",
        "16183C 16188T 16189C 16193.1C",
        "SWGDAM 9",
        "gap 6",
    ),
    (
        "sw14",
        16180,
        "AAAACCCCCTCCC-CATG",
        "AAAACCCCCCTCCCCATG",
        "16189C 16190T 16193.1C",
        "SWGDAM 14",
        "gap 6",
    ),
    ("sw27", 302, "ACCCCCCCTCCCCCGC", "ACCCCCCCCCCCC-GC", "310C 315d", "SWGDAM 27", "gap 6"),
    (
        "sw32",
        303,
        "CCCCCCCTCCCCC--G",
        "CCCCCCCTTCCCCCCG",
        "311T 315.1C 315.2C",
        "SWGDAM 32",
        "gap 6",
    ),
    ("sw35", 570, "CCCCACAGTTT", "CCC-CCAGTTT", "573d 574C", "SWGDAM 35", "gap 6"),
]


# Bandelt and Parson 2008, Tables 1 (pp. 13-15) and 3 (p. 17): the length variant alone, as
# the phylogenetic alignment writes it and as the older "fewest differences" rules did. Both
# spell one sequence; only the first is the published alignment. The motif only: the tables'
# rows are samples, and no one's profile is copied here.
REALIGNED = [
    ("bp151", "151T 152C", "151d 152.1C", "Table 1", ""),
    ("bp16188", "16188T 16189C", "16188d 16193.1C", "Table 1; p. 12", ""),
    ("bp16184", "16184A 16189C", "16183.1A 16189d", "Table 1", ""),
    ("bp16186", "16186T 16189C 16193d", "16186T 16189d", "Table 1", ""),
    ("bp16185", "16185T 16189C 16193d", "16185T 16189d", "Table 1", ""),
    ("bp16183", "16183C 16184A 16189C", "16182.1C 16189d", "Table 1", ""),
    ("bp16190", "16189C 16190T 16193.1C 16193.2C", "16188.1C 16193.1C", "Table 1; p. 15", "gap 6"),
    ("bp16183t", "16183C 16188T 16189C 16193.1C", "16183d 16193.1C 16193.2C", "Table 1", "gap 6"),
    ("bp16192", "16189C 16191.1C 16192T", "16189C 16192.1T", "Table 1", "gap 6"),
    ("bp16191", "16183C 16189C 16191T 16193.1C", "16183C 16189C 16190.1T", "Table 1", "gap 6"),
    ("bp16187", "16182C 16183C 16187T 16189C 16193d", "16182d 16183d 16193.1C", "Table 1", "gap 6"),
    ("bp513", "513A 523d 524d", "513d 514d", "Table 1; p. 16", "gap 6"),
    ("bp308", "308d 309d 315.1C", "308T 310d", "Tables 1 and 3 (type 5/6)", "gap 6"),
    ("bp310a", "310C 314d 315d", "310d 311d", "Tables 1 and 3 (type 11)", "gap 6"),
    ("bp310b", "310C 312d 313d 314d 315d", "310d 311d 312d 313d", "Tables 1, 3 (type 9)", "gap 6"),
    ("bp310c", "310C 315d 316d 317d", "310d 316d 317d", "Table 3 (type 12del)", "gap 6"),
    ("bp247", "247A 249d", "247d", "Table 1; p. 17", ""),
]

_TOKEN = re.compile(r"(\d+)(?:\.(\d+))?([ACGTd])")


def spelled(tokens: str) -> str:
    """The rCRS with the variants of ``tokens``: a hand-built sequence, by no eveHap code."""
    bases = {index + 1: [base] for index, base in enumerate(rcrs_sequence())}
    inserted: dict[int, dict[int, str]] = {}
    for token in tokens.split():
        found = _TOKEN.fullmatch(token)
        assert found is not None, token
        position, copy, base = int(found[1]), found[2], found[3]
        if copy is not None:
            inserted.setdefault(position, {})[int(copy)] = base
        else:
            bases[position] = [] if base == "d" else [base]
    for position, copies in inserted.items():
        bases[position] = bases[position] + [copies[copy] for copy in sorted(copies)]
    return "".join("".join(bases[position]) for position in sorted(bases))


def _mark(gap: str) -> tuple[pytest.MarkDecorator, ...]:
    if not gap:
        return ()
    return (pytest.mark.xfail(strict=True, reason=f"TASKS.md B23 {gap}"),)


def _lines() -> dict[tuple[str, str], str]:
    """Every (base, written) pair the tables name, and the sample id of its HSD line."""
    pairs: list[tuple[str, str]] = []
    for same in SAME:
        pairs += [(same.base, same.written), (same.base, same.canonical)]
    pairs += [(listed.base, listed.written) for listed in LISTED]
    pairs += [(mixture.base, mixture.written) for mixture in MIXTURES]
    pairs += [(base, written) for base, written, _, _ in REFUSED]
    pairs += [("rCRS", alignment[4]) for alignment in ALIGNMENTS]
    pairs += [("rCRS", realigned[1]) for realigned in REALIGNED]
    pairs += [("F", "249a"), ("F", "249N")]
    return {pair: f"s{index}" for index, pair in enumerate(dict.fromkeys(pairs))}


def _classify(path: Path, out: Path) -> dict[str, dict[str, Any]]:
    result = CliRunner().invoke(main, ["classify", str(path), "--json-output", str(out), "-q"])
    assert result.exit_code == 0, result.output
    return {row["sample_id"]: row for row in json.loads(out.read_text(encoding="utf-8"))}


@pytest.fixture(scope="module")
def rows(tmp_path_factory: pytest.TempPathFactory) -> dict[tuple[str, str], dict[str, Any]]:
    """The CLI's row for every (base, written) pair, from one HSD file."""
    directory = tmp_path_factory.mktemp("empop")
    lines = _lines()
    text = "".join(
        f"{sample}\t{WHOLE}\t?\t{BASES[base]} {written}\n"
        for (base, written), sample in lines.items()
    )
    hsd = directory / "forms.hsd"
    hsd.write_text(text, encoding="utf-8")
    by_sample = _classify(hsd, directory / "forms.json")
    return {pair: by_sample[sample] for pair, sample in lines.items()}


@pytest.fixture(scope="module")
def range_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for each range column of RANGES, on a sample with 263G."""
    directory = tmp_path_factory.mktemp("empop_ranges")
    hsd = directory / "ranges.hsd"
    text = "".join(f"r{index}\t{rng}\t?\t263G\n" for index, (rng, _) in enumerate(RANGES))
    hsd.write_text(text, encoding="utf-8")
    by_sample = _classify(hsd, directory / "ranges.json")
    return {rng: by_sample[f"r{index}"] for index, (rng, _) in enumerate(RANGES)}


@pytest.fixture(scope="module")
def fasta_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for each sequence of ALIGNMENTS: the rCRS with the sample's bases."""
    directory = tmp_path_factory.mktemp("empop_fasta")
    rcrs = rcrs_sequence()
    records = []
    for name, start, reference, sample, *_ in ALIGNMENTS:
        there = reference.replace("-", "")
        end = start - 1 + len(there)
        assert rcrs[start - 1 : end] == there, f"{name}: the source's rCRS is not the rCRS"
        records.append((name, rcrs[: start - 1] + sample.replace("-", "") + rcrs[end:]))
    fasta = write_fasta(directory / "alignments.fasta", records)
    return _classify(fasta, directory / "alignments.json")


def reading(row: dict[str, Any]) -> tuple[Any, ...]:
    """What a row says of the sample, whatever spelled it: the call, the variants counted
    and left over, the mixed sites and the warnings."""
    mixed = [(site["position"], "".join(site["alleles"])) for site in row["mixed_site_list"]]
    return (
        row["haplogroup"],
        row["score"],
        row["quality"],
        tuple(row["found_mutations"]),
        tuple(row["extra_mutations"]),
        tuple(mixed),
        tuple(row["warnings"]),
    )


@pytest.mark.parametrize(
    "same",
    [pytest.param(s, id=f"{s.base}:{s.written}", marks=_mark(s.gap)) for s in SAME],
)
def test_a_spelling_reads_as_its_canonical_form(
    same: Same, rows: dict[tuple[str, str], dict[str, Any]]
) -> None:
    written = reading(rows[same.base, same.written])
    assert written == reading(rows[same.base, same.canonical]), same.source


@pytest.mark.parametrize("listed", LISTED, ids=[f"{x.base}:{x.written}" for x in LISTED])
def test_a_variant_is_listed(listed: Listed, rows: dict[tuple[str, str], dict[str, Any]]) -> None:
    assert listed.token in rows[listed.base, listed.written][listed.field]


@pytest.mark.parametrize("listed", LISTED, ids=[f"{x.base}:{x.written}" for x in LISTED])
def test_a_motif_with_its_variant_is_its_haplogroup(
    listed: Listed, rows: dict[tuple[str, str], dict[str, Any]]
) -> None:
    assert rows[listed.base, listed.written]["haplogroup"] == listed.haplogroup


@pytest.mark.parametrize(
    "mixture",
    [pytest.param(m, id=f"{m.base}:{m.written}", marks=_mark(m.gap)) for m in MIXTURES],
)
def test_a_mixture_is_not_a_firm_variant(
    mixture: Mixture, rows: dict[tuple[str, str], dict[str, Any]]
) -> None:
    row = rows[mixture.base, mixture.written]
    assert mixture.firm not in row["found_mutations"] + row["extra_mutations"], mixture.source


@pytest.mark.parametrize(
    "mixture",
    [pytest.param(m, id=f"{m.base}:{m.written}") for m in MIXTURES if m.alleles],
)
def test_a_point_mixture_is_reported_as_a_mixed_site(
    mixture: Mixture, rows: dict[tuple[str, str], dict[str, Any]]
) -> None:
    sites = rows[mixture.base, mixture.written]["mixed_site_list"]
    reported = [(site["position"], "".join(site["alleles"])) for site in sites]
    assert reported == [(mixture.position, mixture.alleles)], mixture.source


@pytest.mark.xfail(strict=True, reason="TASKS.md B23 gap 3")
def test_a_base_mixed_with_a_deletion_is_not_the_reference_base(
    rows: dict[tuple[str, str], dict[str, Any]],
) -> None:
    """``249a`` is A and a deletion at 249 (SWGDAM supplement, on ISFG rec. 8): 249 is not
    known to be undeleted, so F's other markers call F, as they do with ``249N``."""
    assert rows["F", "249a"]["haplogroup"] == rows["F", "249N"]["haplogroup"]


@pytest.mark.xfail(strict=True, reason="TASKS.md B23 gap 7")
def test_an_insertion_stays_between_the_junctions_of_its_run(
    rows: dict[tuple[str, str], dict[str, Any]],
) -> None:
    """``455.1T 456T`` is written so, not ``456T 456.1T`` (Huber 2018, 3.1: indels are
    allocated between the rCRS junctions, 451 and 456 for the T run): the tree's
    ``455.1T`` is then the sample's."""
    assert "455.1T" in rows["H", "455.1T 456T"]["extra_mutations"]


@pytest.mark.parametrize(
    ("base", "written", "source"),
    [pytest.param(b, w, s, id=f"{b}:{w}", marks=_mark(gap)) for b, w, s, gap in REFUSED],
)
def test_an_unreadable_form_is_refused_aloud(
    base: str, written: str, source: str, rows: dict[tuple[str, str], dict[str, Any]]
) -> None:
    assert SKIPPED in rows[base, written]["warnings"], source


@pytest.mark.parametrize(("rng", "positions"), RANGES, ids=[rng for rng, _ in RANGES])
def test_a_range_covers_its_positions(
    rng: str, positions: int, range_rows: dict[str, dict[str, Any]]
) -> None:
    assert range_rows[rng]["coverage_fraction"] == round(positions / 16569, 5)


@pytest.mark.parametrize(
    ("name", "alignment", "source"),
    [pytest.param(a[0], a[4], a[5], id=f"{a[0]}:{a[4]}", marks=_mark(a[6])) for a in ALIGNMENTS],
)
def test_a_fasta_reads_as_its_published_alignment(
    name: str,
    alignment: str,
    source: str,
    fasta_rows: dict[str, dict[str, Any]],
    rows: dict[tuple[str, str], dict[str, Any]],
) -> None:
    assert reading(fasta_rows[name]) == reading(rows["rCRS", alignment]), source


@pytest.fixture(scope="module")
def realigned_rows(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, Any]]:
    """The CLI's row for the sequence of each REALIGNED motif, as a FASTA record."""
    directory = tmp_path_factory.mktemp("empop_realigned")
    records = [(name, spelled(phylogenetic)) for name, phylogenetic, *_ in REALIGNED]
    fasta = write_fasta(directory / "realigned.fasta", records)
    return _classify(fasta, directory / "realigned.json")


@pytest.mark.parametrize(
    ("phylogenetic", "formal"),
    [pytest.param(r[1], r[2], id=r[0]) for r in REALIGNED],
)
def test_the_two_alignments_of_the_paper_spell_one_sequence(phylogenetic: str, formal: str) -> None:
    """The check on this file's copy of the tables: had a token been mistyped, the two
    columns would differ."""
    assert spelled(phylogenetic) == spelled(formal)


@pytest.mark.parametrize(
    ("name", "phylogenetic", "source"),
    [pytest.param(r[0], r[1], r[3], id=f"{r[0]}:{r[1]}", marks=_mark(r[4])) for r in REALIGNED],
)
def test_a_fasta_reads_as_the_phylogenetic_alignment(
    name: str,
    phylogenetic: str,
    source: str,
    realigned_rows: dict[str, dict[str, Any]],
    rows: dict[tuple[str, str], dict[str, Any]],
) -> None:
    """Bandelt and Parson 2008: the sequence is written as the phylogeny has it, not with
    the fewest differences."""
    assert reading(realigned_rows[name]) == reading(rows["rCRS", phylogenetic]), source


SKILL = Path(__file__).resolve().parent.parent / "evehap" / "skill"


def test_the_skill_links_the_notation_reference() -> None:
    assert "(empop-notation.md)" in (SKILL / "SKILL.md").read_text(encoding="utf-8")


def _documented_forms() -> list[str]:
    forms = [same.written for same in SAME if same.written]
    forms += [mixture.written for mixture in MIXTURES]
    forms += [written for _, written, _, _ in REFUSED]
    forms += [rng for rng, _ in RANGES]
    return list(dict.fromkeys(forms))


@pytest.mark.parametrize("form", _documented_forms())
def test_the_reference_names_each_form_tested_here(form: str) -> None:
    """``empop-notation.md`` says what eveHap does with every form this file runs."""
    reference = (SKILL / "empop-notation.md").read_text(encoding="utf-8")
    assert f"`{form}`" in reference
