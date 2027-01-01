"""The forms of EMPOP and ISFG notation that ``tests/test_empop_notation.py`` runs, each on
a node of the bundled rCRS tree chosen to tell its competing readings apart, with the source
of every expected value (TASKS.md B23). The rules are in the test file's own docstring."""

from __future__ import annotations

import re
from dataclasses import dataclass

from tests.truth.haplotype import all_haplotypes, rcrs_sequence
from tests.truth.tree import load_tree
from tests.truth.writers import hsd_tokens

WHOLE = "1-16569"
GENOME = 16569
#: Positions a whole-genome sample covers: all but 3107
COVERED = GENOME - 1
SKIPPED = "HSD_SKIPPED_POLYS"
HOTSPOT = "HOTSPOT_VARIANT"
MIXED = "AMBIGUOUS_BASE"
#: The warning codes the owner's decisions ask for (TASKS.md B23, R-284 to R-286). The names
#: are the plan's proposal: eveHap has none of them yet, and a rename changes these lines only
LOWER_CASE = "HSD_LOWER_CASE"
CAPITAL_D = "HSD_CAPITAL_D"
TWO_BASES = "HSD_TWO_BASES"
NINE = " ".join(f"{p}d" for p in range(8281, 8290))
NINE_INSERTED = " ".join(f"8289.{i}{b}" for i, b in enumerate("CCCCCTCTA", start=1))


def motif(node: str, without: str = "") -> str:
    """The tree's motif of ``node`` as HSD tokens, less the tokens of ``without``."""
    left_out = set(without.split())
    tokens = hsd_tokens(all_haplotypes("rcrs")[node])
    assert left_out <= set(tokens), f"{without} is not all in the motif of {node}"
    return " ".join(token for token in tokens if token not in left_out)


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


def is_plain(tokens: str) -> bool:
    """True if ``spelled`` can build every token: a base, a ``d``, a numbered insertion."""
    return all(_TOKEN.fullmatch(token) for token in tokens.split())


@dataclass(frozen=True)
class Form:
    """A sample that is ``node`` of the tree, with ``written`` in place of the tokens
    ``stands_for`` of the node's motif. ``plus`` is what the sample has beyond the motif, in
    the motif's spelling. ``extra`` and ``warnings`` are what the row must list (None: the
    sources do not say). ``gap`` is the gap of TASKS.md B23 the form falls in today."""

    node: str
    written: str
    stands_for: str
    source: str
    plus: str = ""
    extra: tuple[str, ...] | None = ()
    warnings: tuple[str, ...] | None = ()
    gap: str = ""

    @property
    def id(self) -> str:
        return f"{self.node}:{self.written}"

    @property
    def line(self) -> str:
        return f"{motif(self.node, self.stands_for)} {self.written}".strip()

    @property
    def sequence_tokens(self) -> str:
        return f"{motif(self.node)} {self.plus}".strip()


def _nine(suffix: str) -> str:
    return " ".join(f"{p}{suffix}" for p in range(8281, 8290))


FORMS = [
    # --- a substitution, on H1 = H + 3010A (the branch is 3010A alone)
    Form("H1", "3010A", "3010A", "ISFG 3.2: the difference as a suffix"),
    Form("H1", "G3010A", "3010A", "EMPOP Mitotype: 73G, A73G"),
    Form("H", "3010G", "", "the rCRS base as a suffix is no difference"),
    Form("H", "G3010", "", "ISFG 3.2: T152 is the rCRS base", gap="gap 4"),
    # --- a deletion of one base, on H2a5b1 = H2a5b + 249d (the branch is 249d alone)
    Form("H2a5b1", "249d", "249d", "Haplogrep 3's HSD; Bandelt 2008 writes 523d"),
    Form("H2a5b1", "249DEL", "249d", "ISFG rec. 8; EMPOP's example file"),
    Form("H2a5b1", "249del", "249d", "ISFG rec. 8"),
    Form("H2a5b1", "249Del", "249d", "EMPOP Mitotype: 'del' is case insensitive"),
    Form("H2a5b1", "249-", "249d", "ISFG rec. 8; SWGDAM 4.6; Huber 2018 2.1", gap="gap 1"),
    Form("H2a5b1", "A249-", "249d", "EMPOP Mitotype", gap="gap 1"),
    Form("H2a5b1", "249delA", "249d", "EMPOP Mitotype", gap="gap 1"),
    Form("H2a5b1", "A249del", "249d", "ISFG 3.2: A249DEL", gap="gap 1"),
    # --- a deletion of one base, written 5' of where it is compared (ISFG 3.2 rule 3)
    Form("H2a5b1", "248d", "249d", "ISFG 3.2 rule 3: AA at 248-249; Huber 2018 p. 4"),
    Form("D4h3a3", "66d", "71d", "ISFG 3.2 rule 3: G run 66-71"),
    Form("U3b2", "15940d", "15944d", "ISFG 3.2 rule 3: T run 15940-15944"),
    Form("H1f1a", "456d", "459d", "ISFG 3.2 rule 3: C run 456-459"),
    # --- a run of deleted bases, on C1 (290d 291d) and B4 (8281-8289d)
    Form("C1", "290d 291d", "290d 291d", "Haplogrep 3's HSD"),
    Form("C1", "290-291d", "290d 291d", "Haplogrep's range spelling"),
    Form("C1", "290DEL 291DEL", "290d 291d", "ISFG 3.2: A290DEL A291DEL"),
    Form("C1", "290- 291-", "290d 291d", "ISFG rec. 8", gap="gap 1"),
    Form("C1", "289d 290d", "290d 291d", "ISFG 3.2 rule 3: A run ending at 291"),
    Form("B4", _nine("d"), NINE, "Haplogrep 3's HSD"),
    Form("B4", _nine("DEL"), NINE, "SWGDAM example 36"),
    Form("B4", _nine("-"), NINE, "ISFG rec. 8; EMPOP's and mitoLeaf's spelling", gap="gap 1"),
    Form("B4", "8281-8289d", NINE, "Haplogrep's range spelling"),
    Form("B4", "8281-8289del", NINE, "the range spelling with ISFG's del"),
    Form("B4", "8272-8280d", NINE, "SWGDAM example 36: the 3' copy of the repeat"),
    # --- a deletion whose phylogenetic alignment is not the fewest differences
    Form("C1f", "247d", "247A 249d", "ISFG Table 1; SWGDAM example 25; Bandelt 2008 p. 17"),
    Form(
        "M37+152+151",
        "151d 152.1C",
        "151T 152C",
        "Bandelt 2008 Table 1: 151T 152C",
        gap="gap 7",
    ),
    Form(
        "M30a",
        "513d 514d",
        "513A",
        "Bandelt 2008 p. 16 and Table 1: 513A 523d 524d",
        plus="523d 524d",
        extra=None,
        warnings=(HOTSPOT,),
        gap="gap 7",
    ),
    # --- an insertion of one base, on H40a = H40 + 5752.1A (the branch is 5752.1A alone)
    Form("H40a", "5752.1A", "5752.1A", "ISFG 3.2: 315.1C"),
    Form("H40a", "-5752.1A", "5752.1A", "ISFG 3.2: -315.1C; EMPOP Mitotype", gap="gap 2"),
    Form("H40a", "5752+A", "5752.1A", "EMPOP Mitotype: 315+C; Huber 2018 2.1", gap="gap 2"),
    Form("H40a", "5752insA", "5752.1A", "Huber 2018 2.1: 490insT", gap="gap 2"),
    Form("H40a", "5746.1A", "5752.1A", "ISFG 3.2 rule 3: A run 5747-5752"),
    Form("M7c1c3i", "451.1T", "455.1T", "ISFG 3.2 rule 3; Huber 2018 Table 2: T run to 455"),
    # --- an insertion of several bases, on N22a (292.1AT) and M38e (nine bases)
    Form("N22a", "292.1A 292.2T", "292.1A 292.2T", "ISFG 3.2: 309.1C 309.2C"),
    Form("N22a", "292.2T 292.1A", "292.1A 292.2T", "the order of tokens carries nothing"),
    Form("N22a", "292.1AT", "292.1A 292.2T", "Haplogrep 3's spelling of two inserted bases"),
    Form("N22a", "292+AT", "292.1A 292.2T", "EMPOP Mitotype: 309+CC", gap="gap 2"),
    Form("M38e", "8289.1CCCCCTCTA", NINE_INSERTED, "Haplogrep 3's spelling; the 9-bp repeat"),
    # --- an insertion beside a substitution in one run (Huber 2018, 3.1)
    Form("U4a1a1", "961C 965.1C", "960.1C 961C", "Huber 2018 3.1: 960.1C 961C"),
    Form(
        "J2a1a1a",
        "310.1T",
        "311T",
        "Huber 2018 3.1; SWGDAM example 32: 311T 315.1C",
        plus="315.1C",
        extra=None,
        warnings=(HOTSPOT,),
        gap="gap 7",
    ),
    Form(
        "H5'36",
        "456.1T",
        "",
        "Huber 2018 3.1: 455.1T 456T, between the junctions",
        plus="455.1T",
        extra=("455.1T",),
        gap="gap 7",
    ),
    # --- length variants PhyloTree does not use, on H: read, and said to be left out
    Form("H", "315.1C", "", "ISFG 3.2", plus="315.1C", warnings=(HOTSPOT,)),
    Form("H", "310.1C", "", "ISFG 3.2 rule 3", plus="315.1C", warnings=(HOTSPOT,)),
    Form("H", "-315.1C", "", "ISFG 3.2", plus="315.1C", warnings=(HOTSPOT,), gap="gap 2"),
    Form("H", "315+C", "", "EMPOP Mitotype", plus="315.1C", warnings=(HOTSPOT,), gap="gap 2"),
    Form("H", "309.1C 309.2C", "", "ISFG 3.2", plus="309.1C 309.2C", warnings=(HOTSPOT,)),
    Form("H", "309.1CC", "", "Haplogrep 3", plus="309.1C 309.2C", warnings=(HOTSPOT,)),
    Form("H", "302.1C", "", "ISFG 3.2: 302.1C or 309.1C", plus="309.1C", warnings=(HOTSPOT,)),
    Form(
        "H",
        "309+CC",
        "",
        "EMPOP Mitotype",
        plus="309.1C 309.2C",
        warnings=(HOTSPOT,),
        gap="gap 2",
    ),
    Form("H", "523d 524d", "", "Bandelt 2008", plus="523d 524d", warnings=(HOTSPOT,)),
    Form("H", "523DEL 524DEL", "", "EMPOP's file", plus="523d 524d", warnings=(HOTSPOT,)),
    Form("H", "515d 516d", "", "SAM: 523- 524-", plus="523d 524d", warnings=(HOTSPOT,)),
    Form(
        "H",
        "523- 524-",
        "",
        "SAM; Huber 2018 3.1",
        plus="523d 524d",
        warnings=(HOTSPOT,),
        gap="gap 1",
    ),
    Form("H", "524.1A 524.2C", "", "EMPOP's file", plus="524.1A 524.2C", warnings=(HOTSPOT,)),
    Form("H", "524.1AC", "", "Haplogrep 3", plus="524.1A 524.2C", warnings=(HOTSPOT,)),
    # --- an insertion no node has, on H: listed as the 3' placement
    Form("H", "44.1C", "", "SAM", plus="44.1C", extra=("44.1C",)),
    Form("H", "42.1C", "", "SAM: 42.1C is written 44.1C", plus="44.1C", extra=("44.1C",)),
    # --- an indel written 5' of its 3' placement, on H, which has none: the row lists the
    # --- 3' placement (on a node that has the variant the tree's match hides where it is put)
    Form("H", "249d", "", "ISFG 3.2 rule 3", plus="249d", extra=("249d",)),
    Form("H", "248d", "", "ISFG 3.2 rule 3: 249DEL", plus="249d", extra=("249d",)),
    Form("H", "66d", "", "ISFG 3.2 rule 3: G run 66-71", plus="71d", extra=("71d",)),
    Form("H", "15940d", "", "ISFG 3.2 rule 3", plus="15944d", extra=("15944d",)),
    Form("H", "456d", "", "ISFG 3.2 rule 3: C run 456-459", plus="459d", extra=("459d",)),
    Form("H", "289d 290d", "", "ISFG 3.2 rule 3", plus="290d 291d", extra=("290d", "291d")),
    Form(
        "H",
        "5746.1A",
        "",
        "ISFG 3.2 rule 3",
        plus="5752.1A",
        extra=("5752.1A",),
        warnings=None,
    ),
    Form("H", "451.1T", "", "ISFG 3.2 rule 3", plus="455.1T", extra=("455.1T",)),
    # --- the C tract of HVS-I, on H1+16189 = H1 + 16189C (the branch is 16189C alone)
    Form(
        "H1+16189",
        "16189C 16193.1C",
        "16189C",
        "ISFG 3.2 rule 2; SWGDAM 4.2 (HVI)",
        plus="16193.1C",
        warnings=(HOTSPOT,),
    ),
    Form(
        "H1+16189",
        "16183d 16189C 16193.1C",
        "16189C",
        "ISFG 3.2 rule 2: 16183C 16189C, the A tract as a transversion",
        plus="16183C",
        warnings=(HOTSPOT,),
        gap="gap 7",
    ),
    # --- 3107, the rCRS placeholder
    Form("H", "3107N", "", "SWGDAM 4.2 (3107): a placeholder, not reported"),
]


@dataclass(frozen=True)
class Unclear:
    """``written`` on the motif of ``node`` says that ``position`` is not one known base, so
    the sample is ``node`` and no more: ``firm``, the variant of the branch of ``child``, is
    not the sample's. ``alleles`` is the mixed site to report ("": none, as for N; None:
    the decision names none, so none is asserted); ``warnings`` the row's. ``unknown`` is
    the number of positions the token leaves not covered: none for an inserted base, whose
    anchor stays observed (`evehap/core/profile.py`, "The anchors' own bases stay observed";
    `5752.1N` gives 0.99994 today)."""

    node: str
    written: str
    position: int
    firm: str
    child: str
    alleles: str | None
    warnings: tuple[str, ...]
    source: str
    gap: str = ""
    unknown: int = 1

    @property
    def id(self) -> str:
        return f"{self.node}:{self.written}"


UNCLEAR = [
    Unclear("H", "3010R", 3010, "3010A", "H1", "AG", (MIXED,), "ISFG rec. 8: A and G is R"),
    Unclear("H", "G3010R", 3010, "3010A", "H1", "AG", (MIXED,), "ISFG 3.2: T152Y"),
    Unclear("H", "3010N", 3010, "3010A", "H1", "", (), "ISFG rec. 8: N is no call"),
    # --- lower case, decided by the owner (R-284): the rCRS base, a transition from it or an
    # --- insertion in lower case is unclear, not scored, with a warning
    Unclear("H", "3010a", 3010, "3010A", "H1", None, (LOWER_CASE,), "R-284: a transition", "gap 3"),
    Unclear("H", "152c", 152, "152C", "H+152", None, (LOWER_CASE,), "R-284: a transition", "gap 3"),
    Unclear(
        "H40",
        "5752.1a",
        5752,
        "5752.1A",
        "H40a",
        None,
        (LOWER_CASE,),
        "R-284: an insertion",
        "gap 3",
        unknown=0,
    ),
    Unclear(
        "H2a5b", "249a", 249, "249d", "H2a5b1", None, (LOWER_CASE,), "R-284: the rCRS base", "gap 3"
    ),
]


@dataclass(frozen=True)
class Refused:
    """``written`` on the motif of ``node`` says nothing readable, or contradicts itself: it
    is refused aloud, the sample stays ``node``, and ``unknown`` positions are not read as
    the reference (TASKS.md B13)."""

    node: str
    written: str
    unknown: int
    source: str
    gap: str = ""

    @property
    def id(self) -> str:
        return f"{self.node}:{self.written}"


REFUSED = [
    Refused("H", "3010A/G", 1, "not a notation: a mixture is one IUPAC code (ISFG rec. 8)"),
    Refused("H40", "5752.XA", 1, "PhyloTree's motif notation, not a sample's"),
    Refused(
        "H", "A3010A", 1, "EMPOP Mitotype: a base written first must be the rCRS base (G at 3010)"
    ),
    Refused("H", "A3010G", 1, "EMPOP Mitotype: a base written first must be the rCRS base"),
    Refused("H40", "5752.2A", 1, "EMPOP Mitotype: 309.2C is not possible without 309.1C"),
    # Two insertion tokens that give different bases for one place, in both orders. H40a is
    # H40 with 5752.1A, so a reader that takes either token moves the call in one order.
    # Haplogrep 3.3.2 has no call to copy: it stops on the file (StringIndexOutOfBounds)
    *(
        Refused("H40", written, 1, "one sequence has one base at an inserted place")
        for written in (
            "5752.1A 5752.1C",
            "5752.1C 5752.1A",
            "5752.1A 5752.1AA",
            "5752.1AA 5752.1A",
            "5752.1AA 5752.2A",
            "5752.2A 5752.1AA",
        )
    ),
]

#: (range column, positions covered), hand-counted: 16024-16569 is 546 positions, 1-576 is
#: 576; 16024-16365 is 342 and 73-340 is 268; the whole genome is 16,568 without 3107
RANGES = [
    ("1-16569", COVERED),
    ("16024-576", 546 + 576),
    ("16024-16569;1-576", 546 + 576),
    ("16024-16569 1-576", 546 + 576),
    ("16024-16365 73-340", 342 + 268),
    ("16024-16365;73-340", 342 + 268),
    ("1-3009;3011-16569", COVERED - 1),
]

#: How the columns of one HSD line may be laid out (Haplogrep writes a token a column): the
#: polymorphisms of H1, its one branch variant last
LAYOUTS = {
    "one column, spaces": "s\t1-16569\t?\t{spaces}\n",
    "a token a column": "s\t1-16569\t?\t{tabs}\n",
    "two spaces": "s\t1-16569\t?\t{two}\n",
    "no haplogroup column": "s\t1-16569\t{spaces}\n",
}


@dataclass(frozen=True)
class Record:
    """A FASTA record: the sequence of ``node`` with ``plus``, built by ``spelled``. The
    published alignment keeps the node's motif; ``fewest`` is the competing spelling of the
    bases that ``replaces`` spells, which loses part of the motif. ``listed`` must be in
    ``extra_mutations``; ``extra`` is all of it where the sources say (a record with no
    ``plus`` leaves nothing over; a variant PhyloTree does not use is not listed)."""

    node: str
    plus: str
    source: str
    replaces: str = ""
    fewest: str = ""
    listed: tuple[str, ...] = ()
    extra: tuple[str, ...] | None = None
    gap: str = ""

    @property
    def id(self) -> str:
        return f"{self.node}+{self.plus}" if self.plus else self.node

    @property
    def tokens(self) -> str:
        return f"{motif(self.node)} {self.plus}".strip()


RECORDS = [
    # the node's own sequence: each indel of the tree, where the tree writes it
    Record("H2a5b1", "", "tree: 249d; ISFG 3.2 rule 3"),
    Record("D4h3a3", "", "tree: 71d"),
    Record("U3b2", "", "tree: 15944d"),
    Record("H1f1a", "", "tree: 459d"),
    Record("C1", "", "tree: 290d 291d"),
    Record("B4", "", "tree: 8281-8289d; SWGDAM example 36"),
    Record("H40a", "", "tree: 5752.1A"),
    Record("M7c1c3i", "", "tree: 455.1T"),
    Record("N22a", "", "tree: 292.1AT"),
    Record("M38e", "", "tree: 8289.1CCCCCTCTA"),
    Record("R0a+60.1T", "", "tree: 60.1T; Huber 2018 3.1"),
    Record("U4a1a1", "", "tree; Huber 2018 3.1", "960.1C 961C", "961C 965.1C"),
    Record("C1f", "", "tree; Bandelt 2008 p. 17", "247A 249d", "247d"),
    # an indel no node of H's line has: listed at its 3' placement (ISFG 3.2 rule 3)
    Record("H", "249d", "ISFG 3.2 rule 3: 249DEL, not 248", extra=("249d",)),
    Record("H", "71d", "ISFG 3.2 rule 3: G run 66-71", extra=("71d",)),
    Record("H", "15944d", "ISFG 3.2 rule 3: T run 15940-15944", extra=("15944d",)),
    Record("H", "459d", "ISFG 3.2 rule 3: C run 456-459", extra=("459d",)),
    Record("H", "290d 291d", "ISFG 3.2: A290DEL A291DEL", extra=("290d", "291d")),
    Record("H", "5752.1A", "ISFG 3.2 rule 3: A run 5747-5752", extra=("5752.1A",)),
    Record("H", "455.1T", "ISFG 3.2 rule 3; Huber 2018 Table 2", extra=("455.1T",)),
    Record("H", "44.1C", "SAM: 44.1C, not 42.1C", extra=("44.1C",)),
    # with a length variant beside the node's variant (Bandelt 2008, Tables 1 and 3)
    Record(
        "M30a",
        "523d 524d",
        "Bandelt 2008 p. 16",
        "513A 523d 524d",
        "513d 514d",
        extra=(),
        gap="gap 6",
    ),
    Record("T1a", "16193d", "Bandelt 2008 Table 1", "16189C 16193d", "16189d", extra=("16193d",)),
    Record("H1+16189", "16193d", "SWGDAM example 11", "16189C 16193d", "16189d", extra=("16193d",)),
    Record("H1+16189", "16193.1C", "ISFG 3.2 rule 2", extra=(), gap="gap 6"),
    Record("H1+16189", "16193.1C 16193.2C", "SWGDAM 4.2 (HVI)", extra=(), gap="gap 6"),
    Record(
        "H1+16189",
        "16188T 16193.1C",
        "Bandelt 2008 Table 1: 16188T 16189C 16193.1C; SWGDAM example 9",
        "16188T 16193.1C",
        "16187.1T",
        listed=("16188T",),
        extra=("16188T",),
        gap="gap 6",
    ),
    Record(
        "H1+16189",
        "16190T 16193.1C 16193.2C",
        "Bandelt 2008 Table 1 and p. 15: 16189C 16190T 16193.1C 16193.2C",
        "16189C 16190T 16193.1C 16193.2C",
        "16188.1C 16193.1C",
        listed=("16190T",),
        extra=("16190T",),
        gap="gap 6",
    ),
    Record(
        "X2b+226+16192",
        "16191.1C",
        "Bandelt 2008 Table 1: 16189C 16191.1C 16192T",
        "16191.1C 16192T",
        "16192.1T",
        extra=("16191.1C",),
        gap="gap 6",
    ),
    Record(
        "U4a2",
        "315d",
        "Bandelt 2008 Table 3, type 12; SWGDAM example 27: 310C 315DEL",
        "310C 315d",
        "310d",
        extra=("315d",),
        gap="gap 6",
    ),
    Record(
        "U4a2",
        "314d 315d",
        "Bandelt 2008 Table 3, type 11",
        "310C 314d 315d",
        "310d 311d",
        extra=("314d", "315d"),
        gap="gap 6",
    ),
    Record(
        "J2a1a1a",
        "315.1C",
        "Huber 2018 3.1; SWGDAM example 32: 311T 315.1C",
        "311T 315.1C",
        "310.1T",
        extra=(),
        gap="gap 6",
    ),
    Record(
        "H5'36",
        "455.1T",
        "Huber 2018 3.1: 455.1T 456T",
        "455.1T",
        "456.1T",
        listed=("455.1T",),
        extra=("455.1T",),
        gap="gap 6",
    ),
    Record(
        "HV1a",
        "8276.1C",
        "Huber 2018 3.1: 8276.1C 8277C",
        "8276.1C",
        "8278.1C",
        extra=("8276.1C",),
    ),
    Record(
        "H",
        "309.1C 315.1C",
        "ISFG 3.2 rule 2; Dür 2021",
        "309.1C 315.1C",
        "309.1C 309.2T 310C",
        extra=(),
        gap="gap 6",
    ),
    Record(
        "H",
        "308d 309d 315.1C",
        "Bandelt 2008 Table 3, type 5/6; `308T 310d` is from Table 1",
        "308d 309d 315.1C",
        "308T 310d",
        extra=("308d", "309d"),
        gap="gap 6",
    ),
]


#: What eveHap gets wrong today, by row: the expectations that fail, each a strict xfail
#: under the row's gap. A row with a gap is here; a row that is not here fails nothing
TODAY: dict[str, str] = {
    "H2a5b1:249-": "call warnings",
    "H2a5b1:A249-": "call warnings",
    "H2a5b1:249delA": "call warnings",
    "H2a5b1:A249del": "call warnings",
    "M37+152+151:151d 152.1C": "call extra",
    "M30a:513d 514d": "call warnings",
    "H40a:-5752.1A": "call warnings",
    "H40a:5752+A": "call warnings",
    "H40a:5752insA": "call warnings",
    "J2a1a1a:310.1T": "call warnings",
    "H5'36:456.1T": "extra",
    "H1+16189:16183d 16189C 16193.1C": "extra",
    "H:G3010": "warnings",
    "C1:290- 291-": "warnings",
    "B4:8281- 8282- 8283- 8284- 8285- 8286- 8287- 8288- 8289-": "warnings",
    "N22a:292+AT": "warnings",
    "H:-315.1C": "warnings",
    "H:315+C": "warnings",
    "H:309+CC": "warnings",
    "H:523- 524-": "warnings",
    "H:3010a": "call firm covered warnings",
    "H:152c": "call firm covered warnings",
    "H40:5752.1a": "call firm warnings",
    "H2a5b:249a": "covered warnings",
    "M30a+523d 524d": "call extra",
    "X2b+226+16192+16191.1C": "call extra",
    "U4a2+315d": "call extra",
    "U4a2+314d 315d": "call extra",
    "J2a1a1a+315.1C": "call extra",
    "H1+16189+16193.1C": "extra",
    "H1+16189+16193.1C 16193.2C": "extra",
    "H1+16189+16188T 16193.1C": "extra listed",
    "H1+16189+16190T 16193.1C 16193.2C": "extra listed",
    "H5'36+455.1T": "extra listed",
    "H+309.1C 315.1C": "extra",
    "H+308d 309d 315.1C": "extra",
}


def branch(node: str) -> set[str]:
    """The tokens of ``node``'s motif that its parent's motif has not: its own branch."""
    parent = load_tree("rcrs").nodes[node].parent
    assert parent is not None, node
    return set(motif(node).split()) - set(motif(parent).split())


def _indels(tokens: str) -> set[str]:
    return {token for token in tokens.split() if "." in token or token.endswith("d")}


def is_whole_branch(form: Form) -> bool:
    """True if the form stands for all of the node's branch: a reader that loses it is left
    with the parent's motif, of which nothing is missing."""
    return branch(form.node) <= set(form.stands_for.split())


def record_at_stake(record: Record) -> set[str]:
    """The tokens of the node's motif that an aligner can write another way: its indels,
    and the tokens the competing alignment replaces."""
    return (_indels(motif(record.node)) | set(record.replaces.split())) & set(
        motif(record.node).split()
    )


def record_calls_apart(record: Record) -> bool:
    """True if an aligner can move the call: the tokens at stake are the node's whole
    branch, or a competing alignment is published for a token of the branch."""
    at_stake = record_at_stake(record)
    return record_is_whole_branch(record) or bool(
        record.replaces and branch(record.node) & at_stake
    )


def record_is_whole_branch(record: Record) -> bool:
    return branch(record.node) <= record_at_stake(record)


#: One form for each node whose whole branch the form's tokens are: without them the
#: sample is the parent's motif exactly
SEPARATED = list(
    {
        (f.node, f.stands_for): f
        for f in FORMS
        if f.stands_for and branch(f.node) == set(f.stands_for.split())
    }.values()
)
