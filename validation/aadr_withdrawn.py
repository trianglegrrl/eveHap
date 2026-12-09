"""The AADR individuals withdrawn in a ``.p1`` release, as hashes (TASKS.md M8).

AADR v66.p1 withdrew the 161 present-day genomes of Jacobs et al. 2019 (publication
``JacobsCell2019`` in the v62.0 annotation) and the 27 populations made only of them; v62.0
and v66.0 still hold them. Their data must not be used. ``aadr_withdrawn_v66p1.json`` stores
the SHA-256 of each withdrawn Genetic ID and population label, with and without its data-type
suffix (``.DG``), never the names. The list was made by popmix's
``tests/data_ethics/generate_removed.py`` (popmix e42abce) and copied here unchanged;
``generate`` below is ported from that script and has not been run on the real annotations here.

Regenerate, where the two annotations are (the GCP VM):

    python -m validation.aadr_withdrawn V62_0_ANNO V66_P1_ANNO

``tests/test_withdrawn_data.py`` fails if a tracked file names a withdrawn individual, and
``results/aadr/aadr_select.py`` refuses a release that kept them and drops a withdrawn row.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from collections import Counter
from collections.abc import Iterable
from functools import cache
from pathlib import Path

LIST_PATH = Path(__file__).resolve().parent / "aadr_withdrawn_v66p1.json"
WITHDRAWN_PUBLICATION = "JacobsCell2019"
#: Individuals v66.p1 withdrew, as the committed list records
EXPECTED_INDIVIDUALS = 161
#: A sample or population name: letters, digits, ``_ . - ( )``; ``:`` joins some pairs
TOKEN = re.compile(r"[A-Za-z0-9_.()\-]+")
#: Where a token is cut into the pieces a file name may join an ID with
SEPARATORS = re.compile(r"[-()]")
#: A patched AADR release from v66 on: ``v66.p1_1240K.aadr.PUB.anno``
PATCHED_RELEASE = re.compile(r"^v(\d+)\.p\d+_")
FIRST_RELEASE_WITHOUT = 66
#: The key under which ``withdrawn_in_repository`` reports names in tracked paths
PATH_LISTING = "(tracked paths)"
DATA_TYPE_SUFFIXES = ("DG", "SDG", "AG", "HO")


class WithdrawnReleaseError(ValueError):
    """An AADR release that still holds the individuals v66.p1 withdrew."""


@cache
def withdrawn_hashes() -> frozenset[str]:
    """The committed SHA-256 hashes of every withdrawn name."""
    data = json.loads(LIST_PATH.read_text(encoding="utf-8"))
    return frozenset(data["sha256"])


@cache
def _digest(name: str) -> str:
    return hashlib.sha256(name.encode()).hexdigest()


def is_withdrawn(name: str, hashes: frozenset[str]) -> bool:
    return _digest(name) in hashes


def _prefixes(name: str) -> set[str]:
    """``name`` and each prefix of it ending before a ``.`` or ``_`` (``ID.DG.bam`` -> ``ID``,
    ``ID.DG``; ``ID_mt.fa`` -> ``ID``, ``ID_mt``)."""
    ends = [i for i, c in enumerate(name) if c in "._"]
    return {name} | {name[:i] for i in ends}


@cache
def _candidates(token: str) -> frozenset[str]:
    """The names a token may hold: its prefixes, and those of each piece between ``-``, ``(``
    and ``)`` (``lib-ID.bam``, ``ID-trimmed.bam``, ``ID(a).bam`` -> ``ID``)."""
    pieces = {token, *SEPARATORS.split(token)}
    return frozenset(set().union(*(_prefixes(p) for p in pieces)) - {""})


def withdrawn_names_in(text: str, hashes: frozenset[str]) -> set[str]:
    """Every name in ``text`` whose hash is listed: whole tokens and their prefixes."""
    return {
        candidate
        for token in set(TOKEN.findall(text))
        for candidate in _candidates(token)
        if is_withdrawn(candidate, hashes)
    }


def _read_text(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError):
        return None


def withdrawn_in_repository(root: Path, hashes: frozenset[str]) -> dict[str, list[str]]:
    """Tracked file -> withdrawn names in it; ``PATH_LISTING`` -> those in the paths."""
    listing = subprocess.run(
        ["git", "ls-files", "-z"], cwd=root, capture_output=True, text=True, check=True
    ).stdout
    names = [n for n in listing.split("\0") if n]
    found = {}
    if hits := withdrawn_names_in("\n".join(names), hashes):
        found[PATH_LISTING] = sorted(hits)
    for name in names:
        path = root / name
        text = _read_text(path) if path.is_file() else None
        if text and (hits := withdrawn_names_in(text, hashes)):
            found[name] = sorted(hits)
    return found


def check_release(anno: Path) -> None:
    """Raise unless ``anno`` is a patched release (``vNN.pM_``) from v66 on.

    Deliberately strict: every unpatched release is refused, a future one (v67.0) included,
    because only a patched release is known to leave the withdrawn genomes out. Accept a new
    unpatched release here only after checking it against ``aadr_withdrawn_v66p1.json``.
    """
    match = PATCHED_RELEASE.match(anno.name)
    if match is None or int(match.group(1)) < FIRST_RELEASE_WITHOUT:
        raise WithdrawnReleaseError(
            f"{anno.name}: only a patched AADR release from v66.p1 on (vNN.pM_...) is accepted. "
            "v62.0 and v66.0 hold the individuals v66.p1 withdrew, and a later unpatched "
            "release has not been checked; use v66.p1_1240K.aadr.PUB.anno "
            "(validation/results/aadr/MANIFEST.tsv)."
        )


def _variants(name: str) -> set[str]:
    base, _, suffix = name.rpartition(".")
    return {name, base} if base and suffix in DATA_TYPE_SUFFIXES else {name}


def _table(path: Path) -> tuple[list[str], list[list[str]]]:
    header, *rows = (line.split("\t") for line in path.read_text(encoding="utf-8").splitlines())
    return header, rows


def _column(header: list[str], prefix: str) -> int:
    return next(i for i, h in enumerate(header) if h.startswith(prefix))


def withdrawn_names(
    old: Path, patched: Path, expected: int = EXPECTED_INDIVIDUALS
) -> tuple[int, int, set[str]]:
    """(individuals, whole populations, names) in ``old`` and withdrawn by ``patched``.

    Raises ValueError unless exactly ``expected`` individuals were withdrawn."""
    header, rows = _table(old)
    publication = _column(header, "Publication abbreviation")
    group = _column(header, "Group ID")
    kept = {row[0] for row in _table(patched)[1]}
    jacobs = [r for r in rows if r[publication] == WITHDRAWN_PUBLICATION]
    removed = [r for r in jacobs if r[0] not in kept]
    if len(removed) != len(jacobs):
        raise ValueError(f"{len(jacobs) - len(removed)} {WITHDRAWN_PUBLICATION} rows kept")
    if len(removed) != expected:
        raise ValueError(f"{len(removed)} {WITHDRAWN_PUBLICATION} individuals, not {expected}")
    sizes = Counter(r[group] for r in rows)
    gone = {r[group] for r in removed}
    whole = sorted(p for p in gone if sum(r[group] == p for r in removed) == sizes[p])
    names = _union(_variants(r[0]) for r in removed) | _union(_variants(p) for p in whole)
    return len(removed), len(whole), names


def _union(sets: Iterable[set[str]]) -> set[str]:
    return set().union(*sets)


def generate(old: Path, patched: Path, out: Path = LIST_PATH) -> None:
    individuals, populations, names = withdrawn_names(old, patched)
    document = {
        "source": "AADR v62.0 annotation, JacobsCell2019, absent from v66.p1",
        "individuals": individuals,
        "populations": populations,
        "sha256": sorted(_digest(n) for n in names),
    }
    out.write_text(json.dumps(document, indent=1) + "\n", encoding="utf-8")
    print(f"{individuals} individuals, {populations} populations, {len(names)} hashes -> {out}")


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
