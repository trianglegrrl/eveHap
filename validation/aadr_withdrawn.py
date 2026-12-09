"""The AADR individuals withdrawn in a ``.p1`` release, as hashes (TASKS.md M8).

AADR v66.p1 withdrew the 161 present-day genomes of Jacobs et al. 2019 (publication
``JacobsCell2019`` in the v62.0 annotation) and the 27 populations made only of them; v62.0
and v66.0 still hold them. Their data must not be used. ``aadr_withdrawn_v66p1.json`` stores
the SHA-256 of each withdrawn Genetic ID and population label, with and without its data-type
suffix (``.DG``), never the names. It was made by ``generate`` (popmix's
``tests/data_ethics/generate_removed.py``, popmix e42abce) and copied here unchanged.

Regenerate, where the two annotations are (the GCP VM):

    python -m validation.aadr_withdrawn V62_0_ANNO V66_P1_ANNO

``tests/test_withdrawn_data.py`` fails if a tracked file names a withdrawn individual, and
``results/aadr/aadr_select.py`` refuses a release that kept them and drops a withdrawn row.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from collections import Counter
from collections.abc import Iterable
from functools import cache
from pathlib import Path

LIST_PATH = Path(__file__).resolve().parent / "aadr_withdrawn_v66p1.json"
WITHDRAWN_PUBLICATION = "JacobsCell2019"
#: A sample or population name: letters, digits, ``_ . - ( )``; ``:`` joins some pairs
TOKEN = re.compile(r"[A-Za-z0-9_.()\-]+")
#: A patched AADR release from v66 on: ``v66.p1_1240K.aadr.PUB.anno``
PATCHED_RELEASE = re.compile(r"^v(\d+)\.p\d+_")
FIRST_RELEASE_WITHOUT = 66
DATA_TYPE_SUFFIXES = ("DG", "SDG", "AG", "HO")


class WithdrawnReleaseError(ValueError):
    """An AADR release that still holds the individuals v66.p1 withdrew."""


@cache
def withdrawn_hashes() -> frozenset[str]:
    """The committed SHA-256 hashes of every withdrawn name."""
    data = json.loads(LIST_PATH.read_text(encoding="utf-8"))
    return frozenset(data["sha256"])


def _digest(name: str) -> str:
    return hashlib.sha256(name.encode()).hexdigest()


def is_withdrawn(name: str, hashes: frozenset[str]) -> bool:
    return _digest(name) in hashes


def withdrawn_names_in(text: str, hashes: frozenset[str]) -> set[str]:
    """Every token of ``text`` (also without a trailing full stop) whose hash is listed."""
    found = set()
    for token in set(TOKEN.findall(text)):
        for candidate in {token, token.rstrip(".")}:
            if is_withdrawn(candidate, hashes):
                found.add(candidate)
    return found


def check_release(anno: Path) -> None:
    """Raise unless ``anno`` is a patched release (``vNN.pM_``) from v66 on."""
    match = PATCHED_RELEASE.match(anno.name)
    if match is None or int(match.group(1)) < FIRST_RELEASE_WITHOUT:
        raise WithdrawnReleaseError(
            f"{anno.name}: not an AADR release from v66.p1 on. v62.0 and v66.0 hold the "
            "individuals v66.p1 withdrew; use v66.p1_1240K.aadr.PUB.anno "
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


def withdrawn_names(old: Path, patched: Path) -> tuple[int, int, set[str]]:
    """(individuals, whole populations, names) in ``old`` and withdrawn by ``patched``."""
    header, rows = _table(old)
    publication = _column(header, "Publication abbreviation")
    group = _column(header, "Group ID")
    kept = {row[0] for row in _table(patched)[1]}
    jacobs = [r for r in rows if r[publication] == WITHDRAWN_PUBLICATION]
    removed = [r for r in jacobs if r[0] not in kept]
    if len(removed) != len(jacobs):
        raise ValueError(f"{len(jacobs) - len(removed)} {WITHDRAWN_PUBLICATION} rows kept")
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
