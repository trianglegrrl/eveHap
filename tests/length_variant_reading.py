"""What a sequence's length-variant windows are read as, for the tests of
``evehap.core.length_variants`` on the bundled trees: tokens in, tokens out."""

from __future__ import annotations

import re
from functools import lru_cache
from pathlib import Path

import evehap
from evehap.adapters.fasta import FASTAAdapter
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.empop_notation_forms import spelled

DATA = Path(evehap.__file__).parent / "data"
_INSERTED = re.compile(r"(\d+)\.(\d+)([ACGT]+)")


@lru_cache(maxsize=2)
def classifier(tree: str) -> Classifier:
    """The classifier of a bundled tree, ``rcrs`` or ``rsrs``."""
    weights = str(DATA / "phylotree" / f"weights-{tree}.txt")
    phylotree = Phylotree.load(str(DATA / "phylotree" / f"tree-{tree}.xml"), weights)
    return Classifier(phylotree, reference=rcrs_sequence(), weights_path=weights)


@lru_cache(maxsize=1)
def adapter() -> FASTAAdapter:
    return FASTAAdapter(reference_path=str(DATA / "reference" / "rCRS.fasta"))


def profile_of(tokens: str) -> AlleleProfile:
    """The FASTA reader's profile of the rCRS with ``tokens``."""
    return adapter()._profile("sample", spelled(tokens))


def tokens_of(profile: AlleleProfile) -> list[str]:
    """A profile's variants and insertions as HSD tokens, one for the bases after an
    anchor (``309.1CC``), in position order."""
    out = [(p, 0, f"{p}{'d' if alt == '-' else alt}") for p, _, alt in profile.get_variants()]
    out += [(anchor, 1, f"{anchor}.1{bases}") for anchor, bases in profile.insertions.items()]
    return [token for _, _, token in sorted(out)]


def joined(tokens: str) -> list[str]:
    """``tokens`` with the bases inserted after one anchor as one token, in position order."""
    copies: dict[int, dict[int, str]] = {}
    out: list[tuple[int, int, str]] = []
    for token in tokens.split():
        found = _INSERTED.fullmatch(token)
        if found is None:
            out.append((int(re.match(r"\d+", token)[0]), 0, token))  # type: ignore[index]
        else:
            for offset, base in enumerate(found[3]):
                copies.setdefault(int(found[1]), {})[int(found[2]) + offset] = base
    out += [
        (anchor, 1, f"{anchor}.1" + "".join(bases[i] for i in sorted(bases)))
        for anchor, bases in copies.items()
    ]
    return [token for _, _, token in sorted(out)]


def read(tokens: str, tree: str = "rcrs") -> list[str]:
    """What the sequence of ``tokens`` is read as once its length-variant windows are
    spelled on ``tree``."""
    return tokens_of(classifier(tree).read_length_variants(profile_of(tokens)))


def aligned(tokens: str) -> list[str]:
    """What the FASTA reader alone writes for the sequence of ``tokens``."""
    return tokens_of(profile_of(tokens))
