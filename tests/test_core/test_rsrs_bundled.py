"""The bundled RSRS.fasta and the RSRS root eveHap derives (``rsrs_root_sequence``): the
root stays derived from rCRS, because the published FASTA writes 523-524 as ``N`` and
carries the hotspot 16519C, which neither bundled tree has at its root."""

from __future__ import annotations

from evehap.core.roots import DATA_DIR, rsrs_root_sequence

RSRS_FASTA = DATA_DIR / "reference" / "RSRS.fasta"


def _bundled_rsrs() -> str:
    lines = RSRS_FASTA.read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">")).upper()


def test_the_bundled_rsrs_is_as_long_as_the_derived_root() -> None:
    assert len(_bundled_rsrs()) == len(rsrs_root_sequence())


def test_the_derived_root_differs_from_the_bundled_rsrs_at_523_524_and_16519_only() -> None:
    bundled, derived = _bundled_rsrs(), rsrs_root_sequence()
    differences = [
        (position, derived[position - 1], bundled[position - 1])
        for position in range(1, len(derived) + 1)
        if derived[position - 1] != bundled[position - 1]
    ]
    assert differences == [(523, "A", "N"), (524, "C", "N"), (16519, "T", "C")]
