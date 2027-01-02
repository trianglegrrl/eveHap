"""Write the skill's notation reference from ``docs/notation.md`` (TASKS.md B23, step 11).

``docs/notation.md`` is the one source of how EMPOP and the ISFG guidelines write a
haplotype and of what eveHap reads. The agent skill is read offline, so the package holds a
copy, ``evehap/skill/empop-notation.md``. This script writes the copy, and
``tests/test_notation_page.py`` fails when the two differ, so there is one text.

Usage, from the repository root:
    python scripts/notation_page.py            # write evehap/skill/empop-notation.md
    python scripts/notation_page.py --check    # fail if it would change
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "notation.md"
COPY = ROOT / "evehap" / "skill" / "empop-notation.md"


def skill_copy(page: str) -> str:
    """The skill's copy of the page's text: the page itself. The page links nothing by a
    relative path, which would not resolve from the skill's directory (a test checks)."""
    return page


def main(argv: list[str] | None = None) -> int:
    """Write the copy, or with ``--check`` say whether it would change."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the copy would change")
    args = parser.parse_args(argv)
    wanted = skill_copy(PAGE.read_text(encoding="utf-8"))
    if args.check:
        if COPY.read_text(encoding="utf-8") != wanted:
            print(
                f"{COPY.relative_to(ROOT)} is not what {PAGE.relative_to(ROOT)} gives; run "
                "python scripts/notation_page.py",
                file=sys.stderr,
            )
            return 1
        return 0
    COPY.write_text(wanted, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
