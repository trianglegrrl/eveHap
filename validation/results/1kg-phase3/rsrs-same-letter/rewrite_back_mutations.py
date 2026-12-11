"""Rewrite the RSRS tree's back mutations into Haplogrep 3's same-letter form (DEVIATIONS.md D5).

The RSRS tree often writes a back mutation with the letter it returns to: ``182T`` on one
branch, ``182C!`` below it. Haplogrep 3 undoes a change only when the back mutation repeats
its letter (``182T!``), so it keeps ``182T`` expected below ``182C!``. This script walks the
tree, replaying each path as eveHap does, and rewrites:

- a back mutation whose letter is the state before the current one, as the current letter
  with ``!`` (``182C!`` after ``182T`` becomes ``182T!``);
- any other back mutation (``X!!``, or one with nothing on the path to undo) as a forward
  change to its letter (``182T!!`` becomes ``182T``), which is how eveHap reads it.

Only substitutions are rewritten; the file is otherwise copied byte for byte. Haplogrep 3
run on the result (``run.sh``) tests whether D5 is the cause of a disagreement.

Usage::

    python rewrite_back_mutations.py tree-rsrs.xml RSRS.fasta tree-rsrs-same-letter.xml
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

SUBSTITUTION = re.compile(r"^(\d+)([ACGT])(!*)$")
#: (position, letter, whether it was pushed) for each change a node made to the path state
Change = tuple[int, str, bool]


def _sequence(fasta: Path) -> str:
    lines = fasta.read_text(encoding="ascii").splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def rewrite(tree_text: str, root: str) -> tuple[str, int]:
    """The tree with its back mutations rewritten, and how many polys were rewritten."""
    state: dict[int, list[str]] = {}
    changes: list[list[Change]] = []
    out, rewritten = [], 0
    for line in tree_text.split("\n"):
        text = line.strip()
        if text.startswith("<haplogroup") and not text.endswith("/>"):
            changes.append([])
        elif text == "</haplogroup>":
            for position, letter, pushed in reversed(changes.pop()):
                if pushed:
                    state[position].pop()
                else:
                    state[position].append(letter)
        elif text.startswith("<poly>") and changes:
            poly = text[len("<poly>") : -len("</poly>")]
            match = SUBSTITUTION.match(poly)
            if match:
                new = _replay(match, state, changes[-1], root)
                if new != poly:
                    line = line.replace(f"<poly>{poly}</poly>", f"<poly>{new}</poly>")
                    rewritten += 1
        out.append(line)
    return "\n".join(out), rewritten


def _replay(match: re.Match[str], state: dict, changes: list[Change], root: str) -> str:
    """Apply one substitution to the path's state; return the poly as it is to be written."""
    position, letter, bang = int(match.group(1)), match.group(2), match.group(3)
    stack = state.setdefault(position, [])
    current = stack[-1] if stack else root[position - 1]
    before = stack[-2] if len(stack) >= 2 else root[position - 1]
    if bang == "!" and stack and letter in (current, before):
        changes.append((position, stack.pop(), False))
        return f"{position}{current}!"
    stack.append(letter)
    changes.append((position, letter, True))
    return f"{position}{letter}"


def main(argv: list[str]) -> int:
    tree, rsrs, out = (Path(arg) for arg in argv)
    text, rewritten = rewrite(tree.read_bytes().decode("utf-8"), _sequence(rsrs))
    out.write_bytes(text.encode("utf-8"))
    print(f"{rewritten} polys rewritten", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
