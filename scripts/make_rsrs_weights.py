#!/usr/bin/env python3
"""Make ``evehap/data/phylotree/weights-rsrs-branch-counts.txt`` (TASKS.md A44).

Inputs, both bundled and both byte-identical to Haplogrep's (``evehap/data/NOTICE``):
``tree-rsrs.xml`` and ``weights-rsrs.txt``. Output: ``weights-rsrs.txt`` with the line of
some states replaced; nothing is added, dropped or moved.

Haplogrep's file weighs a poly by how often the tree writes it. The ``rsrs`` tree reaches
some states mostly through back mutations written another way (``16311C`` is written twice
and reached on 138 branches, 136 of them written ``16311T!``), and eveHap reads a sample
against the rCRS, where such a state is a site of the sample. So a state that

- has a plain line of its own in Haplogrep's file, and
- the tree reaches on more branches than it writes that poly

gets the weight of its branch count on the file's own scale (``FILE_SCALE``), by the rule the
file follows (``evehap.core.derived_weights.weight_of``). The branch count is the depth
rule's (``evehap.core.branch_evidence.branch_recurrence``): the nodes whose replayed
sequence has the state while their parent's has not, the root counting once for each state
in which the RSRS differs from the rCRS.

Usage, from the repository root:

    PYTHONPATH=. python scripts/make_rsrs_weights.py            # write the bundled file
    PYTHONPATH=. python scripts/make_rsrs_weights.py --check    # exit 1 if it would change

``docs/design/rsrs-weights.md`` has the eight lines this changes and the files' sha256.
"""

import argparse
import sys
import warnings
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from evehap.core import backoff
from evehap.core import branch_evidence as be
from evehap.core.derived_weights import weight_of
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.resources import PHYLOTREE_DIR

TREE = PHYLOTREE_DIR / "tree-rsrs.xml"
#: Haplogrep's weights file for the tree
SOURCE = PHYLOTREE_DIR / "weights-rsrs.txt"
OUTPUT = PHYLOTREE_DIR / "weights-rsrs-branch-counts.txt"
#: The count of the most repeated poly of Haplogrep's file, ``152T!``: the scale its
#: weights are on (``docs/design/mitoleaf-weights.md``)
FILE_SCALE = 196
#: Weight columns of a line of Haplogrep's file, all alike
COLUMNS = 5


def branches_reaching() -> dict[str, int]:
    """For each state a node of the tree can be scored on, by its weights-file key
    (``16311C``, ``8281d``, ``573.1C``): the branches on which the tree reaches it."""
    reference = rcrs_sequence()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the tree's own notes on polys it does not score
        tree = Phylotree.load(str(TREE), str(SOURCE))
    scorer = KulczynskiScorer(tree, reference=reference, weights_path=str(SOURCE))
    recurrence = backoff.root_tree(tree, scorer.expected_states).recurrence
    counts: dict[str, int] = {}
    for (position, key), count in recurrence.items():
        if key.startswith(be.LOST_INSERTION) or key == reference[position - 1]:
            continue  # a return to the reference: not a state a node is scored on
        counts[f"{position}d" if key == DELETED else f"{position}{key}"] = count
    return counts


def polys_written() -> Counter[str]:
    """How many times the tree writes each poly, by its text."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(TREE), str(SOURCE))
    written: Counter[str] = Counter()
    for node in tree.nodes.values():
        for mutation in node.defining_mutations:
            written[mutation.notation or repr(mutation)] += 1
    return written


def new_weights() -> dict[str, float]:
    """The weight of each state whose line is replaced."""
    own_lines = {line.split("\t")[0].strip() for line in SOURCE.read_text().splitlines()}
    written = polys_written()
    return {
        key: weight_of(min(count, FILE_SCALE), FILE_SCALE)
        for key, count in branches_reaching().items()
        if key in own_lines and count > written.get(key, 0)
    }


def weights_text() -> str:
    """Haplogrep's file with the replaced lines."""
    new = new_weights()
    lines = []
    for line in SOURCE.read_text().splitlines():
        key = line.split("\t")[0].strip()
        if key in new:
            line = "\t".join([key, *[f"{new[key]:.1f}"] * COLUMNS])
        lines.append(line)
    return "\n".join(lines) + "\n"


def write_weights(path: Path = OUTPUT) -> Path:
    """Write the file to ``path``; the path."""
    path.write_text(weights_text())
    return path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--output", type=Path, default=OUTPUT, help="the file to write")
    parser.add_argument(
        "--check", action="store_true", help="write nothing; exit 1 if the file would change"
    )
    args = parser.parse_args(argv)
    if not args.check:
        print(f"wrote {write_weights(args.output)}")
        return 0
    if not args.output.is_file() or args.output.read_text() != weights_text():
        print(f"{args.output} is not what this script makes", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
