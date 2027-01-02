"""An HSD line's insertion or deletion that the tree writes another way: found, and said,
not re-aligned (TASKS.md B23, R-306: "Warn only in 2.0.0"; ``docs/design/hsd-notation.md``,
"An indel the tree writes another way").

The reader does not know the tree, so this is asked when the sample is classified. Most
lines cost a set lookup for each indel: a line is looked at further only if it deletes a
position, or inserts bases, where no node and no hotspot of the tree does.
"""

from evehap.adapters.hsd_guidance import NOT_LEFT_OUT, UNALIGNED, UNMATCHED, said
from evehap.adapters.hsd_notes import DELETED_KEY
from evehap.core.classifier import Classifier
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.tree_spellings import shown_in
from evehap.core.unaligned import (
    INSERTED,
    Respelling,
    Token,
    is_indel,
    respelling,
    tokens_of,
    windows,
)


def _as_written(tokens: tuple[Token, ...]) -> list[str]:
    """Tokens as an HSD line writes them: ``513A``, ``513d``, ``315.1C``."""
    written = []
    for position, state in tokens:
        if state.startswith(INSERTED):
            written.append(f"{position}.1{state[1:]}")
        else:
            written.append(f"{position}{'d' if state == DELETED else state}")
    return written


def _unknown(profile: AlleleProfile, classifier: Classifier) -> list[int]:
    """The positions the line deletes, and the anchors it inserts bases after, where the
    tree has no such state; none for most lines."""
    deleted = profile.metadata.get(DELETED_KEY, ())
    if not deleted and not profile.insertions:
        return []
    tree = classifier.spellings()
    unknown = [position for position in deleted if not tree.knows((position, DELETED))]
    unknown += [
        anchor
        for anchor, bases in profile.insertions.items()
        if not tree.knows((anchor, INSERTED + bases))
    ]
    return unknown


def unaligned_indels(profile: AlleleProfile, classifier: Classifier) -> tuple[Respelling, ...]:
    """Each place of an HSD sample's line where it reads an insertion or deletion that the
    tree writes another way for the same bases (``evehap.core.unaligned.respelling``), in
    position order. The profile is the reader's; it is not changed."""
    unknown = _unknown(profile, classifier)
    if not unknown or profile.deletion_placements:
        return ()
    tree = classifier.spellings()
    reference = rcrs_sequence()
    read = classifier.read_in_tree_notation(profile)
    found = []
    for window in windows(unknown, len(reference)):
        shown = shown_in(read, *window, reference)
        if shown is None:
            continue
        sample = tokens_of(shown)
        if all(tree.knows(token) for token in sample if is_indel(token)):
            continue
        key = (*window, sample)
        if key not in tree.answers:
            tree.answers[key] = respelling(shown, window, tree, reference)
        answer = tree.answers[key]
        if answer is not None:
            found.append(answer)
    return tuple(found)


def unaligned_notes(
    file_path: str, profile: AlleleProfile, classifier: Classifier
) -> tuple[str, ...]:
    """The sentence of HSD_UNALIGNED_INDEL for each such place of the sample's line, naming
    what was read and what the tree writes; none for a line that has none."""
    notes = []
    for found in unaligned_indels(profile, classifier):
        tree = " ".join(_as_written(found.tree))
        effect = NOT_LEFT_OUT.format(tree=tree)
        if found.unmatched:
            effect = UNMATCHED.format(states=" ".join(_as_written(found.unmatched)))
        sentence = said(UNALIGNED, read=" ".join(_as_written(found.read)), tree=tree, effect=effect)
        notes.append(f"{file_path}: sample {profile.sample_id!r}: {sentence}")
    return tuple(notes)
