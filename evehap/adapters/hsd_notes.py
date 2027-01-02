"""What an HSD sample's row says on stderr about its line (TASKS.md M7, B23)."""

import dataclasses

from evehap.adapters.base import SampleProfile
from evehap.adapters.hsd_guidance import ONCE_A_FILE, TWO_AT_PLACEHOLDER, TWO_BASES, said
from evehap.core.polys import DELETED
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation

#: Profile metadata key: the polymorphisms skipped with HSD_SKIPPED_POLYS, as written
SKIPPED_POLYS_KEY = "hsd_skipped_polys"
#: Profile metadata key: why each skipped polymorphism that can be parsed was refused
SKIPPED_REASONS_KEY = "hsd_skipped_reasons"
#: Profile metadata key: the tokens of each position written with two different states
TWO_TOKENS_KEY = "hsd_two_tokens"
#: Profile metadata key: the positions the line deletes, as read, if it deletes any
DELETED_KEY = "hsd_deleted"
#: How many skipped polymorphisms, or positions written twice, a note names before
#: "and N more"
SKIPPED_SHOWN = 5
#: The rCRS's placeholder position: it has no base, and nothing written there is read
PLACEHOLDER = 3107


def tokens_of(found: AlleleObservation) -> str:
    """The states a position holds as HSD tokens, in the order they are held, which is the
    same whatever the order they were written in: ``152C 152T``."""
    states = (found.major_allele, *found.other_states)
    return " ".join(f"{found.position}{'d' if s == DELETED else s}" for s in states)


def record_deleted(metadata: dict, variants: dict[int, AlleleObservation]) -> None:
    """The positions ``variants`` deletes and nothing else is written at, in ``metadata``:
    what is looked at for an indel the tree writes another way
    (``evehap.adapters.hsd_unaligned``), without reading the whole profile again."""
    deleted = tuple(
        position
        for position, found in variants.items()
        # asked of the alleles first: most positions delete nothing, and their major
        # allele is not worked out here for them
        if DELETED in found.alleles and found.major_allele == DELETED and not found.other_states
    )
    if deleted:
        metadata[DELETED_KEY] = deleted


def _shown(items: tuple[str, ...]) -> str:
    """The first SKIPPED_SHOWN of ``items`` and how many more there are."""
    shown = ", ".join(items[:SKIPPED_SHOWN])
    more = len(items) - SKIPPED_SHOWN
    return f"{shown} and {more} more" if more > 0 else shown


def _two_tokens_note(file_path: str, sample_id: str, metadata: dict) -> tuple[str, ...]:
    """The sentence of HSD_TWO_BASES for a sample whose line writes two different tokens
    at a position, naming them: nothing else in the output says where (TASKS.md B23)."""
    written = metadata.get(TWO_TOKENS_KEY, ())
    # at 3107 both tokens are dropped, so the sentence of the code would be false there
    unread = tuple(tokens for tokens in written if tokens.startswith(f"{PLACEHOLDER}"))
    kept = tuple(tokens for tokens in written if tokens not in unread)
    sentences = [said(TWO_BASES, tokens=_shown(kept))] if kept else []
    sentences += [said(TWO_AT_PLACEHOLDER, tokens=unread[0])] if unread else []
    return tuple(f"{file_path}: sample {sample_id!r}: {sentence}" for sentence in sentences)


def _skipped_note(file_path: str, sample_id: str, metadata: dict) -> tuple[str, ...]:
    """A note naming the polymorphisms the sample's line skipped, if any: the row's
    HSD_SKIPPED_POLYS says some were, the note says which, and why for a token that can be
    parsed and is refused all the same (TASKS.md M7, B23)."""
    skipped = metadata.get(SKIPPED_POLYS_KEY, ())
    if not skipped:
        return ()
    reasons = metadata.get(SKIPPED_REASONS_KEY, {})
    named = tuple(
        f"{poly!r} ({reasons[poly]})" if poly in reasons else repr(poly) for poly in skipped
    )
    return (
        f"{file_path}: sample {sample_id!r}: skipped HSD polymorphisms that cannot be "
        f"read or lie outside 1-{MTDNA_LENGTH}: {_shown(named)}; write each as 16519C, 315.1C "
        "or 8281-8289d",
    )


def _file_notes(file_path: str, warnings: list[str]) -> tuple[str, ...]:
    """The sentence of each of the row's codes that is said once for the file: the same
    words for every sample, so the run prints them once (``inputs._warn_once``)."""
    return tuple(f"{file_path}: {said(code)}" for code in ONCE_A_FILE if code in warnings)


def with_notes(file_path: str, sample: SampleProfile) -> SampleProfile:
    """``sample`` with what its line earns on stderr: the sentences of its notation codes,
    the one for two tokens at one position, and the note of its skipped polymorphisms."""
    if sample.profile is None:
        return sample
    metadata = sample.profile.metadata
    notes = _file_notes(file_path, sample.profile.input_warnings)
    notes += _two_tokens_note(file_path, sample.sample_id, metadata)
    notes += _skipped_note(file_path, sample.sample_id, metadata)
    return dataclasses.replace(sample, notes=sample.notes + notes) if notes else sample
