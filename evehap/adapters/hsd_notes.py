"""What an HSD sample's row says on stderr about its line (TASKS.md M7, B23)."""

import dataclasses

from evehap.adapters.base import SampleProfile
from evehap.core.profile import MTDNA_LENGTH

#: Profile metadata key: the polymorphisms skipped with HSD_SKIPPED_POLYS, as written
SKIPPED_POLYS_KEY = "hsd_skipped_polys"
#: Profile metadata key: why each skipped polymorphism that can be parsed was refused
SKIPPED_REASONS_KEY = "hsd_skipped_reasons"
#: How many skipped polymorphisms a note names before "and N more"
SKIPPED_SHOWN = 5


def with_skipped_note(file_path: str, sample: SampleProfile) -> SampleProfile:
    """``sample`` with a note naming the polymorphisms its line skipped, if any: the row's
    HSD_SKIPPED_POLYS says some were, the note says which, and why for a token that can be
    parsed and is refused all the same (TASKS.md M7, B23)."""
    if sample.profile is None:
        return sample
    skipped = sample.profile.metadata.get(SKIPPED_POLYS_KEY, ())
    if not skipped:
        return sample
    reasons = sample.profile.metadata.get(SKIPPED_REASONS_KEY, {})
    shown = ", ".join(
        f"{poly!r} ({reasons[poly]})" if poly in reasons else repr(poly)
        for poly in skipped[:SKIPPED_SHOWN]
    )
    more = len(skipped) - SKIPPED_SHOWN
    if more > 0:
        shown += f" and {more} more"
    note = (
        f"{file_path}: sample {sample.sample_id!r}: skipped HSD polymorphisms that cannot be "
        f"read or lie outside 1-{MTDNA_LENGTH}: {shown}; write each as 16519C, 315.1C or "
        "8281-8289d"
    )
    return dataclasses.replace(sample, notes=sample.notes + (note,))
