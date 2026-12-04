"""Which samples of a multi-sample file to classify (TASKS.md B3).

VCF, HSD and FASTA files hold several samples. Every sample is classified, in file order,
unless ``--sample-id`` names one; an id the file does not have fails the file. A sample
whose id occurs more than once is not classified: its rows could not be told apart.
"""

from collections import Counter
from typing import List, NamedTuple, Optional, Sequence

# How many of a file's sample ids to quote in an error message
SAMPLES_SHOWN_IN_ERRORS = 5


class SelectedSample(NamedTuple):
    """One sample to report: its place among the file's samples, its id, and why it
    cannot be classified (None if it can)."""

    file_index: int
    sample_id: str
    error: Optional[str]


def select_samples(
    file_path: str, sample_ids: Sequence[str], wanted: Optional[str]
) -> List[SelectedSample]:
    """The samples to report from a file holding ``sample_ids``, in file order: all of
    them, or the one named ``wanted``. A duplicated id carries an error instead of being
    classified.

    Raises:
        ValueError: If the file has no samples, or none with the id ``wanted``
    """
    if not sample_ids:
        raise ValueError(f"No samples found in {file_path}")
    if wanted is not None and wanted not in sample_ids:
        shown = list(sample_ids[:SAMPLES_SHOWN_IN_ERRORS])
        more = ", ..." if len(sample_ids) > SAMPLES_SHOWN_IN_ERRORS else ""
        raise ValueError(
            f"Sample {wanted!r} not found in {file_path}; its {len(sample_ids)} "
            f"sample(s) are {shown}{more}"
        )
    counts = Counter(sample_ids)
    return [
        SelectedSample(file_index, sample_id, _duplicate_error(counts[sample_id]))
        for file_index, sample_id in enumerate(sample_ids)
        if wanted is None or sample_id == wanted
    ]


def _duplicate_error(count: int) -> Optional[str]:
    """Why a sample whose id occurs ``count`` times in its file is not classified."""
    if count == 1:
        return None
    return (
        f"the id appears {count} times in the file; ids must be unique, so none of "
        "these samples is classified"
    )
