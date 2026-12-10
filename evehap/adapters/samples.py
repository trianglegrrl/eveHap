"""Which samples of a multi-sample file to classify (TASKS.md B3).

VCF, HSD and FASTA files hold several samples. Every sample is classified, in file order,
unless ``--sample-id`` names one; an id the file does not have fails the file. A sample
whose id occurs more than once is not classified: its rows could not be told apart.
"""

from collections import Counter
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, NamedTuple, Optional

from evehap.adapters.base import SampleProfile
from evehap.debug import REPORT_HINT, echo_traceback
from evehap.errors import InputError

if TYPE_CHECKING:
    from evehap.core.profile import AlleleProfile

# How many of a file's sample ids to quote in an error message
SAMPLES_SHOWN_IN_ERRORS = 5

#: What a bad input raises: an eveHap refusal (InputError), or text that is not UTF-8;
#: its message is the reason, said as it is. Anything else raised while a sample is read
#: or classified, a plain ValueError included, is a bug in eveHap (see describe_error)
INPUT_ERRORS = (InputError, UnicodeDecodeError)

#: The start of the reason given for an exception that is not INPUT_ERRORS
UNEXPECTED_ERROR = "unexpected error"


def describe_error(error: Exception, input_errors: tuple = INPUT_ERRORS) -> str:
    """Why a sample or file failed: the message of an ``input_errors`` exception; for
    any other, "unexpected error <Type>: <message>", so that a bug is not taken for a bad
    input (TASKS.md B3). Every caught error is described here, so its traceback goes to
    stderr here under ``evehap --debug`` (TASKS.md B12)."""
    echo_traceback(error)
    if isinstance(error, input_errors):
        return str(error) or type(error).__name__
    return f"{UNEXPECTED_ERROR} {type(error).__name__}: {error} ({REPORT_HINT})"


def read_sample(sample_id: str, read: Callable[[], "AlleleProfile"]) -> SampleProfile:
    """The sample's profile from ``read()``, or the failed sample if it raises.

    Every Exception is caught here, one sample at a time, so that a sample that fails
    does not stop the file: the samples after it are still read (TASKS.md B3). The
    reason says whether it was a bad input or a bug (``describe_error``).
    KeyboardInterrupt and SystemExit are not caught.
    """
    try:
        return SampleProfile(sample_id, read())
    except Exception as e:  # per sample: the row names the type unless it is a bad input
        return SampleProfile(sample_id, error=describe_error(e))


class SelectedSample(NamedTuple):
    """One sample to report: its place among the file's samples, its id, and why it
    cannot be classified (None if it can)."""

    file_index: int
    sample_id: str
    error: Optional[str]


def select_samples(
    file_path: str, sample_ids: Sequence[str], wanted: Optional[str], expected: str = ""
) -> list[SelectedSample]:
    """The samples to report from a file holding ``sample_ids``, in file order: all of
    them, or the one named ``wanted``. A duplicated id carries an error instead of being
    classified. ``expected`` says how the format names a sample, for a file with none.

    Raises:
        ValueError: If the file has no samples, or none with the id ``wanted``
    """
    if not sample_ids:
        raise InputError(f"No samples found in {file_path}" + (f": {expected}" if expected else ""))
    if wanted is not None and wanted not in sample_ids:
        shown = list(sample_ids[:SAMPLES_SHOWN_IN_ERRORS])
        more = ", ..." if len(sample_ids) > SAMPLES_SHOWN_IN_ERRORS else ""
        raise InputError(
            f"Sample {wanted!r} not found in {file_path}; its {len(sample_ids)} "
            f"sample(s) are {shown}{more}; give one of them to --sample-id, or leave "
            "--sample-id out to classify every sample"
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
        "these samples is classified; give each sample its own id"
    )
