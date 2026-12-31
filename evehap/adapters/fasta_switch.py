"""Which of the two FASTA readers a ``FASTAAdapter`` uses (TASKS.md R13).

The fast reader shares the reference's observations between records and looks only at the
columns where a record differs from the reference (``evehap.adapters.fasta_profile``). The
reference reader is the one it replaced, which makes an observation for every position of
every record. It is kept until the fast one is proved and reviewed, so that the two can be
compared on any input (``evehap.adapters.fasta_engines``), and is then removed in a commit
of its own (``docs/design/rust-core.md``, "Two implementations").
"""

import os

#: The reader that shares the reference's observations: the default
FAST = "fast"
#: The reader the fast one is held to
REFERENCE = "reference"
ENGINES = (FAST, REFERENCE)
#: Environment variable that selects the reader of the adapters made after it is set. An
#: internal switch for the tests and the proof, not an option of the command
ENGINE_ENV = "EVEHAP_FASTA"


def default_engine() -> str:
    """The reader a new ``FASTAAdapter`` takes: ``$EVEHAP_FASTA``, else the fast one. The
    variable set to nothing is the variable not set.

    Raises:
        ValueError: If the variable names something that is no reader
    """
    engine = os.environ.get(ENGINE_ENV) or FAST
    if engine not in ENGINES:
        raise ValueError(f"{ENGINE_ENV} must be {FAST} or {REFERENCE}, not {engine!r}")
    return engine
