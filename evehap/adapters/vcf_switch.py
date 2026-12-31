"""Which of the two VCF readers a ``VCFAdapter`` uses (TASKS.md R17).

The fast reader does not visit a sample's cell that says only "reference" (``0`` in a
record whose FORMAT is ``GT`` alone): what the visit would have done is worked out once a
sample when the records are read (``evehap.adapters.vcf_cells``). The reference reader is
the one it replaced, which visits every cell of every record. It is kept until the fast
one is proved and reviewed, so that the two can be compared on any input
(``evehap.adapters.vcf_engines``), and is then removed in a commit of its own
(``docs/design/rust-core.md``, "Two implementations").
"""

import os

#: The reader that does not visit a plain reference cell: the default
FAST = "fast"
#: The reader the fast one is held to
REFERENCE = "reference"
ENGINES = (FAST, REFERENCE)
#: Environment variable that selects the reader of the adapters made after it is set. An
#: internal switch for the tests and the proof, not an option of the command
ENGINE_ENV = "EVEHAP_VCF"


def default_engine() -> str:
    """The reader a new ``VCFAdapter`` takes: ``$EVEHAP_VCF``, else the fast one. The
    variable set to nothing is the variable not set.

    Raises:
        ValueError: If the variable names something that is no reader
    """
    engine = os.environ.get(ENGINE_ENV) or FAST
    if engine not in ENGINES:
        raise ValueError(f"{ENGINE_ENV} must be {FAST} or {REFERENCE}, not {engine!r}")
    return engine
