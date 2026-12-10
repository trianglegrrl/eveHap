"""Every error eveHap prints for a user, and the command line that triggers it (TASKS.md M7).

Each trigger builds its input in a temporary directory and returns the ``evehap`` arguments
that fail. ``tests/test_error_guidance.py`` runs each and checks that the message names the
file, the line or record where one exists, what was expected and the option or command
that fixes it, and that the exit code is the one documented. An error that gives no fix
says why in ``no_fix``, so the gaps are listed here. A new error gets a trigger in its area's module.
"""

from __future__ import annotations

from tests.error_triggers.bam import BAM_TRIGGERS
from tests.error_triggers.base import Trigger
from tests.error_triggers.fasta import FASTA_TRIGGERS
from tests.error_triggers.hsd import HSD_TRIGGERS
from tests.error_triggers.microarray import ARRAY_TRIGGERS
from tests.error_triggers.options import OPTION_TRIGGERS
from tests.error_triggers.trees import TREE_TRIGGERS
from tests.error_triggers.vcf import VCF_TRIGGERS

__all__ = ["TRIGGERS", "Trigger"]

TRIGGERS = (
    OPTION_TRIGGERS
    + TREE_TRIGGERS
    + VCF_TRIGGERS
    + BAM_TRIGGERS
    + FASTA_TRIGGERS
    + HSD_TRIGGERS
    + ARRAY_TRIGGERS
)
