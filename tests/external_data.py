"""Where the optional data kept outside the repository is, and whether it can be read.

The integration tests can use real data sets (1000 Genomes VCF, HGDP and AADR BAMs) kept in a
``data`` directory beside the repository, and Haplogrep3 on ``PATH``. When they are absent or
cannot be read, the tests that need them skip with a reason. No test names a fixed path in a
home directory: on a shared machine that is another user's.
"""

import os
import shutil
from pathlib import Path

EVEHAP_ROOT = Path(__file__).parent.parent
EXTERNAL_DATA_DIR = EVEHAP_ROOT.parent / "data"
ONEKG_VCF = EXTERNAL_DATA_DIR / "raw" / "1kg_chrMT.vcf.gz"
HGDP_BAM_DIR = EXTERNAL_DATA_DIR / "hgdp" / "bams"
HAPLOGREP3_CMD = shutil.which("haplogrep3")


def readable(path: Path) -> bool:
    """Whether ``path`` exists and can be read; never raises (PermissionError included)."""
    try:
        if path.is_dir():
            next(path.iterdir(), None)
            return True
        return path.is_file() and os.access(path, os.R_OK)
    except OSError:
        return False


#: The pinned mitoLeaf tree (``evehap download``) and a FASTA of the public GenBank records
#: of TASKS.md A35 and A37, named by accession and version
#: (``validation/results/a35/README.md`` says how each is fetched)
MITOLEAF_TREE = EXTERNAL_DATA_DIR / "mitoleaf" / "mitoleaf_tree.json"
A35_RECORDS = EXTERNAL_DATA_DIR / "mitoleaf" / "a35_records.fasta"

#: The data directory of the person running the suite, as the environment named it when
#: the tests were collected (every test then gets an empty one of its own,
#: ``conftest._own_data_directory``): where ``evehap download`` put the pinned mitoLeaf tree
#: and mitoLEAF's motif table, for the tests that read the whole tree (TASKS.md A43). Not
#: in the repository: the tests that need them skip where they are absent
_DATA_DIR = os.environ.get("EVEHAP_DATA_DIR")
PINNED_MITOLEAF_TREE = Path(_DATA_DIR) / "mitoleaf_tree.json" if _DATA_DIR else MITOLEAF_TREE
PINNED_MITOLEAF_MOTIFS = PINNED_MITOLEAF_TREE.with_name("mitoleaf_motifs.json")
