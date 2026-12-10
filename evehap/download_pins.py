"""What ``evehap download`` fetches, pinned to a sha256 and a size, and how a file is checked
against its pin (TASKS.md I1).

The run that classifies checks a downloaded mitoLeaf tree against its pin
(``evehap.run._warn_if_not_pinned``), so these live apart from the click command in
``evehap.downloads``, which re-exports them. Nothing here uses click or exits.
"""

import hashlib
from pathlib import Path
from typing import Any, Dict, Optional

BYTES_PER_MB = 1024 * 1024

#: Bytes read from the server at a time: the body goes to disk a piece at a time, so a
#: download never holds more than this in memory before the format check
READ_CHUNK_BYTES = 64 * 1024

#: Largest body each resource may be ("max_bytes" below), far above the file served
#: (tree 16 MB, motifs 1.6 MB, CSV 0.8 MB) and checked while it streams in: one limit of
#: 1 GiB for all let a 500 MB file through, and its format check, which reads the whole
#: body, took 1.76 GB of memory. A Content-Length above it
#: is refused before reading: http.client raised OverflowError for one too large for an
#: index. The tree's is twice the real file (at 64 MiB a dense tree
#: took 1.2 GB to check); its node count is capped too (``MAX_TREE_NODES``)
MAX_TREE_JSON_BYTES = 32 * BYTES_PER_MB
MAX_MOTIFS_JSON_BYTES = 16 * BYTES_PER_MB
MAX_CSV_BYTES = 16 * BYTES_PER_MB

#: The mitoLeaf commit every mitoLeaf file is downloaded from (2026-08-19), and the tree's
#: sha256 there
MITOLEAF_COMMIT = "25b60760d4a58e6f13172d4cf1b01c9750104d01"
MITOLEAF_TREE_SHA256 = "bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452"

#: The mitoLeaf files at MITOLEAF_COMMIT (``forensicgenomics.github.io/mitoLeaf`` serves
#: the ``docs/`` directory of the latest commit)
MITOLEAF_AT_COMMIT = (
    f"https://raw.githubusercontent.com/forensicgenomics/mitoLeaf/{MITOLEAF_COMMIT}/docs/data"
)

#: Where mitoLeaf serves its files today, as the latest commit has them
MITOLEAF_LIVE = "https://forensicgenomics.github.io/mitoLeaf/data"

# Download resources configuration. Each comes from an immutable URL ("url") and is
# checked against the sha256 and size of the file there ("sha256", "size"), read from a
# download of each (2026-12-09). "upstream" is where its source serves it today, which
# --check-updates compares with the pin. Note: 'filename' is relative to the download
# directory
DOWNLOAD_RESOURCES: Dict[str, Dict[str, Any]] = {
    # mitoLeaf phylotree data, at one commit. The tree there is the file eveHap's mitoLeaf
    # parser was written and measured against (TASKS.md A9; 6,409 nodes;
    # tests/fixtures/mitoleaf/README.md)
    "mitoleaf-tree": {
        "url": f"{MITOLEAF_AT_COMMIT}/tree.json",
        "upstream": f"{MITOLEAF_LIVE}/tree.json",
        "sha256": MITOLEAF_TREE_SHA256,
        "size": 16030855,
        "filename": "mitoleaf_tree.json",
        "category": "phylotree",
        "description": "Complete phylotree (JSON format, ~15MB)",
        "max_bytes": MAX_TREE_JSON_BYTES,
    },
    "mitoleaf-motifs": {
        "url": f"{MITOLEAF_AT_COMMIT}/hgmotifs.json",
        "upstream": f"{MITOLEAF_LIVE}/hgmotifs.json",
        "sha256": "9796a4832f5185b08da7a33438956c63136437f95b97e0362a20aeca028ffa6a",
        "size": 1605285,
        "filename": "mitoleaf_motifs.json",
        "category": "phylotree",
        "description": "Haplogroup defining mutations",
        "max_bytes": MAX_MOTIFS_JSON_BYTES,
    },
    "mitoleaf-representatives": {
        "url": f"{MITOLEAF_AT_COMMIT}/mito_representatives.csv",
        "upstream": f"{MITOLEAF_LIVE}/mito_representatives.csv",
        "sha256": "fecf024d2e41a57266d8c734dcbe0b5b1cc80032615cb333ae44073eff66307f",
        "size": 830331,
        "filename": "mitoleaf_representatives.csv",
        "category": "phylotree",
        "description": "Representative sequences per haplogroup",
        "max_bytes": MAX_CSV_BYTES,
    },
}


def file_sha256(path: Path) -> str:
    """The sha256 of the file at ``path``, read a piece at a time."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(READ_CHUNK_BYTES), b""):
            digest.update(piece)
    return digest.hexdigest()


def pinned_mismatch(path: Path, expected: Optional[str]) -> Optional[str]:
    """Why the file at ``path`` is not the pinned one (``expected`` sha256), or None if it
    is, or nothing is pinned. A file that cannot be read is not the pinned one."""
    if expected is None:
        return None
    try:
        found = file_sha256(path)
    except OSError as e:
        return f"it cannot be read: {e.strerror or e}"
    return None if found == expected else f"sha256 {found}, not {expected}"
