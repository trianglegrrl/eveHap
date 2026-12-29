# mypy: ignore-errors
# The script as it was run for the A34 proof, the BAM directory made an argument; not typed.
"""For moved samples that have a 30x BAM: reads spanning each deletion's region, with and
without a deletion there (TASKS.md A34).

    python bam30x_deletions.py BAM_DIR handcheck.tsv [CONTROL_SAMPLE ...] > bam30x_deletions.tsv
"""

import sys
from pathlib import Path

import pysam

B = Path(sys.argv[1])
REGIONS = {"9bp 8281-8289": (8270, 8296), "290-291": (283, 296), "106-111": (100, 116)}
rows = {
    line.split("\t")[0]: line.rstrip("\n").split("\t")
    for line in open(sys.argv[2])
    if line[:2] in ("HG", "NA")
}
names = [s for s in rows if (B / f"{s}.bam").exists()] + sys.argv[3:]
for s in names:
    bam = pysam.AlignmentFile(str(B / f"{s}.bam"))
    contig = next(c for c in bam.references if c in ("chrM", "MT", "M", "chrMT"))
    out = []
    for name, (lo, hi) in REGIONS.items():
        with_del = without = 0
        for read in bam.fetch(contig, lo, hi):
            if read.is_secondary or read.is_supplementary or read.mapping_quality < 20:
                continue
            if read.reference_start > lo - 5 or read.reference_end < hi + 5:
                continue  # must span the region with margin
            pos = read.reference_start
            has = False
            for op, n in read.cigartuples:
                if op == 2 and pos < hi and pos + n > lo:
                    has = True
                if op in (0, 2, 3, 7, 8):
                    pos += n
            with_del += has
            without += not has
        out.append(f"{name}: del {with_del} / no del {without}")
    tag = f"{rows[s][1]} -> {rows[s][2]}" if s in rows else "control"
    print(f"{s}\t{tag}\t" + "\t".join(out))
