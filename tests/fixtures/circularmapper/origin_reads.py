"""Write the reads across the origin added to the fixture's own reads: 10 error-free
60-base reads of rCRS starting at 16521, 16525, ..., 16557 (1-based), each running
across 16569 into 1. ERR1341839's 30 reads have none there."""

import sys

reference = "".join(line.strip() for line in open(sys.argv[1]) if not line.startswith(">"))
circular = reference + reference
for k, start in enumerate(range(len(reference) - 49, len(reference) - 9, 4)):
    bases = circular[start : start + 60]
    sys.stdout.write(f"@origin_{k}\n{bases}\n+\n{'I' * len(bases)}\n")
