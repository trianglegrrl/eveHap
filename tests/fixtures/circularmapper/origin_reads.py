"""Write the synthetic reads added to the fixture's own reads (ERR1341839's 30 reads have
none near the origin), all error-free 60-base reads of the sample's sequence as its call
gives it (L3'4'6 on the bundled rcrs tree: rCRS with 73G, 182T and 263G, the tree's
states for that node within 1-500 and 16521-16569):

- 10 across the origin, starting at 16521, 16525, ..., 16557 (1-based) and running
  across 16569 into 1;
- 12 wholly inside 1-500, starting at 1, 41, ..., 441: on the elongated reference they
  have two equal hits (1-500 and 16570-17069), so bwa writes them at mapping quality 0;
- 4 across 500/501, starting at 451, 461, 471, 481: the elongated copy ends at 500, so
  they have one hit.
"""

import sys

#: The sample's states near the origin (1-based position: base)
SAMPLE = {73: "G", 182: "T", 263: "G"}

reference = "".join(line.strip() for line in open(sys.argv[1]) if not line.startswith(">"))
sample = "".join(SAMPLE.get(position, base) for position, base in enumerate(reference, 1))
circular = sample + sample
starts = {
    "origin": range(len(reference) - 49, len(reference) - 9, 4),
    "inside": range(0, 450, 40),
    "edge": range(450, 490, 10),
}
for kind, positions in starts.items():
    for k, start in enumerate(positions):
        bases = circular[start : start + 60]
        sys.stdout.write(f"@{kind}_{k}\n{bases}\n+\n{'I' * len(bases)}\n")
