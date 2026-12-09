#!/usr/bin/env bash
# DEVIATIONS.md D5: Haplogrep 3.3.2 on the RSRS tree with its back mutations in same-letter form.
# Run on the VM popmix-fast on 2026-12-09, with the Haplogrep 3, JRE and tree installed for
# the C3 run (../run.sh) and the same ungapped FASTA (sha256 6df01302...). These are the
# commands tidied: the run read a copy of that FASTA, and wrote the tree with a draft of
# rewrite_back_mutations.py whose output is byte-identical to this one's (same sha256).
set -euo pipefail
A=~/evehap/a-valid14
B=~/evehap/b-golden
SRC=$B/src   # git archive of eveHap at 59bfd1f
OUT=$(cd "$(dirname "$0")" && pwd)   # this directory: the committed files are written here
FASTA=$A/work/1kg-phase3/chrMT_sequences_2534.20160505.ungapped.fasta
export PATH=$A/tools/jdk-21.0.13.1+2-jre/bin:$PATH

# The rewritten tree: 342 polys rewritten; sha256 of the result
# ec9531c7a6e321c2af0d3ad2c27fe25a8c82807955cbb24947eb4a2a247bcaa7
python3 "$OUT/rewrite_back_mutations.py" "$SRC/evehap/data/phylotree/tree-rsrs.xml" \
  "$SRC/evehap/data/reference/RSRS.fasta" "$B/tree-rsrs-same-letter.xml"

# A copy of the installed tree with that tree.xml and its own id, and a copy of Haplogrep 3
# whose haplogrep3.yaml lists it (the C3 install is left as it was)
cp -r "$A/tools/haplogrep3" "$B/hg3"
cp -r "$A/tools/tree-evehap-rsrs" "$B/tree-same-letter-rsrs"
cp "$B/tree-rsrs-same-letter.xml" "$B/tree-same-letter-rsrs/tree.xml"
sed -i 's/^id: evehap-bundled-rsrs/id: experiment-same-letter-rsrs/' "$B/tree-same-letter-rsrs/tree.yaml"
sed -i "s#- ../tree-evehap-rsrs/tree.yaml#- $A/tools/tree-evehap-rsrs/tree.yaml\n- ../tree-same-letter-rsrs/tree.yaml#" \
  "$B/hg3/haplogrep3.yaml"

cd "$B/hg3"
# The rewritten tree, one call per sample (no --hits): every row is rank 1
java -Xmx8G -jar haplogrep3.jar classify \
  --tree experiment-same-letter-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9 \
  --in "$FASTA" --out "$B/hg.rsrs.same-letter.txt" --extend-report
cut -f1-5 "$B/hg.rsrs.same-letter.txt" > "$OUT/haplogrep3.fasta.rsrs-same-letter.txt"

# The bundled tree, extended report, three hits per sample (--hits=3); its rank-1 calls equal
# ../haplogrep3.fasta.rsrs.txt for all 2,534 samples
java -Xmx8G -jar haplogrep3.jar classify \
  --tree evehap-bundled-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9 \
  --in "$FASTA" --out "$B/hg.rsrs.txt" --extend-report --hits=3

# not-found.rsrs.tsv: from rank-1 rows only, how many calls list each poly in Not_Found_Polys,
# for the polys among the ten most listed on either tree, most listed on the bundled tree first
python3 - "$B/hg.rsrs.txt" "$B/hg.rsrs.same-letter.txt" "$OUT/not-found.rsrs.tsv" <<'PY'
import collections, csv, sys
counts = []
for path in sys.argv[1:3]:
    c = collections.Counter()
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["Rank"] == "1":
                c.update(row["Not_Found_Polys"].split())
    counts.append(c)
stock, same = counts
polys = {p for c in counts for p, _ in c.most_common(10)}
with open(sys.argv[3], "w") as out:
    out.write("poly\tcalls_listing_it_not_found_stock_tree\t"
              "calls_listing_it_not_found_same_letter_tree\n")
    for p in sorted(polys, key=lambda p: (-stock[p], p)):
        out.write(f"{p}\t{stock[p]}\t{same[p]}\n")
PY
