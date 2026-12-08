#!/usr/bin/env bash
# (d) chrM slices of the NYGC 30x CRAMs: eveHap on the BAMs against Haplogrep 3 and eveHap on the
# curated phase 3 FASTA of the same people (results/1kg-phase3).
set -euo pipefail
A=~/evehap/a-valid14
W=$A/work/1kg-nygc
P=$A/work/1kg-phase3
R=$A/results/1kg-nygc
SRC=$A/src-a4a6dff
COMMIT=a4a6dff49aadc2b56147a2ccd96b966f5d6eabca
mkdir -p "$R"
awk -F'\t' '$8=="ok"{print $1}' "$W/bams/slices.tsv" | sort -u > "$W/sliced"
bams=(); while read -r s; do bams+=("$W/bams/$s.bam"); done < "$W/sliced"
for t in rcrs rsrs; do
  # Expected files restricted to the sliced people: Haplogrep 3's and eveHap's FASTA calls
  awk -F'\t' 'NR==FNR{keep["\""$1"\""]=1; next} FNR==1 || ($1 in keep)' "$W/sliced" \
    "$P/haplogrep3.fasta.$t.txt" > "$W/haplogrep3.fasta.$t.txt"
  "$A/venv/bin/python" -c '
import json, sys
keep = set(open(sys.argv[2]).read().split())
print("SampleID\tHaplogroup")
for s in json.load(open(sys.argv[1]))["samples"]:
    if s["sample_id"] in keep:
        print(s["sample_id"] + "\t" + s["haplogroup"])
' "$A/results/1kg-phase3/fasta.$t.json" "$W/sliced" > "$W/evehap.fasta.$t.tsv"
done
cd "$SRC"
for t in rcrs rsrs; do
  echo "evehap bam $t vs haplogrep3 fasta $(date -u +%FT%TZ)"
  "$A/venv/bin/python" -m validation.run_validation "${bams[@]}" \
    --expected "$W/haplogrep3.fasta.$t.txt" \
    --expected-source "Haplogrep 3.3.2 on the curated phase 3 FASTA of the same people, eveHap's bundled $t tree and weights: concordance, not accuracy" \
    --tree-type $t --workers 14 --source-commit $COMMIT -o "$R/bam.$t.vs-haplogrep3-fasta.json"
  echo "evehap bam $t vs evehap fasta $(date -u +%FT%TZ)"
  "$A/venv/bin/python" -m validation.run_validation "${bams[@]}" \
    --expected "$W/evehap.fasta.$t.tsv" \
    --expected-source "eveHap a4a6dff on the curated phase 3 FASTA of the same people ($t): agreement of eveHap with itself across inputs" \
    --tree-type $t --workers 14 --source-commit $COMMIT -o "$R/bam.$t.vs-evehap-fasta.json"
done
echo DONE
