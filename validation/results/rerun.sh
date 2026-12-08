#!/usr/bin/env bash
# Re-run eveHap on all four data sets from the intermediates kept on the VM (inputs, slices,
# Haplogrep 3 outputs; see each data set's run.sh for how they were made), with the harness
# and eveHap at one commit. rerun.sh DATASET... (1kg-phase3 1kg-nygc hgdp aadr)
set -euo pipefail
A=~/evehap/a-valid14
COMMIT=${COMMIT:?set COMMIT to the full commit sha}
SRC=$A/src-${COMMIT:0:7}
PY=$A/venv-${COMMIT:0:7}/bin/python
R=$A/results-${COMMIT:0:7}
WORKERS=14
declare -A TREE=([rcrs]=evehap-bundled-rcrs@75fde97f82642daf1c7e619a643eaa94dd6b98ca
                 [rsrs]=evehap-bundled-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9)
validate() { "$PY" -m validation.run_validation "$@" --workers $WORKERS --source-commit "$COMMIT"; }
cd "$SRC"

for dataset in "$@"; do
  mkdir -p "$R/$dataset"
  echo "$dataset $(date -u +%FT%TZ)"
  case $dataset in
  1kg-phase3)
    W=$A/work/1kg-phase3
    for t in rcrs rsrs; do
      validate "$W"/vcf/part.*.vcf.gz --expected "$W/haplogrep3.vcf.$t.txt" \
        --expected-source "Haplogrep 3.3.2 on the same vcf, tree ${TREE[$t]} (eveHap's bundled $t tree and weights): concordance, not accuracy" \
        --tree-type $t -o "$R/$dataset/vcf.$t.json" -- --include-filtered
      validate "$W"/fasta/part.*.fasta --expected "$W/haplogrep3.fasta.$t.txt" \
        --expected-source "Haplogrep 3.3.2 on the same fasta, tree ${TREE[$t]} (eveHap's bundled $t tree and weights): concordance, not accuracy" \
        --tree-type $t -o "$R/$dataset/fasta.$t.json"
    done ;;
  1kg-nygc)
    W=$A/work/1kg-nygc
    bams=(); while read -r s; do bams+=("$W/bams/$s.bam"); done < "$W/sliced"
    for t in rcrs rsrs; do
      "$PY" -c '
import json, sys
keep = set(open(sys.argv[2]).read().split())
print("SampleID\tHaplogroup")
for s in json.load(open(sys.argv[1]))["samples"]:
    if s["sample_id"] in keep:
        print(s["sample_id"] + "\t" + (s["haplogroup"] or ""))
' "$R/1kg-phase3/fasta.$t.json" "$W/sliced" > "$W/evehap.fasta.$t.${COMMIT:0:7}.tsv"
      validate "${bams[@]}" --expected "$W/haplogrep3.fasta.$t.txt" \
        --expected-source "Haplogrep 3.3.2 on the curated phase 3 FASTA of the same people, eveHap's bundled $t tree and weights: concordance, not accuracy" \
        --tree-type $t -o "$R/$dataset/bam.$t.vs-haplogrep3-fasta.json"
      validate "${bams[@]}" --expected "$W/evehap.fasta.$t.${COMMIT:0:7}.tsv" \
        --expected-source "eveHap ${COMMIT:0:7} on the curated phase 3 FASTA of the same people ($t): agreement of eveHap with itself across inputs" \
        --tree-type $t -o "$R/$dataset/bam.$t.vs-evehap-fasta.json"
    done ;;
  hgdp)
    W=$A/work/hgdp
    bams=(); while read -r s; do bams+=("$W/bams/$s.bam"); done < "$W/sliced"
    for pair in vcf:rcrs fasta:rcrs fasta:rsrs; do
      f=${pair%%:*} t=${pair#*:}
      validate "${bams[@]}" --expected "$W/haplogrep3.$f.$t.txt" \
        --expected-source "Haplogrep 3.3.2 on a $f made from the same BAMs (bcftools 1.19 mpileup -q20 -Q20, call -m --ploidy 1, norm; consensus for FASTA), eveHap's bundled $t tree and weights: concordance, not accuracy" \
        --tree-type $t -o "$R/$dataset/bam.$t.vs-haplogrep3-$f.json"
    done ;;
  aadr)
    W=$A/work/aadr
    # eveHap names a BAM's sample by its single read-group SM, else by the file name: key the
    # expected file by that name, with the AADR Individual ID beside it
    "$PY" -c '
import csv, sys
from pathlib import Path
import pysam
from evehap.adapters.bam import _sample_id
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["SampleID", "Haplogroup", "LibraryKind", "LibraryType", "Individual"])
for r in rows:
    bam = Path(sys.argv[2]) / (r["SampleID"] + ".bam")
    with pysam.AlignmentFile(str(bam), "rb") as f:
        name = _sample_id(bam, f.header.to_dict())
    w.writerow([name, r["Haplogroup"], r["LibraryKind"], r["LibraryType"], r["SampleID"]])
' "$W/expected.tsv" "$W/bams" > "$W/expected.${COMMIT:0:7}.tsv"
    all=(); ss=(); ds=()
    while IFS=$'\t' read -r _ _ kind _ individual; do
      [ "$individual" = Individual ] && continue
      all+=("$W/bams/$individual.bam")
      if [ "$kind" = ss ]; then ss+=("$W/bams/$individual.bam"); else ds+=("$W/bams/$individual.bam"); fi
    done < "$W/expected.${COMMIT:0:7}.tsv"
    # each damage-filter run is scored against its own libraries only
    awk -F'\t' 'NR==1 || $3!="ss"' "$W/expected.${COMMIT:0:7}.tsv" > "$W/expected.${COMMIT:0:7}.ds.tsv"
    awk -F'\t' 'NR==1 || $3=="ss"' "$W/expected.${COMMIT:0:7}.tsv" > "$W/expected.${COMMIT:0:7}.ss.tsv"
    SOURCE="AADR v66.p1 (Dataverse doi:10.7910/DVN/FFIDCW) column 'mtDNA haplogroup if >2x or published': published or automatically called haplogroups, mostly in PhyloTree Build 17 names; agreement, not accuracy"
    for t in rsrs rcrs; do
      validate "${all[@]}" --expected "$W/expected.${COMMIT:0:7}.tsv" --expected-source "$SOURCE" \
        --tree-type $t -o "$R/$dataset/bam.$t.json"
      validate "${ds[@]}" --expected "$W/expected.${COMMIT:0:7}.ds.tsv" --expected-source "$SOURCE" \
        --tree-type $t -o "$R/$dataset/bam.$t.damage-filter.ds.json" -- --damage-filter --library-type double-stranded
      validate "${ss[@]}" --expected "$W/expected.${COMMIT:0:7}.ss.tsv" --expected-source "$SOURCE" \
        --tree-type $t -o "$R/$dataset/bam.$t.damage-filter.ss.json" -- --damage-filter --library-type single-stranded
    done ;;
  esac
done
echo DONE
