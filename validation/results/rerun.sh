#!/usr/bin/env bash
# Re-run eveHap on all four data sets from the intermediates kept on the VM (inputs, slices,
# Haplogrep 3 outputs; see each data set's run.sh for how they were made), with the harness
# and eveHap at one commit. rerun.sh DATASET... (1kg-phase3 1kg-nygc nygc-vs-evehap hgdp
# aadr; nygc-vs-evehap needs 1kg-phase3 and 1kg-nygc first). Each input set is classified once
# per tree; a second comparison re-scores those calls (validation.rescore --expected).
set -euo pipefail
A=~/evehap/a-valid14
COMMIT=${COMMIT:?set COMMIT to the full commit sha}
SRC=$A/src-${COMMIT:0:7}
PY=$A/venv-${COMMIT:0:7}/bin/python
R=$A/results-${COMMIT:0:7}
WORKERS=14
# nygc-vs-evehap reads these (by default from this commit's run)
PHASE3=${PHASE3:-$R/1kg-phase3}
NYGC=${NYGC:-$R/1kg-nygc}
declare -A TREE=([rcrs]=evehap-bundled-rcrs@75fde97f82642daf1c7e619a643eaa94dd6b98ca
                 [rsrs]=evehap-bundled-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9)
# harness options first: anything after a -- in "$@" goes to classify
validate() { "$PY" -m validation.run_validation --workers $WORKERS --source-commit "$COMMIT" "$@"; }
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
    # Classified once per tree, against Haplogrep 3; nygc-vs-evehap re-scores those calls
    # against eveHap's FASTA calls once 1kg-phase3 has been re-run
    W=$A/work/1kg-nygc
    bams=(); while read -r s; do bams+=("$W/bams/$s.bam"); done < "$W/sliced"
    for t in rcrs rsrs; do
      validate "${bams[@]}" --expected "$W/haplogrep3.fasta.$t.txt" \
        --expected-source "Haplogrep 3.3.2 on the curated phase 3 FASTA of the same people, eveHap's bundled $t tree and weights: concordance, not accuracy" \
        --tree-type $t -o "$R/$dataset/bam.$t.vs-haplogrep3-fasta.json"
    done ;;
  nygc-vs-evehap)
    W=$A/work/1kg-nygc
    for t in rcrs rsrs; do
      "$PY" -c '
import json, sys
keep = set(open(sys.argv[2]).read().split())
print("SampleID\tHaplogroup")
for s in json.load(open(sys.argv[1]))["samples"]:
    if s["sample_id"] in keep:
        print(s["sample_id"] + "\t" + (s["haplogroup"] or ""))
' "$PHASE3/fasta.$t.json" "$W/sliced" > "$W/evehap.fasta.$t.${COMMIT:0:7}.tsv"
      "$PY" -m validation.rescore "$NYGC/bam.$t.vs-haplogrep3-fasta.json" --tree-type $t \
        --expected "$W/evehap.fasta.$t.${COMMIT:0:7}.tsv" --source-commit "$COMMIT" \
        --expected-source "eveHap ($PHASE3) on the curated phase 3 FASTA of the same people ($t): agreement of eveHap with itself across inputs" \
        -o "$R/$dataset/bam.$t.vs-evehap-fasta.json"
    done ;;
  hgdp)
    # Classified once per tree; rcrs is re-scored against Haplogrep 3's FASTA calls too
    W=$A/work/hgdp
    bams=(); while read -r s; do bams+=("$W/bams/$s.bam"); done < "$W/sliced"
    hg="bcftools 1.19 mpileup -q20 -Q20, call -m --ploidy 1, norm; consensus for FASTA"
    validate "${bams[@]}" --expected "$W/haplogrep3.vcf.rcrs.txt" \
      --expected-source "Haplogrep 3.3.2 on a vcf made from the same BAMs ($hg), eveHap's bundled rcrs tree and weights: concordance, not accuracy" \
      --tree-type rcrs -o "$R/$dataset/bam.rcrs.vs-haplogrep3-vcf.json"
    "$PY" -m validation.rescore "$R/$dataset/bam.rcrs.vs-haplogrep3-vcf.json" --tree-type rcrs \
      --expected "$W/haplogrep3.fasta.rcrs.txt" --source-commit "$COMMIT" \
      --expected-source "Haplogrep 3.3.2 on a fasta made from the same BAMs ($hg), eveHap's bundled rcrs tree and weights: concordance, not accuracy" \
      -o "$R/$dataset/bam.rcrs.vs-haplogrep3-fasta.json"
    validate "${bams[@]}" --expected "$W/haplogrep3.fasta.rsrs.txt" \
      --expected-source "Haplogrep 3.3.2 on a fasta made from the same BAMs ($hg), eveHap's bundled rsrs tree and weights: concordance, not accuracy" \
      --tree-type rsrs -o "$R/$dataset/bam.rsrs.vs-haplogrep3-fasta.json" ;;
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
