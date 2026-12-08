#!/usr/bin/env bash
# (a) 1000 Genomes phase 3 chrMT: Haplogrep 3 and eveHap on the VCF and the FASTA, rcrs and rsrs.
set -euo pipefail
A=~/evehap/a-valid14
D=$A/downloads/1kg-phase3
W=$A/work/1kg-phase3
R=$A/results/1kg-phase3
SRC=$A/src-a4a6dff
COMMIT=a4a6dff49aadc2b56147a2ccd96b966f5d6eabca
WORKERS=14
export PATH=$A/tools/jdk-21.0.13.1+2-jre/bin:$PATH
HG="java -Xmx10G -jar $A/tools/haplogrep3/haplogrep3.jar"
declare -A TREE=([rcrs]=evehap-bundled-rcrs@75fde97f82642daf1c7e619a643eaa94dd6b98ca
                 [rsrs]=evehap-bundled-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9)
mkdir -p "$W/vcf" "$W/fasta" "$R"
VCF=$D/ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz
FASTA=$W/chrMT_sequences_2534.20160505.ungapped.fasta
# The file is aligned to rCRS (16,569 columns, '-' for a deletion, CRLF line ends, a few
# lower-case bases). Haplogrep 3 refuses '-'; both tools get the same ungapped upper-case copy.
zcat "$D/chrMT_sequences_2534.20160505.fasta.gz" | tr -d '\r' \
  | awk '/^>/{print; next} {gsub(/-/, ""); print toupper($0)}' > "$FASTA"

# Shares for eveHap's workers: 14 sample subsets of the VCF, 14 chunks of the FASTA
bcftools query -l "$VCF" | split -n r/$WORKERS -d - "$W/vcf/samples."
for s in "$W"/vcf/samples.*; do
  bcftools view -S "$s" -Oz -o "$W/vcf/part.${s##*.}.vcf.gz" "$VCF"
done
awk -v n=$WORKERS -v out="$W/fasta/part." '/^>/{i++} {printf "%s\n", $0 > (out sprintf("%02d", (i-1)%n) ".fasta")}' "$FASTA"

cd "$A/tools/haplogrep3"
for t in rcrs rsrs; do
  echo "haplogrep3 $t $(date -u +%FT%TZ)"
  $HG classify --tree "${TREE[$t]}" --in "$VCF" --out "$W/haplogrep3.vcf.$t.txt"
  $HG classify --tree "${TREE[$t]}" --in "$FASTA" --out "$W/haplogrep3.fasta.$t.txt"
done

cd "$SRC"
for t in rcrs rsrs; do
  for f in vcf fasta; do
    echo "evehap $f $t $(date -u +%FT%TZ)"
    if [ $f = vcf ]; then parts=("$W"/vcf/part.*.vcf.gz); extra=(-- --include-filtered); else parts=("$W"/fasta/part.*.fasta); extra=(); fi
    "$A/venv/bin/python" -m validation.run_validation "${parts[@]}" \
      --expected "$W/haplogrep3.$f.$t.txt" \
      --expected-source "Haplogrep 3.3.2 on the same $f, tree ${TREE[$t]} (eveHap's bundled $t tree and weights): concordance, not accuracy" \
      --tree-type $t --workers $WORKERS --source-commit $COMMIT \
      -o "$R/$f.$t.json" "${extra[@]}"
  done
done
echo DONE
