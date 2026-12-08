#!/usr/bin/env bash
# (c) HGDP high-coverage chrM slices: eveHap on the BAMs against Haplogrep 3 on calls made from
# the same BAMs with bcftools (VCF for rcrs; a consensus FASTA for rcrs and rsrs, since Haplogrep 3
# cannot read an rCRS VCF on the RSRS tree).
set -euo pipefail
A=~/evehap/a-valid14
W=$A/work/hgdp
R=$A/results/hgdp
SRC=$A/src-a4a6dff
COMMIT=a4a6dff49aadc2b56147a2ccd96b966f5d6eabca
export PATH=$A/tools/jdk-21.0.13.1+2-jre/bin:$PATH
HG="java -Xmx10G -jar $A/tools/haplogrep3/haplogrep3.jar"
declare -A TREE=([rcrs]=evehap-bundled-rcrs@75fde97f82642daf1c7e619a643eaa94dd6b98ca
                 [rsrs]=evehap-bundled-rsrs@1b6e6778b836ec2dacceb03c8322f24e8dcca6d9)
mkdir -p "$W/vcf" "$W/fasta" "$R"

if [ "${1:-}" = slice ]; then
  cd "$A"
  ./fetch.sh hgdp https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGDP/hgdp.high_coverage.GRCh38DH.alignment.index
  ./fetch.sh hgdp https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGDP/README_HGDP.md
  ./fetch.sh hgdp https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGDP/README_HGDP_datareuse_statement.md
  grep -v '^#' downloads/hgdp/hgdp.high_coverage.GRCh38DH.alignment.index \
    | awk -F'\t' '{u=$1; sub(/^ftp:/, "https:", u); n=split(u, p, "/"); s=p[n]; sub(/\..*/, "", s); print s "\t" u "\t" $2}' \
    | sort > "$W/all.tsv"
  ./slice.sh "$W/all.tsv" "$W/bams" chrM 4
  exit 0
fi

# chrM reference for bcftools: eveHap's bundled rCRS, named chrM (identical, base for base, to
# GRCh38 chrM, which the CRAMs were aligned to)
awk 'NR==1{print ">chrM"; next} {print toupper($0)}' "$SRC/evehap/data/reference/rCRS.fasta" > "$W/chrM.fa"
samtools faidx "$W/chrM.fa"
awk -F'\t' '$8=="ok"{print $1}' "$W/bams/slices.tsv" | sort -u > "$W/sliced"

call() {
  s=$1 W=$2
  bcftools mpileup -f "$W/chrM.fa" -r chrM -d 1000000 -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou "$W/bams/$s.bam" \
    | bcftools call -m --ploidy 1 -v -Ou \
    | bcftools norm -f "$W/chrM.fa" -Oz -o "$W/vcf/$s.vcf.gz"
  bcftools index -f "$W/vcf/$s.vcf.gz"
  bcftools consensus -f "$W/chrM.fa" "$W/vcf/$s.vcf.gz" 2>/dev/null | sed "1s/.*/>$s/" > "$W/fasta/$s.fasta"
}
export -f call
xargs -P 14 -I{} bash -c 'call "$1" "$2"' _ {} "$W" < "$W/sliced"
bcftools merge -0 -Oz -o "$W/hgdp.chrM.vcf.gz" $(sed "s#.*#$W/vcf/&.vcf.gz#" "$W/sliced")
bcftools index -f "$W/hgdp.chrM.vcf.gz"
while read -r s; do cat "$W/fasta/$s.fasta"; done < "$W/sliced" > "$W/hgdp.chrM.consensus.fasta"

cd "$A/tools/haplogrep3"
$HG classify --tree "${TREE[rcrs]}" --in "$W/hgdp.chrM.vcf.gz" --out "$W/haplogrep3.vcf.rcrs.txt"
for t in rcrs rsrs; do
  $HG classify --tree "${TREE[$t]}" --in "$W/hgdp.chrM.consensus.fasta" --out "$W/haplogrep3.fasta.$t.txt"
done

bams=(); while read -r s; do bams+=("$W/bams/$s.bam"); done < "$W/sliced"
cd "$SRC"
for pair in vcf:rcrs fasta:rcrs fasta:rsrs; do
  f=${pair%%:*} t=${pair#*:}
  echo "evehap bam $t vs haplogrep3 $f $(date -u +%FT%TZ)"
  "$A/venv/bin/python" -m validation.run_validation "${bams[@]}" \
    --expected "$W/haplogrep3.$f.$t.txt" \
    --expected-source "Haplogrep 3.3.2 on a $f made from the same BAMs (bcftools 1.19 mpileup -q20 -Q20, call -m --ploidy 1, norm; consensus for FASTA), eveHap's bundled $t tree and weights: concordance, not accuracy" \
    --tree-type $t --workers 14 --source-commit $COMMIT -o "$R/bam.$t.vs-haplogrep3-$f.json"
done
echo DONE
