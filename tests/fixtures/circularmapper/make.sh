#!/usr/bin/env bash
# Rebuild the CircularMapper fixtures from tests/fixtures/ERR1341839.chrM.bam (see README.md).
# Needs on PATH: CircularMapper 1.93.5 (circulargenerator, realignsamfile), bwa 0.7.19,
# samtools 1.25, Java (JAVA_HOME). Run from this directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
cp "$repo/evehap/data/reference/rCRS.fasta" .
circulargenerator -e 500 -i rCRS.fasta -s rCRS            # writes rCRS_500.fasta
samtools fastq "$repo/tests/fixtures/ERR1341839.chrM.bam" > real.fq 2>/dev/null
python3 "$here/origin_reads.py" rCRS.fasta > origin.fq
cat real.fq origin.fq > reads.fq
bwa index rCRS_500.fasta 2>/dev/null
bwa aln -l 1024 -n 0.01 rCRS_500.fasta reads.fq > reads.sai 2>/dev/null
bwa samse -r '@RG\tID:ERR1341839\tSM:ERR1341839' rCRS_500.fasta reads.sai reads.fq 2>/dev/null \
    | samtools sort -o elongated.bam -
samtools index elongated.bam
realignsamfile -e 500 -i elongated.bam -r rCRS.fasta     # writes elongated_realigned.bam
samtools sort -o realigned.bam elongated_realigned.bam
samtools index realigned.bam
for f in elongated.bam elongated.bam.bai realigned.bam realigned.bam.bai; do
    cp "$f" "$here/$f"
done
