# CircularMapper fixtures

Two small BAMs made by CircularMapper (Peltzer et al. 2016, Genome Biology 17:60), used by
`tests/test_adapters/test_bam_circularmapper.py` (TASKS.md H10). CircularMapper is GPL; it is run
as a tool here, and only its output is kept.

| File | What it is | Size | sha256 |
|---|---|---|---|
| `elongated.bam` | The reads aligned by `bwa aln` to CircularMapper's elongated rCRS: contig `rCRS`, 17,069 bp (rCRS and its first 500 bases again). The reads across the origin align whole, from 16521-16557 into 16570-16617 | 2,978 B | `877cdc311678a47e9854b848d4ffe92b16ed5dc7c433391a837176b66a5a4cf2` |
| `elongated.bam.bai` | Its index | 128 B | `7b701c88bb12b43c2dad6a4bfbd3a59a55e275c83c3be92aee1013535ec36437` |
| `realigned.bam` | `elongated.bam` after RealignSAMFile: contig `rCRS`, 16,569 bp | 3,168 B | `acb467ffceff689ced0d0fa9664ed9fec759a230e5a7d933345c8ef5a3bfa218` |
| `realigned.bam.bai` | Its index | 128 B | `4c6b31a423057220712b8a4e4c2fadaadbe710f22af6ad6b5c85f3d6cd174207` |
| `make.sh` | Rebuilds the four files above, byte for byte | | |
| `origin_reads.py` | Writes the 10 reads across the origin | | |

## Reads

- The 30 reads of `tests/fixtures/ERR1341839.chrM.bam` (ENA run ERR1341839, public), taken back to
  FASTQ with `samtools fastq`. None of them is near the origin.
- 10 reads added by `origin_reads.py`: error-free 60-base reads of rCRS starting at 16521, 16525,
  ..., 16557 and running across 16569 into 1. They are synthetic, so that the files hold reads
  across the origin.

## Tools

From conda-forge and bioconda (osx-arm64), in a micromamba environment:

| Tool | Version |
|---|---|
| circularmapper (`circulargenerator`, `realignsamfile`) | 1.93.5 (build h2a3209d_3) |
| bwa | 0.7.19-r1273 |
| samtools, htslib | 1.25 |
| openjdk | 27.0.1.1 |

```sh
micromamba create -p ./env -c conda-forge -c bioconda circularmapper bwa samtools openjdk
JAVA_HOME=./env/lib/jvm PATH=./env/bin:$PATH ./make.sh
```

## Commands (`make.sh`)

```sh
circulargenerator -e 500 -i rCRS.fasta -s rCRS        # rCRS_500.fasta: 17,069 bp
samtools fastq ERR1341839.chrM.bam > real.fq
python3 origin_reads.py rCRS.fasta > origin.fq
cat real.fq origin.fq > reads.fq
bwa index rCRS_500.fasta
bwa aln -l 1024 -n 0.01 rCRS_500.fasta reads.fq > reads.sai
bwa samse -r '@RG\tID:ERR1341839\tSM:ERR1341839' rCRS_500.fasta reads.sai reads.fq \
    | samtools sort -o elongated.bam -
samtools index elongated.bam
realignsamfile -e 500 -i elongated.bam -r rCRS.fasta   # elongated_realigned.bam
samtools sort -o realigned.bam elongated_realigned.bam
samtools index realigned.bam
```

`rCRS.fasta` is `evehap/data/reference/rCRS.fasta` (sequence name `rCRS`, which CircularMapper
keeps). `bwa aln -l 1024 -n 0.01` are the usual ancient-DNA settings (seeding off, more mismatches
allowed).

## What RealignSAMFile writes

- The header's contig is back to 16,569 bp; nothing is aligned past 16569.
- A read across the origin becomes two primary records (flag 0), named with `A` and `B` after the
  read's name: `A` at 16521 as `49M11S` (the part before the origin, the rest soft-clipped) and
  `B` at 1 as `49S11M`. Each carries the whole sequence and qualities. Each base is aligned in one
  record only.
- Reads elsewhere are written as they were.
- No read lay wholly in 16570-17069 (bwa gives a read in rCRS's first 500 bases two equal hits,
  so it would be at mapping quality 0 there either way); RealignSAMFile reported 0 such reads.
