# CircularMapper fixtures

Two small BAMs made by CircularMapper, and the first as a CRAM, (Peltzer et al. 2016, Genome Biology 17:60), used by
`tests/test_adapters/test_bam_circularmapper.py` (TASKS.md H10). CircularMapper is GPL; it is run
as a tool here, and only its output is kept.

| File | What it is | Size | sha256 |
|---|---|---|---|
| `elongated.bam` | The reads aligned by `bwa aln` to CircularMapper's elongated rCRS: contig `rCRS`, 17,069 bp (rCRS and its first 500 bases again). The reads across the origin align whole, from 16521-16557 into 16570-16617; those wholly in the first 500 bases are at mapping quality 0, at either copy | 3,539 B | `b8874d67b0c8814a6f91066bb04059ec081d2686c7feb8cd8a653c9391dace98` |
| `elongated.bam.bai` | Its index | 128 B | `57c740ea46879b074b102d6c1e3c4765071217f2ea05f74bdd58430b08c27974` |
| `realigned.bam` | `elongated.bam` after RealignSAMFile: contig `rCRS`, 16,569 bp | 3,679 B | `515fb030abd1ef15b002208084f479422fcf91b7f855845df57e62b3c3652ea8` |
| `realigned.bam.bai` | Its index | 128 B | `fecd93595654d0d51ef2cc3e8eb7f5bb859748a26eb84489c97fdbd60e654e7d` |
| `elongated.cram` | `elongated.bam` as a CRAM written against CircularMapper's `rCRS_500.fasta`, its header carrying the elongated rCRS's M5 and no `UR` path | 2,639 B | `c055f590a1902d6bec4efd26eb6ae95b9dbbb2637cbfa45a2767b1c592237d2a` |
| `elongated.cram.crai` | Its index | 46 B | `da5066bd13bb9b78d89a95e67474c03d2784711eeb388c9b078be80b5c0ee529` |
| `make.sh` | Rebuilds the six files above, byte for byte | | |
| `origin_reads.py` | Writes the 26 synthetic reads near the origin | | |

## Reads

- The 30 reads of `tests/fixtures/ERR1341839.chrM.bam` (ENA run ERR1341839, public), taken back to
  FASTQ with `samtools fastq`. None of them is near the origin.
- 26 synthetic reads added by `origin_reads.py`, so that the files hold reads near the origin:
  error-free 60-base reads of the sample as its call gives it (L3'4'6 on the bundled rcrs tree: rCRS
  with 73G, 182T and 263G there), 10 starting at 16521, 16525, ..., 16557 and running across 16569
  into 1, 12 wholly in 1-500 (starting at 1, 41, ..., 441) and 4 across 500/501 (starting at 451,
  461, 471, 481).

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
- In `elongated.bam`, bwa gives each read wholly in 1-500 two equal hits (1-500 and 16570-17069):
  mapping quality 0, `XT:A:R`, `X0:i:2`, and the other copy in `XA` (for example
  `XA:Z:rCRS,+16610,60M,0;` for the read at 41). It placed 3 at 1-500 and 9 at 16570-17069.
  RealignSAMFile moves those at 16570-17069 to 1-500, renames them with a `C` suffix, and sets
  their mapping quality to 37, as it does for those already at 1-500, but not for the read at
  441-500, which ends on the elongation's last base: that one stays at mapping quality 0 (it
  logs 11 reads wholly in the elongation, not 12). eveHap reads all 12 in `elongated.bam`
  (`_is_repeat_twin`), so it is one read deeper at 441-500 than in `realigned.bam`.
- The reads across 500/501 have one hit (the copy ends at 17069) and keep mapping quality 37.
- Reads elsewhere are written as they were.
