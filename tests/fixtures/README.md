# Test fixtures

Where each file in `tests/fixtures` came from (TASKS.md E7). The files at the top level and in
`dbsnp/` are recorded here; `tests/test_fixture_provenance.py` checks every one is listed with
its sha256. The fixtures are not in the wheel or the sdist (`MANIFEST.in` prunes `tests`).

The other directories record their own files:

- `circularmapper/`: CircularMapper-style BAMs and a CRAM built from ERR1341839's reads (its
  README and `make.sh`).
- `golden/`: 129 public 1000 Genomes phase 3 sequences and Haplogrep 3's calls (its README).
- `mitoleaf/`: a 56-node fragment of the mitoLeaf tree, MPL-2.0 (its README).
- `own_weights/`: a small tree, its weights file and five samples, written by hand (its README).
- `arrays/`: two synthetic 23andMe-format files; each file's header says how it was made.

## Files

| File | What | Bytes | SHA-256 |
|---|---|---|---|
| `ERR1341819.chrM.bam` | ENA run ERR1341819, its mtDNA reads | 2,028 | `2a005683172d68489b87bc798fa422388648145c0c86582ad4dce3d8eb43df25` |
| `ERR1341819.chrM.bam.bai` | its index | 760 | `a74c23d75c215b87751882855bf671cdbf16325127bf948c1c904e53c422a548` |
| `ERR1341839.chrM.bam` | ENA run ERR1341839, its mtDNA reads | 4,250 | `3f5b7821a693cceadd25610826363239f436354d80841088155a33a7ddfd4fc7` |
| `ERR1341839.chrM.bam.bai` | its index | 760 | `efc0e28ca0f26e560c4eb1a4f67c23e71ebf2047d0f6b95ae4ff693cc3160716` |
| `synthetic_samples.hsd` | four synthetic HSD lines, written by hand | 351 | `1672e600c083a762dcab6f45a39010cfb667dc7d2767dde2eec30c2cd52337d2` |
| `minor_summary_golden.json` | two rows eveHap e14ec78 wrote before the H3 summary (ERR1341839 and a simulated U5a1 BAM with 15% L2a1 reads, seed 1), `input` and `provenance` removed; `tests/test_minor_summary_golden.py` | 3,369 | `e5baa7b1232253f2e02fc42fe4966d1eafbbb7ff07973cb829bff7f2f67dcc69` |
| `scoring_golden.json` | 10 rows eveHap wrote at the commit of TASKS.md A42 (first c8eab22, before F2's scoring caches; made again at 364d33e when TASKS.md A34 counted a multi-base indel once, which changed HG00543's path counts and alternatives on each tree, not its call; and when A42 tested a complete sequence's branch by count, which made HG00543 B5a2, not B5a backed off from it, on rcrs and rcrs17, the node whose sequence the tree says HG00543 is, and changed no other row; and at 7188550 when TASKS.md A44 gave the rsrs tree its branch-count weights, which changed HG00543's rsrs score, 0.869 to 0.870, and its alternatives' scores, not its call, and gave ERR1341839's rsrs row the warning `LOW_DEPTH_WEIGHTS`, and changed no other row): HSD sample Europe01, golden FASTA record HG00543 and ERR1341839 on the rcrs, rsrs and rcrs17 trees, and the simulated mixed BAM above on rcrs; `input` and `provenance` removed. Made by `tests/scoring_golden.py` run on a `git archive` copy of that commit (its docstring has the commands); made again only at the base of a commit whose CHANGELOG lists the calls it moves under `### Results change`; `tests/test_scoring_cache.py` | 21,593 | `da986def23c7415cdae976ba6765a5085adf3ba6804a2eb98d92b11c128ec3f4` |
| `dbsnp/mtdna_rsids.tsv` | rsIDs for mtDNA positions, for the microarray test and `scripts/generate_23andme_from_vcf.py` | 3,244 | `adbc3e92602f779b189d40ffe24c07f007837f40f3d933d568b318c4a5421050` |

## The two BAMs

Both are real reads from the study below, as its authors submitted them to the European
Nucleotide Archive (ENA). They were added with the first commit of the repository (9eb8e99,
2026-01-01), and how the reads were taken from the submitted BAMs was not recorded. What the files
show is consistent with every read the submitted BAM places on its `MT` contig, kept unchanged:

- the header is the submitted one, GRCh37 with decoys (`1`..`22`, `X`, `Y`, `MT`, `GL000*`),
  `@PG bwa 0.6.1-r104`, and the read groups below;
- every read is on `MT` (16,569 bases, the rCRS);
- the reads are few because the study captured about 390,000 nuclear SNPs: mtDNA reads are
  off-target.

The submitted BAMs were not downloaded to check this: AGENTS.md's data rule keeps whole genomes
off shared machines.

Study: PRJEB13123 (ERP014659), "bam files of The genetic history of Ice Age Europe", Max Planck
Institute for Evolutionary Anthropology, public since 2016-05-01. Publication: Fu Q, Posth C,
Hajdinjak M, et al. The genetic history of Ice Age Europe. Nature 2016;534(7606):200-205.
doi:10.1038/nature17993.

Terms: ENA, as a member of the International Nucleotide Sequence Database Collaboration
(INSDC), makes its records available without restriction: the INSDC attaches no statement that
limits the use of the data (https://www.insdc.org/policy/). The submitters attached no
licence. The individuals are ancient (Upper Palaeolithic).

Looked up on 2026-12-10 with ENA's portal API, for example:

```bash
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR1341839&result=read_run&format=tsv&fields=run_accession,study_accession,sample_accession,sample_alias,submitted_ftp,submitted_md5,submitted_bytes,library_strategy"
```

### ERR1341819

- Study PRJEB13123. Run ERR1341819, experiment ERX1413391, sample SAMEA3913304 (ERS1100438), alias
  `GoyetQ56-16` (Goyet, Belgium).
- Submitted file: `ftp.sra.ebi.ac.uk/vol1/run/ERR134/ERR1341819/GoyetQ56-16.bam`, 1,520,276
  bytes, md5 `661ed9fc8c82ceb243dfc8785eef7d24`; Illumina HiSeq 2500, targeted capture.
- The fixture: 6 reads on `MT` (2,788-13,919), read groups `SRC-*-alex3__GA255snp` and
  `SRC-*-alex4__GA255snp`.

### ERR1341839

- Study PRJEB13123. Run ERR1341839, experiment ERX1413411, sample SAMEA3913324 (ERS1100458), alias
  `Vestonice15` (Dolní Věstonice, Czech Republic).
- Submitted file: `ftp.sra.ebi.ac.uk/vol1/run/ERR134/ERR1341839/Vestonice15.bam`, 17,737,054
  bytes, md5 `531395dd996fc837cd3289bf9b01b767`; Illumina HiSeq 2500, targeted capture.
- The fixture: 30 reads on `MT` (609-15,855), read groups
  `SRC-*-upaLeip2__S0910__udg_singlestranded`, `SRC-2-edo1__S0910__udg_singlestranded` and
  `SRC-3-390k_v6.4__S0910__unk`: by their names, UDG-treated single-stranded libraries and one
  of unrecorded type.

## The other files

- `synthetic_samples.hsd`: four HSD lines written by hand, each a short list of
  rCRS-coordinate polymorphisms; no person's data.
- `dbsnp/mtdna_rsids.tsv`: written by `scripts/generate_rsid_lookup.py` from its built-in
  list of mtDNA rsIDs (run without `--download`, it writes these bytes). It was in the
  repository's root `data/` until E4.
