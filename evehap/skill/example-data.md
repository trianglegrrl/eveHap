# Example data

The test suite (tests/test_skill.py) runs every example block marked `# runs` in the skill's
files, in a directory holding copies of small files from the eveHap repository, so the
examples cannot go stale:

- `rCRS.fasta`: the bundled rCRS (evehap/data/reference), haplogroup H2a2a1.
- `ERR1341839.chrM.bam` (and `.bai`): a low-coverage chrM BAM (tests/fixtures).
- `samples.vcf.gz`: one sample, `HG00096`, written as haplogroup H1 on the rCRS tree.
- `samples.hsd`: four synthetic HSD samples (tests/fixtures/synthetic_samples.hsd).
- `genome_23andme.txt`: a synthetic 23andMe export in Yoruba coordinates
  (tests/fixtures/arrays/yoruba_23andme.txt).
- `mitoleaf_tree.json`: a 56-node fragment of the mitoLeaf tree
  (tests/fixtures/mitoleaf/tree-fragment.json), standing in for the download.

Blocks marked `# not run: ...` need files you supply.
