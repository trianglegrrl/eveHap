"""Truth simulation for eveHap tests.

An independent reading of the bundled PhyloTree XML files (it never imports eveHap's parser),
the true haplotype of any node, and writers that turn a haplotype into VCF, FASTA, HSD and BAM
input. Tests use it to assert that eveHap calls the node a sample was built from.
"""
