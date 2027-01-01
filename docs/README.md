# eveHap documentation

The [README](../README.md) has the short version. These pages hold the reference:

- [cli.md](cli.md): every command and its options, with examples.
- [inputs.md](inputs.md): the input formats, and how a VCF or gVCF says which positions it
  covers.
- [outputs.md](outputs.md): the TSV, JSON and text formats, every field, and the warning codes.
- [method.md](method.md): scoring and back-off, the reference sequences, the trees, ancient DNA
  damage filtering, and mixed sites read as a second haplotype.
- [notation.md](notation.md): how EMPOP and the ISFG guidelines write a haplotype, what eveHap
  reads of each form in an HSD file, and what it says when a reading depends on the notation.
- [accuracy.md](accuracy.md): the simulation and real-data results.
- [thresholds.md](thresholds.md): every threshold eveHap keeps as a constant.
- [python-api.md](python-api.md): classifying from Python.

Elsewhere in the repository:

- [DEVIATIONS.md](../DEVIATIONS.md): every place where a call can differ from Haplogrep 3's by
  design.
- [pipelines/README.md](../pipelines/README.md): the Nextflow and Snakemake workflows.
- [evehap/skill/](../evehap/skill/): the agent skill, the short form of these pages.
- [AGENTS.md](../AGENTS.md): building, testing and changing eveHap.
- [validation/](../validation/): the real-data harness behind [accuracy.md](accuracy.md).
