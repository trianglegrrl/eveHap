# Python API

The agent skill's [python-api.md](../evehap/skill/python-api.md) is the short form of this page.

The command line loads the tree, its weights and the reference, then classifies each input. This
code does the same for one BAM file with the bundled rCRS tree:

```python
from pathlib import Path

import pysam

import evehap
from evehap import Classifier, Phylotree
from evehap.adapters.bam import BAMAdapter

data = Path(evehap.__file__).parent / "data"
tree_file = data / "phylotree" / "tree-rcrs.xml"
weights_file = data / "phylotree" / "weights-rcrs.txt"
reference_file = data / "reference" / "rCRS.fasta"

# Load the tree with its own weights, as the command line does
phylotree = Phylotree.load(str(tree_file), str(weights_file))
with pysam.FastaFile(str(reference_file)) as fasta:
    reference = fasta.fetch(fasta.references[0])

# Read the BAM file into a profile of the bases seen at each position
profile = BAMAdapter(reference_path=str(reference_file)).extract_profile("sample.bam")

# Classify
classifier = Classifier(phylotree, reference=reference, weights_path=str(weights_file))
result = classifier.classify(profile)

print(f"Haplogroup: {result.haplogroup}")
print(f"Score: {result.confidence:.3f}")  # not a probability
print(f"Quality: {result.quality}")
```

For the RSRS tree, use `tree-rsrs.xml` and `weights-rsrs.txt`.

Weights:

- A bundled tree loaded without a weights file gets its own.
- Any other XML tree is unweighted unless you pass its weights file, and says so with an
  `UnweightedTreeWarning`. `evehap classify --tree` uses the weights of the `--tree-type`.
- A mitoLeaf JSON tree has no weights.

Scoring with another tree's weights file, or with a classifier that has no `reference`, gives
results that differ from `evehap classify`.

The other adapters, `VCFAdapter`, `FASTAAdapter`, `HSDAdapter` and `MicroarrayAdapter`, are in
`evehap.adapters`.

A profile built by hand (`AlleleProfile`) with `source_format` `"VCF"` gets the minor-allele
summary only when `profile.metadata["measures_allele_shares"]` is True. `VCFAdapter` sets it
for a sample with allele shares (`AD`, or a known caller's `AF`) on a record it reads; without
it, `minor_verdict` is `not_measured`, as for FASTA and HSD.
