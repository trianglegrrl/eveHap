# mitoLeaf tree fragment

`tree-fragment.json` is a fragment of the mitoLeaf phylogenetic tree, used by
`tests/test_core/test_mitoleaf_tree.py` (TASKS.md A9).

- Source: `docs/data/tree.json` of https://github.com/forensicgenomics/mitoLeaf at commit
  `25b60760d4a58e6f13172d4cf1b01c9750104d01` (2026-08-19, "Restore correct phm XML source v1.6.1"),
  served as https://forensicgenomics.github.io/mitoLeaf/data/tree.json.
- The whole file: 16,030,855 bytes, sha256
  `bc881cedd59d16cd0fadfe2ab31f33d4b140c6a69f6a075fefb0e442376b0452`, 6,409 nodes.
- What was kept: the nodes on the paths from the top node (`mt-MRCA`) to H2a2a1, H, HV, R0, L0,
  K1a11, L3x, L3x1a1, H15, B4d3, U5b1b2 and L2b3a1 (56 nodes), each with its `name`, `HG` and
  `children` only, `HG` exactly as published. The fields `colorcode`, `profiles`, `is_superhaplo` and
  `is_phylo_superhaplo` were left out.
- Licence: Mozilla Public License 2.0 (https://mozilla.org/MPL/2.0/), as the mitoLeaf repository
  states. Copyright 2024, Noah Hurmer & mitoLEAF. Cite: Huber N, Hurmer N, Dür A, Parson W. mitoLEAF:
  mitochondrial DNA Lineage, Evolution, Annotation Framework.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC12153335/

The fragment is a test fixture only; it is not in the wheel or the sdist (`MANIFEST.in` prunes
`tests`).
