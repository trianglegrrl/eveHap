# A tree with its own weights, written by hand

For `tests/test_own_weights.py`, `tests/test_tree_weights_check.py` and
`tests/test_download_weights.py` (TASKS.md H12). Nothing here is taken from a published tree:
the haplogroup names but `H2a2a1` (the rCRS's own) are made up, and the polys are well-known
mtDNA sites chosen for the example.

- `tree.xml`: a PhyloTree-style tree rooted at rCRS. `P` (eight polys) has two children,
  `P1` (8701G, 12705T, 16223T) and `P2` (489C, 10398G, 10400T, 10873C); `Q` has twelve polys
  of its own. 27 polys in all.
- `weights.txt`: its weights in Haplogrep's format. Every poly weighs 5.0 but 8701G, 12705T
  and 10873C (10.0) and 16223T, 489C, 10398G and 10400T (1.0).
- `samples.hsd`: five samples. `p1`, `p2`, `q` and `stem` are the haplotypes of `P1`, `P2`,
  `Q` and `P`. `between` carries the stem of `P`, 8701G and 12705T of `P1`, and 489C, 10398G
  and 10400T of `P2`.

## The hand-worked call of `between`

A node's score is half the sum of two fractions: the weight of its expected mutations the
sample shows over the weight of all it expects, and the same found weight over the weight of
the sample's mutations that are in the tree.

With every mutation weighing 5.0 the sample's 13 mutations weigh 65.

- `P2` expects 12 (60) and the sample shows 11 (55): (55/60 + 55/65) / 2 = 0.881.
- `P1` expects 11 (55) and the sample shows 10 (50): (50/55 + 50/65) / 2 = 0.839.

So unweighted it is `P2` at 0.881.

With `weights.txt` the sample's mutations weigh 8 x 5 + 10 + 10 + 1 + 1 + 1 = 63.

- `P1` expects 40 + 10 + 10 + 1 = 61 and the sample shows 60: (60/61 + 60/63) / 2 = 0.968.
- `P2` expects 40 + 1 + 1 + 1 + 10 = 53 and the sample shows 43: (43/53 + 43/63) / 2 = 0.747.

So with the tree's own weights it is `P1` at 0.968: the sample has both heavy polys of `P1`
and lacks the heavy poly of `P2`. The other four samples are their own node at 1.000 either
way.
