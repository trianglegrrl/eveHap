# evehap info

Show what an input file holds (format, samples, coverage, depth, variants), or, for a
`.xml` or `.json` tree file, the tree's size, root and polys. Classifies nothing.

## Synopsis

```text
evehap info [--root rcrs|rsrs] INPUT_FILE
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `INPUT_FILE` | path | required | An input file in any format `classify` reads, or a PhyloTree XML (`.xml`) or mitoLeaf JSON (`.json`) tree. |
| `--root` | choice: `rcrs`, `rsrs` | inferred from the tree | For a PhyloTree XML tree file: the root its polys are written against, as for `classify --root`; the `Root:` line shows the root used. A tree whose root cannot be inferred, or that contradicts the stated root, exits 1. Usage error (exit 2) for a file that is not `.xml`. |

## Inputs and outputs

For an input file, prints to stdout:

```text
File: samples.hsd
Format: hsd
Size: 351 bytes
Samples: 4 (the lines below describe the first; classify reads every sample)
Sample ID: Africa01
Positions covered: 16,568
Coverage: 0.99994
Variants from reference: 13
```

`Mean depth: 1.20x` follows `Coverage` for a BAM/CRAM, and for a VCF whose records carry
FORMAT `DP`. For a plain VCF the line reads `Positions with a record`, and the coverage
is not measured, all-sites VCFs included (shown as `not measured for VCF input`). A gVCF's
coverage is measured from its reference blocks, and the line reads `Positions covered`.
A callable-regions BED is a `classify` option only.

For a tree file:

```text
File: mitoleaf_tree.json
Format: mitoLeaf JSON
Haplogroups: 56
Root: rCRS
Polys: back_insertion 2, deletion 18, insertion 2, substitution 223, ...
Unscored polys: 3
Back mutations with nothing to revert: 0
```

Exit code 1, with `Error reading file: ...` on stderr, when the path is a directory or the
file is not an input or tree file eveHap can read; 2 when it does not exist or cannot be
read, and on a usage error; 3 when the bundled rCRS cannot be found or read.

## Examples

```bash
# runs
evehap info rCRS.fasta
evehap info ERR1341839.chrM.bam
evehap info samples.hsd
evehap info mitoleaf_tree.json
```

```bash
# not run: needs your file
evehap info cohort.vcf.gz
```

## Reading the result

- `Format` is what `classify --format auto` would read the file as. `unknown` means
  `classify` will refuse it; give `classify --format` if you know the format.
- `Samples` counts every sample; the lines after it describe only the first.
- `Coverage` is the share of the 16,569 rCRS positions with a base. Below 0.5, `classify`
  scales the score down and warns `LOW_COVERAGE`. `Mean depth` below 10x brings
  `LOW_DEPTH`.
- For a tree, `Unscored polys` are polys the classifier never scores (some insertions; in
  a PhyloTree XML tree also ambiguity codes, which a mitoLeaf tree's `either` polys are
  not: a sample with either state fits them); `Root` is `rCRS`, `RSRS` or `given sequence`.

## Caveats

- `info` reads only the first sample of a multi-sample file.
- A tree file is recognised by its `.xml` or `.json` extension; any other file is read
  as an input.
