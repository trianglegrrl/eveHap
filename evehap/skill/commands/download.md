# evehap download

Download the mitoLeaf tree and its motif and representative tables, and the PhyloTree Build
17 rCRS tree and its weights, into a directory. The bundled trees and the rCRS and RSRS reference
sequences need no download.

## Synopsis

```text
evehap download --outdir DIR [--category CATEGORY] [--resource NAME ...] [--force] [--check-updates] [--list]
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--outdir`, `-o` | path | required | Directory to save to; created when downloading. Also where `--list` and `--check-updates` look. |
| `--category` | choice: `all`, `reference`, `phylotree` | `all` | Which resources to fetch when `--resource` is not given. `reference` is a usage error (exit 2) naming the bundled reference files. |
| `--resource` | text, repeatable | every resource of `--category` | A resource by name: `mitoleaf-tree`, `mitoleaf-motifs`, `mitoleaf-representatives`, `phylotree17-rcrs-tree`, `phylotree17-rcrs-weights`. `rcrs` and `rsrs` are usage errors (exit 2) naming the bundled files; any other unknown name exits 1. |
| `--force` | flag | off | Download again even when the file is there. |
| `--check-updates` | flag | off | Say whether each chosen resource in `--outdir` is the pinned file, and whether upstream serves a different file; print the command that fetches those missing or not pinned; download nothing. Exits 1 if upstream cannot be checked. |
| `--list` | flag | off | List every resource and whether it is in `--outdir`; download nothing. |

## Inputs and outputs

| Resource | Category | File |
|----------|----------|------|
| `mitoleaf-tree` | phylotree | `mitoleaf_tree.json` (about 15 MB) |
| `mitoleaf-motifs` | phylotree | `mitoleaf_motifs.json` |
| `mitoleaf-representatives` | phylotree | `mitoleaf_representatives.csv` |
| `phylotree17-rcrs-tree` | phylotree | `phylotree17_rcrs_tree.xml` (about 2 MB) |
| `phylotree17-rcrs-weights` | phylotree | `phylotree17_rcrs_weights.txt` |

Every resource is pinned: it comes from one commit (mitoLeaf 25b6076, genepi/phylotree-rcrs-17 4fc8e79), and the file must have the sha256 and size eveHap records for it. A file that does not is
refused, nothing is kept, and the message names the resource and both sha256s.

Writes each file into `--outdir`, and nothing beside it, and prints a line per
resource (`✓` already there, `↓` downloading, `✗` failed) and how to use the files with
`classify`. A file already present is kept unless `--force`; one that is not the pinned
file is fetched again, and if that fails it is kept and the closing `Failed:` line says it
is not the pinned one. An interrupted download leaves the old file, if any.
Exit code 1 if any resource failed (the others are still fetched) or a name is unknown;
2 when a reference is asked for; 130 when interrupted.

## Examples

```bash
# runs
evehap download --outdir evehap_data --list
```

```bash
# not run: needs the network
evehap download --outdir evehap_data --check-updates
evehap download --outdir evehap_data
evehap download --outdir evehap_data --resource mitoleaf-tree
evehap download --outdir evehap_data --category phylotree --force
evehap classify sample.bam --tree-type mitoleaf --tree evehap_data/mitoleaf_tree.json
```

## Reading the result

`--list` marks each resource `✓` (in `--outdir`) or `✗`. `--check-updates` marks each `✓`
the pinned file, `↑` not the pinned file or `✗` not downloaded, and under it says what
upstream serves: `the same file`, `a different file (sha256 ...)`, or `could not check
(reason)`. Then it prints the `evehap download` command that fetches the files missing or not
pinned. A different upstream file changes nothing: eveHap downloads the pinned file until a
release pins the new one. The closing line suggests checking the network only when no server
was reached; after an HTTP error or a refused body it points to the reasons above. Exit code 1 when upstream could not be checked for any
resource; it never calls a resource current that it could not check.

## Caveats

- Needs the network, except `--list`. `--check-updates` offline exits 1.
- `classify` reads the mitoLeaf tree only with `--tree`, and with `--tree-type mitoleaf` or a
  `.json` file name.
- `classify --tree-type rcrs17 --tree DIR/phylotree17_rcrs_tree.xml` reads the Build 17 rCRS
  tree with `DIR/phylotree17_rcrs_weights.txt`: download both into one directory.
- The mitoLeaf files are under the Mozilla Public License 2.0; the bundled trees and
  rCRS are what `classify` uses without them.
- The reference sequences are not downloaded: `rCRS.fasta` and `RSRS.fasta` are bundled,
  and `evehap version` prints where.
