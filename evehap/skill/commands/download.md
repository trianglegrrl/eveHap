# evehap download

Download the mitoLeaf tree and its motif and representative tables, the mitoLeaf tree at
another version, or a tree file from a URL, into the data directory or a directory you name.
The bundled trees and the rCRS and RSRS reference sequences need no download.

## Synopsis

```text
evehap download [--outdir DIR] [--category CATEGORY] [--resource NAME ...] [--force] [--check-updates] [--list]
evehap download [--outdir DIR] --tree-version latest|COMMIT [--force]
evehap download [--outdir DIR] --url URL [--sha256 HEX] [--name NAME] [--member NAME] [--force]
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--outdir`, `-o` | path | the data directory | Directory to save to; created when downloading. Also where `--list` and `--check-updates` look. The data directory is `$EVEHAP_DATA_DIR`, else `$XDG_DATA_HOME/evehap`, else `~/.local/share/evehap`; `classify` finds a tree there by name. With no home directory and no variable, leaving it out is a usage error (exit 2). |
| `--tree-version` | text | `pinned` | Which mitoLeaf tree: `pinned`, `latest` or a mitoLeaf commit (7 to 40 hex digits). `pinned` is the file eveHap records a sha256 for. `latest` or a commit fetches the tree only, saved as `mitoleaf_tree.<12 digits of the commit>.json` with a manifest; it is not verified and can move calls. A commit that is the pinned one is checked as the pinned file. With `--category`, `--resource` or `--check-updates`: usage error (exit 2). |
| `--url` | text | none | An https URL. Download one tree file in place of the mitoLeaf files: `.xml` (PhyloTree XML), `.json` (mitoLeaf JSON), or a `.zip` archive holding one. No user name or password; redirects only to https; at most 64 MiB (JSON 32 MiB). With `--tree-version`, `--category`, `--resource` or `--check-updates`: usage error (exit 2). |
| `--sha256` | text | none | 64 hex digits. With `--url`: the sha256 the downloaded file (the archive, if it is one) must have, or nothing is saved (exit 1). Without it the file is not verified, and stderr says so. Without `--url`: usage error (exit 2). |
| `--name` | text | from the URL | With `--url`: the name to save under: letters, digits, `.`, `_`, `-`, ending `.xml` or `.json`, not starting `mitoleaf_`. Never taken from the server. Without `--url`: usage error (exit 2). |
| `--member` | text | the archive's one `tree.xml`, `.xml` or `.json` file | With `--url` of a `.zip`: the tree's name inside it. One file is read; nothing is unpacked. Without `--url`: usage error (exit 2). |
| `--category` | choice: `all`, `reference`, `phylotree` | `all` | Which resources to fetch. `reference` is a usage error (exit 2) naming the bundled reference files. Given with `--resource` or `--list`, which do not read it, it is a usage error (exit 2), whatever its value. |
| `--resource` | text, repeatable | every resource of `--category` | A resource by name: `mitoleaf-tree`, `mitoleaf-motifs`, `mitoleaf-representatives`. `rcrs` and `rsrs` are usage errors (exit 2) naming the bundled files; any other unknown name exits 1. |
| `--force` | flag | off | Download again even when the file is there. A usage error (exit 2) with `--check-updates` or `--list`, which download nothing. |
| `--check-updates` | flag | off | Say whether each chosen resource in `--outdir` is the pinned file, and whether upstream serves a different file; print the command that fetches those missing or not pinned; download nothing. Exits 1 if upstream cannot be checked. |
| `--list` | flag | off | List every resource and whether it is in `--outdir`, then every tree file there with its sha256 and source (the pinned tree, a mitoLeaf commit, a URL, or not recorded); download nothing. With any other option but `--outdir`, a usage error (exit 2). |

## Inputs and outputs

| Resource | Category | File |
|----------|----------|------|
| `mitoleaf-tree` | phylotree | `mitoleaf_tree.json` (about 15 MB) |
| `mitoleaf-motifs` | phylotree | `mitoleaf_motifs.json` |
| `mitoleaf-representatives` | phylotree | `mitoleaf_representatives.csv` |

Every resource is pinned: it comes from one mitoLeaf commit, and the file must have the sha256 and size eveHap records for it. A file that does not is
refused, nothing is kept, and the message names the resource and both sha256s.

A tree from `--tree-version latest|COMMIT` or `--url` has no recorded sha256. It is saved with
`<file>.manifest.json` beside it: `source` (`mitoleaf` or `url`), `url` (without its query
string), `commit`, `requested`, `sha256`, `size`, `verified` (`none` or `sha256`), `downloaded`
and `evehap_version`; from an archive also `member` and `archive_sha256`. A mitoLeaf version
must load whole in eveHap's reader before it is kept; one it cannot read is refused (exit 1).

Writes each pinned file into `--outdir`, and nothing beside it, and prints a line per
resource (`✓` already there, `↓` downloading, `✗` failed) and how to use the files with
`classify`. A file already present is kept unless `--force`; one that is not the pinned
file is fetched again, and if that fails it is kept and the closing `Failed:` line says it
is not the pinned one. An interrupted download leaves the old file, if any.
Exit code 1 if any resource failed (the others are still fetched) or a name is unknown;
2 when a reference is asked for, or an option is given that another makes do nothing; 130 when
interrupted.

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
evehap download
evehap classify sample.bam --tree-type mitoleaf
evehap download --tree-version latest
evehap download --url https://example.org/tree.zip --sha256 HEX
evehap classify sample.bam --tree tree.xml --tree-type rcrs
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
- `classify --tree-type mitoleaf` without `--tree` reads only the pinned tree,
  `mitoleaf_tree.json`, in the data directory. Any other downloaded tree is named to classify
  with `--tree NAME` or `--tree PATH`. The pipelines take a path.
- A tree other than the bundled ones and the pinned mitoLeaf tree can move calls, and
  eveHap's accuracy is not measured on it. From a `.zip` archive the `weights.txt` beside an
  XML tree is saved too, as `<tree name without .xml>.weights.txt`, checked and recorded in
  the manifest, and classify scores the tree with it (exit 3 if that file is gone or
  changed). classify scores an XML tree saved without weights with the `--tree-type`
  weights and warns of it: give its weights file with `classify --weights`.
- The licence of a tree fetched with `--url` is the user's to keep; eveHap bundles none.
- A second `--url` download to a name already taken is kept only when it asks for what the
  manifest records (URL with its query string, `--member`, `--sha256`); otherwise it exits 1,
  says what is there, and replaces it only with `--force`. An archive member compressed other
  than by deflate is refused.
- `classify --tree-type mitoleaf` without `--tree` exits 3 when `mitoleaf_tree.json` in the
  data directory is not the pinned tree by its sha256.
- The mitoLeaf files are under the Mozilla Public License 2.0; the bundled trees and
  rCRS are what `classify` uses without them.
- The reference sequences are not downloaded: `rCRS.fasta` and `RSRS.fasta` are bundled,
  and `evehap version` prints where.
