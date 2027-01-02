# H11: download a tree and name it on the command line

2026-12-29. The owner: "we need the ability to download and specify the tree on the command
line". Three gaps are closed; nothing changes for a run that gives `--tree PATH` or a bundled
`--tree-type`, and the pinned mitoLeaf download is the default as before.

## 1. A chosen or the latest mitoLeaf version

`evehap download --tree-version pinned|latest|COMMIT` (default `pinned`).

- `pinned`: as today. `mitoleaf_tree.json` and the two tables, each checked against the
  sha256 and size eveHap records.
- `COMMIT` (7 to 40 hex digits) or `latest`: the tree only. A short commit or `latest` is
  resolved to a full commit by the GitHub API (`/repos/forensicgenomics/mitoLeaf/commits/REF`,
  `Accept: application/vnd.github.sha`); the reply must be 40 hex digits. The tree comes from
  `raw.githubusercontent.com/forensicgenomics/mitoLeaf/<commit>/docs/data/tree.json`.
- A commit that resolves to the pinned one is fetched and checked as the pinned file.
- Any other is saved as `mitoleaf_tree.<first 12 of commit>.json`, never as
  `mitoleaf_tree.json`. eveHap records no checksum for it: stderr says so, stdout gives the
  commit and the sha256 of what was fetched, and a manifest is written beside the file.
- Before it is kept, the file must load as a mitoLeaf tree with eveHap's parser (every poly
  read, H2a2a1 replayed to rCRS). A version eveHap cannot read is refused and nothing is saved.
- A new version can move calls: the parser and the truth gate (A9) were measured on the
  pinned tree only. The message, the docs and the CHANGELOG say so.

## 2. Any tree by URL

`evehap download --url https://HOST/PATH [--sha256 HEX] [--name NAME] [--member NAME]`.

- https only, no user name or password in the URL; a redirect is followed only to https.
- The file name is `--name`, else the last part of the URL's path with every character
  outside `A-Z a-z 0-9 . _ -` replaced by `_`. It must end `.xml` or `.json` (the two formats
  `--tree` reads), must not start with `mitoleaf_` (eveHap's own names) and is never taken
  from a response header or body.
- At most 64 MiB (`.json`: 32 MiB, as the pinned tree). Checked in memory, written to a
  temporary file, then renamed: a `.json` must load as a mitoLeaf tree; a `.xml` must be XML
  holding a `<haplogroup` element and not an HTML page. Nothing downloaded is executed.
- A URL ending `.zip` is an archive (trees for Haplogrep 3 are published so). One member is
  read, in memory, up to the same limit: `--member`, else its only `tree.xml`, else its only
  `.xml` or `.json`. Nothing is unpacked; the tree is saved as `<archive name>.xml`.
- With `--sha256` the file downloaded (the archive, if it is one) must have it, or nothing is
  saved (exit 1). Without it stderr says the file is not verified; the sha256 is printed
  either way and written to the manifest.
- The manifest records the URL without its query string, which may hold a token.

## 3. Downloaded trees usable by name

The data directory is `$EVEHAP_DATA_DIR`, else `$XDG_DATA_HOME/evehap`, else
`~/.local/share/evehap` (`%LOCALAPPDATA%\evehap` on Windows). No new dependency.

- `evehap download` without `--outdir` writes there; `--outdir DIR` still writes to `DIR`.
- `evehap classify --tree-type mitoleaf` without `--tree` reads `mitoleaf_tree.json` in the
  data directory: the pinned tree, and only that one. If it is missing the run exits 3 and
  names `evehap download --resource mitoleaf-tree`; other versions found there are listed,
  never picked.
- `--tree NAME`, where `NAME` is not an existing path and has no directory part, reads the
  file of that name in the data directory (`--tree mitoleaf_tree.0a1b2c3d4e5f.json`). An
  existing path always wins, so no command that works today changes.
- Unless `-q`, stderr says which file was found by name. The rows are those of the same run
  given `--tree` with that path.
- `evehap download --list` also lists every tree in the directory: its sha256 and what it is
  (the pinned tree, a mitoLeaf commit, a URL, or unknown).
- Containers: with no home directory the default cannot be worked out, and by-name lookup
  fails with a message naming `EVEHAP_DATA_DIR` and `--tree PATH`, both of which work. The
  Nextflow and Snakemake pipelines still refuse `mitoleaf` without a tree path: unchanged.

## How a tree is identified in the output

No column is added. A row's `tree` is the path of the file read, `tree_sha256` its sha256,
and `options` holds `tree_type`. By-name lookup yields the absolute path, so:

- the pinned tree is `.../mitoleaf_tree.json` with the recorded sha256
  (`bc881ced...`); any other sha256 under that name is warned about, as before;
- another mitoLeaf version is `.../mitoleaf_tree.<commit12>.json` with its own sha256;
- a URL tree is `.../<name>` with its sha256.

The manifest `<file>.manifest.json` holds `file`, `source` (`mitoleaf` or `url`), `url`,
`commit`, `requested`, `sha256`, `size`, `verified` (`none` or `sha256`), `downloaded` (UTC)
and `evehap_version`. When a tree read by `classify` has a manifest, stderr says what it
records; if the file's sha256 is no longer the manifest's, that is a warning (also under
`-q`). The pinned download writes no manifest: its pin is in the program.

## Failure cases

| Case | Exit |
|---|---|
| `--url` not https, with credentials, or a bad `--name` / `--sha256` / `--tree-version` | 2 |
| `--url` with `--tree-version`, `--resource`, `--category` or `--check-updates`; `--sha256` or `--name` without `--url`; a non-pinned `--tree-version` with `--resource`, `--category` or `--check-updates` | 2 |
| Redirect to http, body over the cap, cut short, wrong format, sha256 mismatch, commit not found, API reply not a commit, network error | 1, nothing saved, the old file kept |
| The name is taken and the request is not what its manifest records (URL and query, `--member`, `--sha256`), without `--force` | 1 |
| An archive member that is not stored or deflated, or is corrupt | 1 |
| `classify`: an empty `--tree` | 2 |
| `classify`: no tree of that name in the data directory, no data directory, or `mitoleaf_tree.json` there is not the pinned file | 3 |
| Interrupted | 130 |

## Out of scope

- A `--tree-version` on `classify`: a non-pinned tree is named by its file name.
- Weights for a downloaded tree: a JSON tree is unweighted; an XML tree takes the
  `--tree-type` weights, as any `--tree` does today. (Since H12 a tree is scored with its
  own weights file: `tree-own-weights.md`. A mitoLeaf tree derives its weights, A35.)
- The tables of a non-pinned mitoLeaf version; pruning the data directory; a build cache
  (R2, dropped); changing the pinned commit or the default tree (GOAL.md decision 2).

## Mitotree: what was found (2026-12-29)

- No Mitotree file, or anything made from one, is committed or bundled (GOAL.md decision
  3); the tests use hand-written trees only.
- Published at `github.com/genebygene/mitotree`, one release, `2026.05.06`: two zip archives
  for Haplogrep 3, `mitotree-rcrs-2026.05.06.zip` and `mitotree-rsrs-2026.05.06.zip`, each
  with `tree.xml`, `weights.txt`, `rules.csv` and a reference. Licence CC BY-NC-ND 4.0. No
  login. The release has no DOI and can be replaced, so give `--sha256`.
- `tree.xml` is PhyloTree-style XML (`<haplogroup name><details><poly>`), the format eveHap
  already reads. No new reader was written: `--url` with the archive, then `--tree NAME
  --tree-type rcrs`. No result of running eveHap on it is recorded here: nothing built from
  Mitotree is published before its authors approve.
- Since H12 (`tree-own-weights.md`) the `weights.txt` of such an archive is saved with the
  tree and scores it. What follows is as it was on 2026-12-29.
- Not done, and the owner's to decide: Mitotree's own `weights.txt` is not used (an XML
  `--tree` is scored with the `--tree-type` weights), its `rules.csv` is not read, and its
  accuracy on eveHap is not measured. FamilyTreeDNA's own JSON endpoint is a different,
  older tree in another notation and under its site terms: not supported.
