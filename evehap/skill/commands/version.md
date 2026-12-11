# evehap version

Show eveHap's version, where the package is installed, the bundled trees and references
with their sources and licences, the downloadable resources and example commands.

## Synopsis

```text
evehap version
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| none | | | `version` takes no arguments or options. |

## Inputs and outputs

Reads nothing outside the package. Prints to stdout:

```text
eveHap v1.3.0rc1
Package directory: .../evehap

Bundled resources (offline-ready):

  Phylotrees:
    ✓ --tree-type rsrs  (tree-rsrs.xml, 1837.7 KB)
    ✓ --tree-type rcrs  (tree-rcrs.xml, 2369.2 KB)
    ✓ --tree-type rcrs17  (tree-rcrs17.xml, 1903.6 KB)

  References:
    ✓ rCRS.fasta  (the rCRS every input is read against, 16.7 KB)
    ✓ RSRS.fasta  (.../evehap/data/reference/RSRS.fasta, 16.7 KB)

  Sources (full notices: evehap/data/NOTICE):
    ...
Downloadable resources:
    ...
```

## Examples

```bash
# runs
evehap version
evehap --version
```

## Reading the result

`RSRS.fasta` is the published RSRS, bundled for your own use at the path shown; eveHap reads
every sample against rCRS and never reads it. A `✗` instead of `✓` means a bundled file is missing: the installation is broken, and
`classify` exits 3. `evehap --version` prints only the version number.

## Caveats

- The version printed should match the line `This skill documents eveHap X` in SKILL.md;
  if not, run `evehap install-skill --force`.
