# evehap install-skill

Install this agent skill (SKILL.md, one file per command, python-api.md, example-data.md and
the notation reference empop-notation.md, shipped inside the eveHap package) into
`~/.claude/skills/evehap`, where Claude Code finds personal skills, or into any directory.

## Synopsis

```text
evehap install-skill [--dest DIR] [--force]
```

## Arguments and options

| Option | Type | Default | Meaning |
|--------|------|---------|---------|
| `--dest` | text (path) | `~/.claude/skills/evehap` | Directory to install into; `~` is expanded and missing parents are made. For a project skill, use `.claude/skills/evehap` in the project. |
| `--force` | flag | off | Replace an earlier copy of the eveHap skill at `--dest`, as after upgrading eveHap. Without it an existing copy is left alone and the command exits 1. |

## Inputs and outputs

Copies the skill files from the package (`evehap/skill/`) into `--dest` and prints:

```text
Installed the eveHap 2.0.0rc2 skill (10 files) to <your home>/.claude/skills/evehap
```

It fills a missing or empty directory. It refuses, with one `Error: ...` line on stderr and
exit code 1, when `--dest` is a file, a symbolic link, the root directory or below a
file; holds anything other than an eveHap skill (even with `--force`); or holds an eveHap
skill and `--force` is not given. The new copy is written beside `--dest` first; the old
one is moved aside, the new one moved in, and only then the old one deleted, so a copy or
move that fails leaves the old skill in place. Exit code 2 on a usage error.

## Examples

```bash
# runs
evehap install-skill --dest skills/evehap
evehap install-skill --dest skills/evehap --force
evehap install-skill
```

```bash
# not run: writes to your home directory
evehap install-skill --force
```

```bash
# not run: a project skill, under the current directory (run it in the project)
evehap install-skill --dest .claude/skills/evehap
```

## Reading the result

Claude Code loads the skill in new sessions. SKILL.md states the eveHap version it
documents (`This skill documents eveHap X.`), which should match `evehap --version`.

## Caveats

- The skill is versioned with eveHap: after `pip install -U evehap`, run
  `evehap install-skill --force` so the documentation matches the command line.
- `--force` replaces the whole directory, files you added to it included.
