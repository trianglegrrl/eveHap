# eveHap: instructions for agents

eveHap classifies mitochondrial DNA haplogroups from BAM/CRAM, VCF, FASTA, HSD and microarray
files. A wrong haplogroup that looks right is the worst outcome, so the rules below are about
proving what changed. `CLAUDE.md` imports this file; edit this one.
`tests/test_agent_instructions.py` checks that every path and command named here exists.

## Setup

Python 3.11 or newer.

```bash
python -m venv .venv
.venv/bin/pip install -e ".[dev]"
```

Run tests from the repository root with `PYTHONPATH=.` (the tests import `tests.*` and
`validation.*`).

## Test tiers

`pytest.ini` leaves out the integration and simulation tiers. A `-m` on the command line
replaces its `-m`, so always pass the full expression.

```bash
# Fast tier: what CI runs on every Python version. Run it before every commit
PYTHONPATH=. python -m pytest tests -q -p no:cacheprovider -n 2 --dist loadfile \
  -m "not integration and not simulation and not slow"

# Slow tests too: the whole suite but integration and simulation (CI's sharded job)
PYTHONPATH=. python -m pytest tests -q -p no:cacheprovider -n auto --dist loadfile

# Simulation tier: 80,000 simulated samples against the committed table
# (about 50 minutes on 20 workers)
PYTHONPATH=. python -m pytest tests -m simulation

# Integration tier: real data kept in a data/ directory beside the repository; skips without it
PYTHONPATH=. python -m pytest -o addopts="" tests/test_integration
PYTHONPATH=. python -m pytest tests -m integration
```

- Keep `-n` low on a shared laptop (2 workers). Run the simulation, the slow tier on many
  workers, and validation re-runs on a large machine, not a laptop.
- `tests/conftest.py` marks `slow` every test that `tests/durations.json` records at a second
  or more (`tests/slow_tests.py`). A new test has no recorded time, so it runs in the fast tier
  until the file is refreshed. Mark a test `@pytest.mark.slow` by hand only when it must be slow
  before it has a recorded time. After adding tests that take a second or more, refresh the file
  on a GitHub-sized machine (4 cores) and commit it:

```bash
PYTHONPATH=. python -m pytest -p no:randomly --store-durations --durations-path tests/durations.json
```

## Lint

The same checks as CI's lint job. Lines are at most 100 characters (`pyproject.toml`).

```bash
ruff check evehap/ tests/ .github/scripts/
black --check evehap/ tests/ .github/scripts/
mypy evehap/ --ignore-missing-imports
```

## How work is done

- **Failing test first.** Write the test, run it, see it fail for the reason you expect, then
  fix. A bug fix's test fails on the code before the fix.
- **One task per commit**, named by its `TASKS.md` id. Conventional commit messages (`feat:`,
  `fix:`, `docs:`, `test:`, `chore:`, ...).
- **One expectation per assertion.** No `assert a or b`, no `assert a and b`, no tuples
  compared to hide two checks in one.
- **Done means reachable from the CLI and run on real data**, not only a unit test of a
  function. Say which data it ran on.
- **Ask an independent oracle.** Expected values come from somewhere other than the code under
  test: the tree's own definitions, Haplogrep 3, a published call, a hand-worked example.
- **`CHANGELOG.md`**: every user-visible change goes under `## [Unreleased]`. A change that
  moves any call goes under `### Results change` and says how many calls moved.
- **`TASKS.md`**: tick the task (`- [x]`) and add a short `_Done (branch, date):_` note with
  the commits and what was proven. The owner's decisions live in its `## Decisions` section
  and in the dated decision blocks after it; read them before changing behaviour.
- **Human approval for every outward step**: pushing, merging, tagging, publishing, uploading,
  opening pull requests, posting anywhere. Ask; do not assume an earlier yes covers a new one.

## Proving that calls did or did not change

Two bodies of evidence. A change meant to leave calls alone must show zero differences in
both; a change meant to move calls lists every call that moved and why.

- **Truth simulation** (`tests/truth/`): samples built from the trees' own nodes under many
  conditions. The fast tier runs a slice (`tests/test_truth/test_simulation_fast.py`); the full
  run writes `tests/truth/simulation/results/table.txt` and
  `tests/truth/simulation/results/calls.tsv.gz`:

```bash
PYTHONPATH=. python -m tests.truth.simulation --workers 20 --commit $(git rev-parse HEAD)
```

- **Real-data validation** (`validation/`): `validation/run_validation.py` runs the installed
  `evehap classify` and scores it; `validation/rescore.py` re-scores a results file. Results
  and how each set was made are in `validation/results/` (1000 Genomes phase 3 and NYGC, HGDP,
  AADR), each with a README; `validation/results/rerun.sh` re-runs them at one commit. Agreement
  with another tool is concordance, not accuracy.

Compare **row by row**, base commit against branch, on every field but provenance: state the
number of rows compared and the number that differ (for example "80,000 calls, 0 differ"). A
summary table that looks the same is not proof. No call changes unless the task intends them.

## Data rules

- **No person's genotypes are committed**: no private or consumer data (23andMe, AncestryDNA
  exports), in the repository, its history, or on shared machines. Only summaries (haplogroup,
  counts, warnings) leave the machine that holds such files.
- **One exception** (decided 2026-12-09, `TASKS.md`): a small subset of the public, consented
  1000 Genomes mtDNA FASTA (about 100-200 records, with source URL and checksum) may be bundled
  as a golden set so CI runs it offline.
- **Withdrawn data is never used.** AADR v66.p1 withdrew 161 genomes that v62.0 and v66.0 hold;
  use v66.p1 or later. `tests/test_withdrawn_data.py` fails if any withdrawn individual is
  named in a tracked file (`validation/aadr_withdrawn.py`).
- Every downloaded data set records its source URL and checksum (`validation/fetch.sh` writes
  a manifest row, as in `validation/results/aadr/MANIFEST.tsv`).

## Releasing

Only with the owner's go-ahead at each outward step.

1. Bump the version in every file under "Files that carry the version" below.
2. In `CHANGELOG.md`, rename `## [Unreleased]` to `## [X.Y.Z] - YYYY-MM-DD`, add a new empty
   `## [Unreleased]` above it, and move the compare links at the bottom on. Set
   `date-released` in `CITATION.cff` to the same date.
3. Run the fast tier, lint, and the slow tier; merge to `main`.
4. Tag `vX.Y.Z` on `main` and push the tag. `.github/workflows/release.yml` checks that the tag
   is on `main` and matches the package, `CITATION.cff` and the wheel, tests, builds, and
   publishes to PyPI for a final version (the `pypi` environment needs the owner's approval).
   A pre-release tag (`v1.2.0rc1`) does everything but publish.
5. Bioconda (`packaging/bioconda/`) and Zenodo follow the GitHub release.

### Files that carry the version

- `evehap/__init__.py` (`__version__`; pyproject.toml reads it from here)
- `CITATION.cff`
- `pipelines/nextflow/nextflow.config`
- `pipelines/snakemake/envs/evehap.yaml`
- `evehap/skill/SKILL.md`
- `evehap/skill/commands/install-skill.md`
- `evehap/skill/commands/version.md`
- `evehap/skill/python-api.md`
- `README.md` (the Bioconda line and the example output)

## Where things are

- `evehap/`: the package: `evehap/cli.py`, `evehap/adapters/`, `evehap/core/`, `evehap/output/`,
  the bundled `evehap/data/` and the agent skill `evehap/skill/` (`skills/evehap` links to it).
- `tests/`: the suite; `tests/fixtures/` small public inputs; `tests/truth/` the simulation.
- `validation/`: the real-data harness and results.
- `pipelines/`: Nextflow and Snakemake.
- `TASKS.md`: the task list and the owner's decisions. `SPEC.md` is historical.
