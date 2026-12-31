# eveHap: instructions for agents

eveHap calls mtDNA haplogroups from BAM/CRAM, VCF, FASTA, HSD and microarray files. A wrong
call that looks right is the worst outcome, so prove what every change does to calls.
`tests/test_agent_instructions.py` checks that each path and command here exists.

## Setup and tests

Python 3.11 or newer, and a Rust toolchain from rustup (https://rustup.rs): the install
builds the extension module `evehap._core` from `crates/` (TASKS.md R11).
`rust-toolchain.toml` pins the compiler and rustup fetches it. Run from the repository root
with `PYTHONPATH=.`.

```bash
rustup toolchain install
python -m venv .venv
.venv/bin/pip install -e ".[dev]"

# Fast tier, as CI runs it; run before every commit (2 workers on a shared laptop)
PYTHONPATH=. python -m pytest tests -q -p no:cacheprovider -n 2 --dist loadfile \
  -m "not integration and not simulation and not slow"

# The fast tier again with the Python scorer, which the Rust one is held to (TASKS.md R12),
# and the reference FASTA and VCF readers, which the fast ones are held to (R13, R17)
EVEHAP_SCORER=python EVEHAP_FASTA=reference EVEHAP_VCF=reference PYTHONPATH=. \
  python -m pytest tests -q -p no:cacheprovider -n 2 --dist loadfile \
  -m "not integration and not simulation and not slow"

# Whole suite but integration and simulation, as CI's sharded job
PYTHONPATH=. python -m pytest tests -q -p no:cacheprovider -n auto --dist loadfile

# Simulation (80,000 samples, about 50 minutes on 20 workers) and integration (needs ../data)
PYTHONPATH=. python -m pytest tests -m simulation
PYTHONPATH=. python -m pytest -o addopts="" tests/test_integration
PYTHONPATH=. python -m pytest tests -m integration

# Lint, as CI, from the repository root; lines at most 100 characters. mypy takes its paths
# from pyproject.toml
ruff check evehap/ tests/ scripts/ validation/ docs/review/ .github/scripts/
black --check evehap/ tests/ scripts/ validation/ docs/review/ .github/scripts/
mypy

# The crate, as CI's rust job
cargo fmt --all --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --locked
```

After a change under `crates/`, to `Cargo.toml` or to `Cargo.lock`, install again
(`.venv/bin/pip install -e ".[dev]"`): the tests import the module that was last built, and
`tests/test_rust_extension.py` fails if it is older than its sources. After a change to
`Cargo.lock` or `rust-toolchain.toml`, write `THIRDPARTY-LICENSES` again, the licences of
what is compiled in: `python scripts/thirdparty_licenses.py`.

A `-m` on the command line replaces the one in `pytest.ini`, so pass the full expression.
Run the simulation, many-worker runs and validation on a large machine, not a laptop.

Tests that `tests/durations.json` records at a second or more are marked `slow`
(`tests/slow_tests.py`). Mark a new test `@pytest.mark.slow` by hand only if it must be slow
before it has a time. After adding slow tests, refresh the file on a 4-core machine:

```bash
PYTHONPATH=. python -m pytest -p no:randomly --store-durations --durations-path tests/durations.json
```

## Rules

- Write the failing test first and see it fail for the expected reason.
- Commit one task at a time, named by its `TASKS.md` id, with a conventional message.
- Assert one expectation per assertion.
- Take expected values from an independent source: the tree, Haplogrep 3, a published call or a
  hand-worked example.
- A task is done when it works from the CLI on real data; say which data.
- Log user-visible changes in `CHANGELOG.md` under `## [Unreleased]`. Changes that move calls
  go under `### Results change`, with the number moved.
- Tick the task in `TASKS.md` with a `_Done (branch, date):_` note. Read its decision blocks
  before changing behaviour.
- Ask the owner before every outward step: push, merge, tag, publish, open a pull request.
- CI tests the Mac only for a release (`.github/workflows/release.yml`). Run the fast tier
  on a Mac yourself before a pull request is approved, and say in it that you did.

## Proving calls changed or not

Compare base and branch row by row on every field but provenance, and state the counts
("80,000 calls, 0 differ"). A change meant to move calls lists every call that moved.

- A change to the scorer, in Rust or in Python: every node's score, evaluated count, rank
  and tie group, and the list `score_all` returns, equal between the two engines, with the
  counts (`scripts/compare_scorer_engines.py`; `--simulation --shard I/N --out DIR` and
  `--merge DIR` for the whole simulation, on a large machine).
- Truth simulation, `tests/truth/`: results in `tests/truth/simulation/results/table.txt` and
  `tests/truth/simulation/results/calls.tsv.gz`; a slice runs in the fast tier
  (`tests/test_truth/test_simulation_fast.py`).
- Real data, `validation/`: `validation/run_validation.py` runs and scores, `validation/rescore.py`
  re-scores, `validation/results/rerun.sh` re-runs every set. Agreement with another tool is
  concordance, not accuracy.

```bash
PYTHONPATH=. python -m tests.truth.simulation --workers 20 --commit $(git rev-parse HEAD)
```

## Data

- Commit no one's genotypes and put none on shared machines. The one exception is the small
  public 1000 Genomes golden set (decided 2026-12-09, `TASKS.md`).
- Use AADR v66.p1 or later; it withdrew 161 genomes. `tests/test_withdrawn_data.py` fails if
  a tracked file names one (`validation/aadr_withdrawn.py`).
- Record the source URL and checksum of every download, as `validation/fetch.sh` does in
  `validation/results/aadr/MANIFEST.tsv`.

## Releasing

Each outward step needs the owner's go-ahead.

1. Bump the version in every file listed below.
2. In `CHANGELOG.md`, date the `## [Unreleased]` section as `## [X.Y.Z] - YYYY-MM-DD`, add an
   empty `## [Unreleased]` above it and move the compare links on. Set `date-released` in
   `CITATION.cff` to the same date.
3. Merge to `main` with CI green. The Mac job runs on the owner's own runner, which is left
   running. Check that it is up, start `.github/workflows/release.yml` by hand on the commit
   to be tagged and see the Mac job pass, then push the tag `vX.Y.Z`.
   `.github/workflows/release.yml` checks, builds and publishes to PyPI once the owner
   approves the `pypi` environment. `status` needs no password; only the owner starts or
   stops the runner, in her own Terminal:

   ```bash
   bash ~/projects/harnesskit-work/runner/runners.sh status
   bash ~/projects/harnesskit-work/runner/runners.sh on eveHap
   bash ~/projects/harnesskit-work/runner/runners.sh off eveHap
   ```

   GitHub cancels a job that waits 24 hours for a stopped runner, and removes a runner that
   stays stopped for 14 days; it then has to be registered again.
4. Update Bioconda (`packaging/bioconda/`); Zenodo archives the GitHub release.

A test release goes to TestPyPI first, with the owner's go-ahead: set the version to a
pre-release (`X.Y.ZrcN`) in the files below, commit, and push the tag `vX.Y.ZrcN` from the work
branch. `.github/workflows/release.yml` runs the same checks, publishes to TestPyPI from the `testpypi`
environment, then installs it from there and runs it. PyPI never gets a
pre-release, and only a final tag must be on `main`.

### Files that carry the version

- `evehap/__init__.py` (`__version__`; the version is written here)
- `Cargo.toml` (maturin puts this copy in the wheel's metadata; Cargo spells `X.Y.ZrcN` as
  `X.Y.Z-rc.N`)
- `Cargo.lock` (the `evehap-python` entry; `cargo update --workspace --offline` rewrites it)
- `CITATION.cff`
- `pipelines/nextflow/nextflow.config`
- `pipelines/snakemake/envs/evehap.yaml`
- `evehap/skill/SKILL.md`
- `evehap/skill/commands/install-skill.md`
- `evehap/skill/commands/version.md`
- `evehap/skill/python-api.md`
- `README.md` (the Bioconda line)
- `docs/outputs.md` (the example output)

## Layout

`evehap/` is the package (`evehap/cli.py`, `evehap/adapters/`, `evehap/core/`,
`evehap/output/`, `evehap/data/`, and the agent skill `evehap/skill/`). `crates/` is the
Rust workspace: one crate, `crates/evehap-python`, the extension module `evehap._core`, which
scores every node of the tree for a sample and ranks them (TASKS.md R12,
`docs/design/rust-core.md`). `evehap/core/native_scorer.py` is the one module that calls it.
`EVEHAP_SCORER=python` selects the Python scorer it was written from, the reference until
it is removed; `evehap/core/scorer_engines.py` and `scripts/compare_scorer_engines.py`
compare the two node by node. A FASTA record is read by the fast reader
(`evehap/adapters/fasta_profile.py`, TASKS.md R13); `EVEHAP_FASTA=reference` selects the
reader it replaced, the reference until it is removed, and
`evehap/adapters/fasta_engines.py` and `scripts/compare_fasta_engines.py` compare the two
profile by profile. A VCF is read by the fast reader, which does not visit a cell that says
only "reference" (`evehap/adapters/vcf_cells.py`, TASKS.md R17); `EVEHAP_VCF=reference`
selects the reader it replaced, the reference until it is removed, and
`evehap/adapters/vcf_engines.py` and `scripts/compare_vcf_engines.py` compare the two sample
by sample. `tests/fixtures/` holds
small public inputs, `validation/` the real-data harness, `pipelines/` Nextflow and Snakemake,
`packaging/` the Bioconda recipe.
`TASKS.md` holds the tasks and the owner's decisions; `SPEC.md` is historical.
