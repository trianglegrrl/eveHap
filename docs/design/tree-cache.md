# R2: the tree cache

Draft 2, 2026-12-29, after review (adversarial reviewer, then a challenger: 3 findings
held, 2 were corrected, 2 parts were cut as not required).

**Outcome of the review:** make the build cheaper first (option 3, now task R10), and build
the cache only if R9 shows that start-up still matters. R9's "after R2" is in an owner
decision, so deferring the cache is the owner's to decide. The design below stands for when
the cache is built, with the review's corrections worked in.

## What it is for

Every `evehap classify` process rebuilds the same tables from the tree before it can call a
sample. Nextflow and Snakemake start one process per input, so a batch pays it once an input.

Measured at `fedd1cd` on the laptop, one HSD sample on the rCRS tree, 1.4 s in all:

| Step | Seconds (under cProfile, total 2.3) |
|---|---|
| Reading the tree file (`Phylotree.load`) | 0.23 |
| Tree spellings (`read_in_tree_notation`: both replays of 6,381 nodes, `tree_clusters`) | 1.49 |
| Rooting (`root_tree`, after R7) | 0.41 |
| Scorer tables (`_tables`, R5) | 0.24 |

Pickling the scorer with its tree and tables (9.6 MB) takes 0.08 s; loading it takes 0.13 s.
So a warm cache should bring a one-sample run from about 1.4 s to about 0.3 s on the laptop.
R1 measured 3.8 s for the same tables on popmix-fast before R7.

What it does not help: one process over many samples (the 2,534-sample VCF pays it once in
369 s). For 100 BAMs one process each it is about 3 of 34 s a BAM.

## Options

1. **A cache file in the user's cache directory, written on first use** (recommended, below).
2. **Tables built when the wheel is built and shipped in it.** No write at run time and it
   works in a fresh Docker container, which option 1 does not. But it covers only the bundled
   trees, not mitoLeaf or a `--tree` file. It also
   puts about 30 MB of generated files in the wheel, or a build hook that Bioconda must run.
3. **No cache: make the build cheaper.** The two replays of each node share their first half
   (`_replay` runs 12,764 times for 6,381 nodes), and `_unchanged_reference` copies the
   16,569-base reference once a node (0.32 s). Perhaps 0.4 to 0.6 s of the 1.2 s, with no new
   surface. Worth doing whatever is decided here, since a cold run pays it; it does not reach
   0.3 s.

Draft 1 recommended option 1 first. The review reversed the order: option 3 gives equal
tables in about half the build time with no new surface (the challenger measured the rCRS
build at 1.17 s now, 0.70 s with the two fixes and 0.59 s with a cheaper `_base_at`, the
tables' digests identical on four trees), and after it a cache saves about 0.5 s a process
on the laptop. Users run VCF, then BAM, most (owner, 2026-12-12, R1), where start-up is a
small share.

## Design

**What is stored.** One file per key holding the loaded `Phylotree`, the scorer's per-node
states and tables, the `Rooting`, the tree's `Cluster`s, and the warnings that loading the
tree said (they are said again on a warm run, since B19 says them always). Not the per-node
alleles for deletion placement, which few runs need.

**Format.** `pickle`, protocol 5. `Rooting` and `Cluster` hold `mappingproxy` fields, which
pickle refuses; they get a `__reduce__` that rebuilds them. A pickle can run code when it is
loaded, so a file is read only if it and its directory belong to the current user and neither
is writable by anyone else; otherwise the run builds as now and says nothing unless `--debug`.
This is the trust the user's own site-packages already has.

**Key.** The file name is the SHA-256 of, in order: a cache-format number; the Python
major.minor; the bytes of every `.py` file in the installed `evehap` package (80 files, a few
milliseconds), so a development checkout that changes code without changing `__version__`
never reads another commit's tables, hashed once when the package is imported, so the key
names the code in memory and not what is on disk later (a notebook left open across an
upgrade would otherwise save old tables under the new code's name); the bytes of the tree
file, the same bytes that are parsed; the bytes of the weights
file; the `--root` choice; the bundled reference's bytes. Anything that changes the tables
changes the name, so a stale file is never opened; it is only left behind.

**Where.** `$EVEHAP_CACHE_DIR`, else `$XDG_CACHE_HOME/evehap`, else `~/Library/Caches/evehap`
on macOS and `~/.cache/evehap` elsewhere; created mode 700. No new dependency.

**Writing.** On a miss the run builds as now, then builds the rooting and clusters if no
sample needed them, writes to a temporary file in the same directory and renames it into
place, so two processes writing at once each leave a whole file. If the directory cannot be
made or written (a read-only home in a container), the run goes on without a cache. After a
write, files beyond the 8 newest are deleted.

**The file starts with the SHA-256 of its payload,** checked before anything is unpickled:
in the review, 25 of 60 single flipped bits gave a pickle that loaded with different tables
and no error. The ownership check is made with `fstat` on the file already opened.

**Any failure to read** (truncated, unreadable, checksum or type wrong) means build as now and
write again. A cache problem never fails a run and never changes a call.

**Switching it off.** `EVEHAP_NO_CACHE=1`, and `evehap classify --no-cache`. `tests/conftest.py`
sets the variable for the whole suite, so tests build from source except the cache's own.

**Python API.** `evehap.api.classify` uses the same cache through the same loader.

## Proof

- A loaded cache equals a fresh build: tree, per-node states, tables, rooting and clusters
  compared with `==` on rcrs, rsrs and rcrs17 (the comparison R7 used for `Rooting`).
- Each key input changes the name: one test per input.
- A file that is truncated, has one byte flipped, is owned by another user, or is in a
  group-writable directory is not read, and the run's calls equal an uncached run's.
- Two processes started together on an empty cache both finish with equal output.
- The standing comparison on popmix-fast, each set run three ways (no cache, cold, warm), every
  field from `sample_id` to `tied_nodes`: the 1000 Genomes VCF and FASTA on three trees, the
  AADR, HGDP and NYGC BAM sets, and the truth simulation; 0 differ.
- Time and peak memory, one-sample runs and 100 BAMs one process each, no cache against warm.

## Where it helps, and where not

By default the cache helps local and conda runs. A fresh Docker container has no cache, and
since Nextflow 23.10 a Singularity container does not mount the home directory unless
`NXF_SINGULARITY_HOME_MOUNT=true`; the repo's Singularity profile sets only `autoMounts`.
For either container profile the pipeline would have to mount a directory and set
`EVEHAP_CACHE_DIR`.

## Questions the review answered

1. Option 1 first? No: option 3, then measure in R9, then decide.
2. Pickle? Yes, with the payload checksum, a private directory and the `fstat` check. Plain
   data would add rebuilding code, another place for a wrong table.
3. Source hash or `__version__`? The source hash alone, taken at import; it covers the file
   that holds `__version__`.

## For the owner

May R9 run before R2, with the cache built only if R9 shows start-up still matters? R9's
decision of 2026-12-28 says the margin is "measured after R2 and R4 to R8".
