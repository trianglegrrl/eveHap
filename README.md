# eveHap

**Universal mtDNA Haplogroup Classifier**

eveHap classifies mitochondrial DNA (mtDNA) haplogroups. It is a Python program modelled on
[Haplogrep 3](https://haplogrep.readthedocs.io/) and uses Haplogrep 3's phylogenetic trees and
weights. It reads modern and ancient DNA, low-depth BAM files included, and says how much of each
call the data support.

eveHap is one of three tools built for pipelines and AI agents: eveHap calls mtDNA
haplogroups, [yallHap](https://github.com/trianglegrrl/yallHap) calls Y-chromosome haplogroups,
and [popmix](https://github.com/trianglegrrl/popmix) runs population-genetics analyses such as
f-statistics, qpAdm and PCA. Each runs from the command line or from Python. Each also ships a
skill that tells an agent such as Claude Code which command answers which question. Each tool's
test suite runs the skill's examples and checks the skill against the command line, so the skill
matches the installed version.

## What it does

| Question | Command |
|----------|---------|
| Which mtDNA haplogroup does each sample carry? | `evehap classify` |
| Is this library ancient, and which filter options suit it? | `evehap damage` |
| What is in this input or tree file? | `evehap info` |
| Where do I get the mitoLeaf tree? | `evehap download` |
| Which version is this, and what is bundled? | `evehap version` |

eveHap reads BAM, CRAM, VCF and gVCF, FASTA, HSD, and consumer genotyping exports (23andMe,
AncestryDNA). It scores haplogroups by the Kulczynski measure, as Haplogrep 3 does. When the data
are incomplete, the call backs off to the deepest ancestor the data support, or is `NA`. Each
call comes with a score, a quality label, the counts of evidence behind it, coverage, depth and
warnings, as TSV, JSON or text.

eveHap bundles the `rcrs` and `rsrs` trees and the rCRS and RSRS sequences. It downloads nothing
unless you run `evehap download`, so a pipeline runs offline. The mitoLeaf tree is an optional
download: `evehap classify --tree-type mitoleaf` then finds it in the data directory, or takes
its path with `--tree`. `evehap download` can also fetch the mitoLeaf tree at another version or
a tree file from a URL ([download](https://github.com/trianglegrrl/eveHap/blob/main/docs/cli.md#download));
a tree other than the bundled ones and the pinned mitoLeaf tree can move calls.

## Install

```bash
pip install evehap
conda install -c bioconda evehap   # once the 2.0.0rc2 package is built there
```

eveHap needs Python 3.11 or later. It has a wheel for Linux x86-64 and Linux aarch64 with glibc
and for macOS arm64. Elsewhere (an Intel Mac, Windows, musl Linux such as Alpine) pip builds it
from source, which compiles a Rust module: with your own cargo if one is on the path (Rust 1.91
or newer), and otherwise the build backend, maturin, downloads Rust into your user cache folder
(through the puccinialin package). Either way the Rust compiler needs the system's C linker.

On x86-64, pip also installs parasail, which judges a FASTA
record's strand faster. parasail 1.3.4 has wheels for x86-64 Linux with glibc, Intel macOS and
Windows. On musl Linux such as Alpine, it has none, so pip builds it from source and needs a C
compiler and autotools. On other machines pip does not install it, and Biopython gives the same
result. Bioconda has parasail for every machine.

## A quick look

A complete sequence from the 1000 Genomes test fixture:

```bash
evehap classify tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz --sample-id HG00140 --output-format text -q
```

```
Input: tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz
Sample: HG00140
  Haplogroup: H4a1a4b
  Score: 0.966
  Quality: high
  Method: kulczynski
  Tree: rcrs
  Coverage: 0.99994
```

A BAM with 7.7% of the genome covered, at 1.2x mean depth:

```bash
evehap classify tests/fixtures/ERR1341839.chrM.bam --output-format text -q
```

```
Input: tests/fixtures/ERR1341839.chrM.bam
Sample: ERR1341839
  Haplogroup: L3'4'6
  Backed off from: L3'4
  Best-scoring: H5a2a, L4b1, K1a1b1*2
  Score: 0.178
  Quality: low
  Method: kulczynski
  Tree: rcrs
  Coverage: 0.07731
  Warnings: LOW_COVERAGE, LOW_DEPTH, BACKED_OFF
```

Three haplogroups tie for the best score. The reads do not support their common ancestor, L3'4,
so the call backs off to L3'4'6 and says so, with a low score and quality. More examples:

```bash
evehap damage ancient.bam
evehap classify ancient.bam --tree-type rsrs --damage-filter
evehap classify *.bam -o results.tsv --json-output results.json
```

The [documentation](https://github.com/trianglegrrl/eveHap/blob/main/docs/README.md) covers
every command and option, the input formats, every output field and warning code, the method,
the thresholds and the Python API. `evehap <command> --help` documents every option, and
[pipelines/](https://github.com/trianglegrrl/eveHap/blob/main/pipelines/README.md) has Nextflow
and Snakemake workflows.

## How much to trust it

Simulated samples have a known haplogroup, so they measure accuracy. Real samples have none, so
they measure agreement with another call on the same sample:

| Data | Compared with | Same call | Ancestor of it | Wrong or other lineage |
|------|---------------|-----------|----------------|------------------------|
| Simulated BAM, 1x | the truth | 68.5% | 31.2% | 0.26% |
| Simulated BAM, 5x | the truth | 98.9% | 1.1% | 0.04% |
| Simulated, HVS-I only | the truth | 31.0% | 68.6% | 0.00% |
| 1000 Genomes FASTA, 2,534 people | Haplogrep 3 | 96.7% | 1.5% | 0.0% |
| HGDP BAM, 828 people | Haplogrep 3 | 95.3% | 1.7% | 0.2% |
| AADR, 97 ancient people | AADR's listed haplogroup | 59.8% | 22.7% | 4.1% |

The real-data rows were measured at commit `331e8ff`. The 1000 Genomes figure is 2,451 of
2,534, 96.7% (95% interval 96.0 to 97.3). It was 91.5% (2,318 of 2,534) at commit `20131fb`, in
the release candidate's proof (`validation/results/rc1/README.md`), before a haplogroup's branch
on complete input was taken as supported when more of its sites are for it than against
(TASKS.md A42): that change moved 142 calls on this set, each to a descendant of the old call
(`validation/results/a42/moved_calls.tsv`), 136 agreements gained and 3 lost to calls more
specific than Haplogrep 3's. Before that it was 93.0% (2,357 of 2,534) at commit `b9cabb9`,
before eveHap counted an insertion or deletion of several bases once (TASKS.md A34), which
moved 43 calls (`validation/results/a34/moved_calls.tsv`), 41 agreements lost and 2 gained.
This is agreement with another tool, not accuracy: on the matching VCF 42 samples moved with
A34, and the 30x reads show the deletion in all 42 (`validation/results/a34/README.md`).

The rest of each row is no call, or a call more specific than the other. The simulated rows mix
both bundled trees; the real-data rows use the `rcrs` tree.
[docs/accuracy.md](https://github.com/trianglegrrl/eveHap/blob/main/docs/accuracy.md) has the
full tables: every depth, error rate, damage level and data set, with 95% intervals and the
commands that rerun them.
[DEVIATIONS.md](https://github.com/trianglegrrl/eveHap/blob/main/DEVIATIONS.md) lists every place
where a call can differ from Haplogrep 3's by design, with its reason and tests.

Less data gives more ancestor calls, not more wrong ones. The score ranks calls. It is not a
probability, and has not been calibrated. The simulations assume the tree is right and errors
are independent. Real samples have private variants, contamination, heteroplasmy and alignment
errors, and will do worse. At 0.1x most calls are an ancestor or `NA`, so use them for major
clades only. On ancient DNA, AADR's haplogroups are published or automatic calls, not truth.

## Agent skill

eveHap ships a skill for Claude Code and other agents, in
[evehap/skill/](https://github.com/trianglegrrl/eveHap/tree/main/evehap/skill): which command
answers which question, every option with its default, how to read the output and its warning
codes, examples and caveats, and the Python API. Its examples run in the test suite, and a test
fails when a command or option is missing from it.

```bash
evehap install-skill          # into ~/.claude/skills/evehap
evehap install-skill --force  # after upgrading eveHap
```

## Building from source

```bash
git clone https://github.com/trianglegrrl/eveHap
cd eveHap
pip install -e ".[dev]"
```

The install compiles the Rust module `evehap._core`. With [rustup](https://rustup.rs), the
checkout's `rust-toolchain.toml` picks the compiler; any other cargo must be Rust 1.91 or newer.
With no cargo on the path, maturin downloads Rust into your user cache folder (through the
puccinialin package); set `MATURIN_NO_INSTALL_RUST=1` to have the build stop there instead.

[AGENTS.md](https://github.com/trianglegrrl/eveHap/blob/main/AGENTS.md) gives the test tiers,
lint, the layout of the repository and the rules for changes.

## Citation

If you use eveHap, please cite both eveHap and Haplogrep 3, and the trees you used.
[Phylogenetic trees](https://github.com/trianglegrrl/eveHap/blob/main/docs/method.md#phylogenetic-trees)
lists their citations.

**Haplogrep 3** (the classification method and the trees' data):
> Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3 - an interactive
> haplogroup classification and analysis platform. Nucleic Acids Res. 2023.
> https://doi.org/10.1093/nar/gkad284

**eveHap**:
> Hardie A. eveHap: Universal mtDNA Haplogroup Classifier. Zenodo.
> https://doi.org/10.5281/zenodo.25009977

That DOI covers every version and resolves to the newest; to cite 1.0.0 alone, use
https://doi.org/10.5281/zenodo.25009978. GitHub's "Cite this repository" button gives the
same from `CITATION.cff`.

eveHap implements the haplogroup classification method of the Haplogrep team at the Medical
University of Innsbruck, and uses their trees and weights, with thanks.

## License

MIT; see [LICENSE](https://github.com/trianglegrrl/eveHap/blob/main/LICENSE). The bundled trees
and weights are MIT-licensed work of the Institute of Genetic Epidemiology. Their notice, and the
source of every bundled data file, are in
[evehap/data/NOTICE](https://github.com/trianglegrrl/eveHap/blob/main/evehap/data/NOTICE).
The compiled module holds code from Rust crates and the Rust standard library; their licences
(MIT or Apache-2.0 for the most part) are in
[THIRDPARTY-LICENSES](https://github.com/trianglegrrl/eveHap/blob/main/THIRDPARTY-LICENSES),
which every wheel and the sdist carry.

Releases 0.1.1 and 0.1.2 were published under the PolyForm Noncommercial License 1.0.0; 1.0.0
and later are MIT.

### Third-party files in the source tree

These are in the git repository and the source archive, not in the wheel or the sdist:

- `tests/fixtures/mitoleaf/tree-fragment.json`: 56 nodes of the mitoLeaf tree (forensicgenomics/mitoLeaf,
  commit 25b6076), under the Mozilla Public License 2.0, copyright 2024 Noah Hurmer & mitoLEAF. Its
  source, sha256 and what was kept are in [tests/fixtures/mitoleaf/README.md](https://github.com/trianglegrrl/eveHap/blob/main/tests/fixtures/mitoleaf/README.md).
- `tests/fixtures/ERR1341819.chrM.bam` and `ERR1341839.chrM.bam`: the mtDNA reads of two ENA runs of
  study PRJEB13123 (Fu et al. 2016, "The genetic history of Ice Age Europe"), shared by ENA
  without restriction. Runs, samples, terms and sha256 are in
  [tests/fixtures/README.md](https://github.com/trianglegrrl/eveHap/blob/main/tests/fixtures/README.md).
