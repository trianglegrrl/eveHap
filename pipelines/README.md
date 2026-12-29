# eveHap pipeline examples

Example Nextflow and Snakemake pipelines that run `evehap classify` on many samples.

eveHap never downloads anything while it classifies. The bundled trees (`rcrs`, the default,
`rsrs` and `rcrs17`) and the bundled rCRS need no network; any other file is given by path. Both
pipelines have a SLURM profile. Nextflow also has PBS/Torque, Docker and Singularity profiles.

## Quick start

### Bundled files

```bash
# The bundled rCRS tree; no network needed
evehap classify sample.bam

# The bundled RSRS tree
evehap classify sample.bam --tree-type rsrs
```

### Downloaded files

```bash
# 1. Download the pinned mitoLeaf tree (6,409 nodes); rCRS is bundled
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree

# 2. Name the downloaded tree
evehap classify sample.bam \
    --tree-type mitoleaf \
    --tree ./evehap_data/mitoleaf_tree.json
```

`evehap download --resource mitoleaf-tree` fetches the mitoLeaf tree at the commit eveHap is
pinned to and checks its sha256. `evehap classify` warns when a file named `mitoleaf_tree.json`
is not that tree. A mitoLeaf tree is read with `--tree-type mitoleaf` and scored with weights
derived from the tree (reads below 5x mean depth: unweighted, `UNWEIGHTED_LOW_DEPTH`). The pipelines always pass a tree type, so set it to `mitoleaf` with the tree: under
the default, `rcrs`, a JSON tree is refused.

### Nextflow

```bash
# Using bundled resources (the rCRS tree; --tree_type rsrs for the RSRS tree)
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --outdir results/

# Using downloaded resources (the mitoLeaf tree)
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --tree_type mitoleaf \
    --tree /path/to/mitoleaf_tree.json \
    --outdir results/

# SLURM cluster, RSRS tree
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    --tree_type rsrs \
    -profile slurm
```

### Snakemake

```bash
cd pipelines/snakemake

# Using bundled resources (the rCRS tree; tree_type=rsrs for the RSRS tree)
snakemake --cores 4 --config \
    input_dir=../../samples

# Using downloaded resources (the mitoLeaf tree)
snakemake --cores 4 --config \
    input_dir=../../samples \
    tree_type=mitoleaf \
    tree=/path/to/mitoleaf_tree.json

# SLURM cluster, RSRS tree
snakemake --profile profiles/slurm --config \
    input_dir=../../samples \
    tree_type=rsrs
```

Snakemake classifies every file in `input_dir` whose name, in any case, ends with a suffix
evehap reads by name: `.bam`, `.cram`, `.vcf`, `.bcf`, `.vcf.gz`, `.vcf.bgz`, `.fasta`, `.fa`,
`.fna`, `.fas`, `.fsa`, those five gzipped (`.fa.gz`), and `.hsd`. Hidden files (a macOS
`._x.bam`) and directories are passed over. The sample id is the name without that suffix and
without a trailing `.chrM`, `.chrMT`, `.MT` or `.mito`, each in any case, as evehap names a BAM
whose read groups name no sample (Nextflow names its outputs the same way); two inputs with one
sample id stop the run. A `.txt` or `.csv` microarray export is not collected, as only its content tells
its format and an input directory often holds READMEs and sample sheets: classify it with
`evehap classify`.

The run prints a warning naming every other file it left out, and goes on; a `.sam` is named
with how to convert it to BAM. Index, checksum and dictionary files (`.bai`, `.crai`, `.csi`,
`.tbi`, `.fai`, `.gzi`, `.md5`, `.sha1`, `.sha256`, `.dict`) are not named, nor, when `outdir`
is `input_dir`, the pipeline's own outputs. On Linux a BAM's index must end in lower-case
`.bai`: `X.BAM` needs `X.BAM.bai`, as htslib does not find `X.BAM.BAI`.

## Downloading files for offline use

```bash
# Download all resources to a directory
evehap download --outdir ./evehap_data/

# Download specific resources
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree --resource mitoleaf-motifs

# Check for updates
evehap download --outdir ./evehap_data/ --check-updates

# Copy to HPC/offline environment
scp -r ./evehap_data/ cluster:~/evehap_data/
```

## Options

### Tree and reference

| `evehap classify` | Nextflow | Snakemake | Description | Default |
|-------------------|----------|-----------|-------------|---------|
| `--tree-type` | `--tree_type` | `tree_type` | `rcrs`, `rsrs` or `rcrs17` (bundled), or `mitoleaf` (a downloaded mitoLeaf tree, given with `--tree`) | `rcrs` |
| `--tree` | `--tree` | `tree` | Path to a tree file: a PhyloTree XML file, or the mitoLeaf JSON tree with `mitoleaf` | the bundled tree |
| `--reference` | `--reference` | `reference` | Deprecated, to be removed in 2.0: it changes nothing, as inputs are read, and CRAMs decoded, with the bundled rCRS, and each run that gives it warns. The pipelines pass it only when set. A FASTA given must still hold the rCRS (alone, in a whole-genome FASTA as `chrM` or `MT`, or elongated as CircularMapper writes it), else exit 2 | not passed |

### Other options

| `evehap classify` | Nextflow | Snakemake | Description | Default |
|-------------------|----------|-----------|-------------|---------|
| `--method` | `--method` | `method` | `auto` or `kulczynski` (the same) | `auto` |
| `--damage-filter` | `--damage_filter` (or `-profile ancient`) | `damage_filter` | Ignore likely ancient-DNA damage at read ends. BAM and CRAM only: with any other input, classify refuses the option | false |
| `--sample-id` | `--sample_id` | not available | Classify only this sample of a multi-sample VCF, HSD or FASTA | every sample |
| `--json-output` | `--json` | `json` | Also write `{sample}.haplogroup.json`, from the same run as the TSV | false |

### Trees

| Name | Haplogroups | Type | Notes |
|------|-------------|------|-------|
| `rcrs` | 6,380 | Bundled | rCRS-rooted, offline-ready, the default |
| `rsrs` | 5,435 | Bundled | RSRS-rooted, offline-ready |
| `rcrs17` | 5,435 | Bundled | PhyloTree Build 17, rCRS-rooted, offline-ready |
| `mitoleaf_tree.json` | 6,409 nodes | Downloaded | `--tree-type mitoleaf`; pinned by `evehap download`; scored with weights derived from the tree |

## Output files

```
results/
├── {sample}.haplogroup.tsv   # Per-sample TSV results
├── {sample}.haplogroup.json  # Per-sample JSON results (only with --json / json: true)
├── all_haplogroups.tsv       # Merged results
├── summary.txt               # Distribution statistics (Snakemake)
├── damage/                   # Damage estimates of BAM and CRAM inputs (Nextflow; Snakemake: the all_damage target)
│   └── {sample}.damage.txt
├── logs/                     # Per-sample logs (Snakemake)
└── reports/                  # Execution report, timeline and trace (Nextflow)
```

Snakemake estimates damage only when asked, with the `all_damage` target:

```bash
snakemake all_damage --cores 4 --config input_dir=../../samples
```

## Clusters and containers

### SLURM

```bash
# Nextflow
nextflow run pipelines/nextflow/main.nf \
    --input 'samples/*.bam' \
    -profile slurm

# Snakemake 8 or newer, with: pip install snakemake-executor-plugin-slurm
snakemake --profile profiles/slurm
```

Both profiles name a placeholder account: set yours in `nextflow.config`
(`clusterOptions = '--account=your_account'`) or `profiles/slurm/config.yaml`
(`slurm_account`).

### PBS/Torque

```bash
nextflow run pipelines/nextflow/main.nf --input 'samples/*.bam' -profile pbs
```

### Conda

Both pipelines can install the evehap release they came with from bioconda: `-profile conda`
(Nextflow, `params.evehap_version`) or `--use-conda` (Snakemake, `envs/evehap.yaml`).

### Docker/Singularity

These profiles need an image, given with `--container IMAGE`: for example the biocontainer of
the release you want (`quay.io/biocontainers/evehap`).

```bash
# Docker
nextflow run pipelines/nextflow/main.nf --input 'samples/*.bam' --container IMAGE -profile docker

# Singularity (HPC-friendly)
nextflow run pipelines/nextflow/main.nf --input 'samples/*.bam' --container IMAGE -profile singularity
```

## Example: many samples on SLURM

```bash
# 1. Download the files (on a machine with network access)
evehap download --outdir /shared/evehap_data/ --resource mitoleaf-tree

# 2. Classify every BAM on SLURM
nextflow run pipelines/nextflow/main.nf \
    --input '/data/samples/*.bam' \
    --outdir /scratch/results/ \
    --tree_type mitoleaf \
    --tree /shared/evehap_data/mitoleaf_tree.json \
    -profile slurm \
    -resume

# 3. Check progress: the trace gains a line as each task finishes
tail -f /scratch/results/reports/trace.txt
```

## Troubleshooting

### Choosing a tree

Without options, `evehap classify` uses the bundled rCRS tree and reference. `--tree-type rsrs`
selects the bundled RSRS tree, `--tree-type rcrs17` the bundled PhyloTree Build 17 rCRS tree, and `--tree-type mitoleaf` a downloaded mitoLeaf tree.
`--tree` takes a path to another tree file. `--reference` is deprecated (see below).

```bash
# Use bundled resources (the rCRS tree)
evehap classify sample.bam

# Or use downloaded files
evehap classify sample.bam --tree-type mitoleaf --tree ./data/mitoleaf_tree.json
```

### "Tree file not found"

The pipelines give `--tree` a path. (On the command line `--tree` also takes the file name of a
tree in eveHap's data directory; the pipelines do not use that.)
Check that the path exists, or leave the option out to use the bundled file; `--tree-type
rcrs`, `rsrs` or `rcrs17` chooses a bundled tree.

```bash
# List the bundled files
evehap version

# List and download the downloadable files
evehap download --outdir ./evehap_data/ --list
evehap download --outdir ./evehap_data/
```

### Large multi-sample VCFs

`evehap classify` reads a multi-sample VCF 64 samples per pass over its records, so memory
does not grow with the number of samples. To classify one sample only, give `--sample-id`:

```bash
evehap classify large.vcf.gz --sample-id SAMPLE001
```
