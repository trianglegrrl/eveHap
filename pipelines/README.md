# eveHap Pipeline Examples

Example Nextflow and Snakemake pipelines for classifying many samples.

## Features

- **Pipeline-friendly**: no hidden auto-downloads; custom files are given by path
- **Offline-ready**: Use the bundled trees (`rcrs`, the default, or `rsrs`) and rCRS, or pre-downloaded files
- **HPC-ready**: SLURM profiles for both pipelines; a PBS/Torque profile for Nextflow
- **Container support**: Docker and Singularity profiles for Nextflow

## Quick Start

### Using Bundled Resources (Offline-Ready)

```bash
# Bundled resources require NO internet access (the rCRS tree)
evehap classify sample.bam

# The bundled RSRS tree
evehap classify sample.bam --tree-type rsrs
```

### Using Downloaded Resources

```bash
# 1. Download the pinned mitoLeaf tree (6400+ haplogroups) and rCRS
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree --resource rcrs

# 2. Use downloaded files explicitly
evehap classify sample.bam \
    --tree-type mitoleaf \
    --tree ./evehap_data/mitoleaf_tree.json \
    --reference ./evehap_data/rCRS.fasta
```

`evehap download --resource mitoleaf-tree` fetches the mitoLeaf tree at the commit eveHap is
pinned to and checks its sha256; `evehap classify` warns when a file named `mitoleaf_tree.json`
is not that one. A mitoLeaf tree is read with `--tree-type mitoleaf` and scored without weights.
A pipeline always passes its tree type, so give `mitoleaf` with the tree: with the default
`rcrs`, a JSON tree is refused.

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
    --reference /path/to/rCRS.fasta \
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
    tree=/path/to/mitoleaf_tree.json \
    reference=/path/to/rCRS.fasta

# SLURM cluster, RSRS tree
snakemake --profile profiles/slurm --config \
    input_dir=../../samples \
    tree_type=rsrs
```

## Download Resources for Offline Use

```bash
# Download all resources to a directory
evehap download --outdir ./evehap_data/

# Download specific resources
evehap download --outdir ./evehap_data/ --resource mitoleaf-tree --resource rcrs

# Check for updates
evehap download --outdir ./evehap_data/ --check-updates

# Copy to HPC/offline environment
scp -r ./evehap_data/ cluster:~/evehap_data/
```

## Configuration Options

### Tree and Reference

| `evehap classify` | Nextflow | Snakemake | Description | Default |
|-------------------|----------|-----------|-------------|---------|
| `--tree-type` | `--tree_type` | `tree_type` | `rcrs` or `rsrs` (bundled), or `mitoleaf` (a downloaded mitoLeaf tree, given with `--tree`) | `rcrs` |
| `--tree` | `--tree` | `tree` | Path to a tree file: a PhyloTree XML file, or the mitoLeaf JSON tree with `mitoleaf` | the bundled tree |
| `--reference` | `--reference` | `reference` | Path to a reference FASTA, or `rcrs` for the bundled rCRS | the bundled rCRS |

### Optional Arguments

| `evehap classify` | Nextflow | Snakemake | Description | Default |
|-------------------|----------|-----------|-------------|---------|
| `--method` | `--method` | `method` | `auto` or `kulczynski` (the same) | `auto` |
| `--damage-filter` | `--damage_filter` (or `-profile ancient`) | `damage_filter` | Ignore likely ancient-DNA damage at read ends. BAM and CRAM only: with any other input, classify refuses the option | false |
| `--sample-id` | `--sample_id` | not available | Classify only this sample of a multi-sample VCF, HSD or FASTA | every sample |
| `--output-format json` | `--json` | `json` | Also write `{sample}.haplogroup.json`: a second run of evehap per sample | false |

### Available Trees

| Name | Haplogroups | Type | Notes |
|------|-------------|------|-------|
| `rcrs` | 6,380 | Bundled | rCRS-rooted, offline-ready, the default |
| `rsrs` | 5,435 | Bundled | RSRS-rooted, offline-ready |
| `mitoleaf_tree.json` | 6,409 nodes | Downloaded | `--tree-type mitoleaf`; pinned by `evehap download`; scored without weights |

## Output Files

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

## HPC Integration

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

Snakemake estimates damage only when asked, with the `all_damage` target:

```bash
snakemake all_damage --cores 4 --config input_dir=../../samples
```

### PBS/Torque

```bash
nextflow run pipelines/nextflow/main.nf --input 'samples/*.bam' -profile pbs
```

### Conda

Both pipelines can install the evehap release they came with from bioconda: `-profile conda`
(Nextflow, `params.evehap_version`) or `--use-conda` (Snakemake, `envs/evehap.yaml`).

### Docker/Singularity

The profiles need the image: `--container IMAGE`, for example the biocontainer of the release you
want (`quay.io/biocontainers/evehap`).

```bash
# Docker
nextflow run pipelines/nextflow/main.nf --input 'samples/*.bam' --container IMAGE -profile docker

# Singularity (HPC-friendly)
nextflow run pipelines/nextflow/main.nf --input 'samples/*.bam' --container IMAGE -profile singularity
```

## Example: Large-Scale Analysis

```bash
# 1. Download resources (on machine with internet)
evehap download --outdir /shared/evehap_data/ --resource mitoleaf-tree --resource rcrs

# 2. Run on 1000 samples with SLURM
nextflow run pipelines/nextflow/main.nf \
    --input '/data/samples/*.bam' \
    --outdir /scratch/results/ \
    --tree_type mitoleaf \
    --tree /shared/evehap_data/mitoleaf_tree.json \
    --reference /shared/evehap_data/rCRS.fasta \
    -profile slurm \
    -resume

# 3. Check progress: the trace gains a line as each task finishes
tail -f /scratch/results/reports/trace.txt
```

## Troubleshooting

### Choosing a tree

Without options, `evehap classify` uses the bundled rCRS tree and reference. `--tree-type rsrs`
selects the bundled RSRS tree, and `--tree-type mitoleaf` a downloaded mitoLeaf tree;
`--tree` and `--reference` take paths to other files (`--reference rcrs` also names the
bundled rCRS):

```bash
# Use bundled resources (the rCRS tree)
evehap classify sample.bam

# Or use downloaded files
evehap classify sample.bam --tree-type mitoleaf --tree ./data/mitoleaf_tree.json --reference ./data/rCRS.fasta
```

### "Tree file not found"

`--tree` takes a path, not a name, and `--reference` a path or `rcrs` (the bundled rCRS):
make sure the path exists, or leave them out for the bundled files (`--tree-type rcrs` or
`rsrs` chooses the bundled tree):

```bash
# Check what's bundled
evehap version

# Download resources
evehap download --outdir ./evehap_data/ --list
evehap download --outdir ./evehap_data/
```

### Large multi-sample VCFs

`evehap classify` reads a multi-sample VCF 64 samples per pass over its records, so memory
does not grow with the number of samples. To classify one sample only, give `--sample-id`:

```bash
evehap classify large.vcf.gz --sample-id SAMPLE001
```
