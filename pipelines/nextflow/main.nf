#!/usr/bin/env nextflow

/*
 * eveHap - mtDNA Haplogroup Classification Pipeline
 *
 * Example Nextflow workflow for batch haplogroup classification.
 * Designed for HPC and cloud environments.
 *
 * Usage:
 *   nextflow run main.nf --input 'samples/*.bam' --outdir results/
 *   nextflow run main.nf --input 'samples/*.bam' --tree_type rsrs --outdir results/
 *   nextflow run main.nf --input 'samples/*.vcf.gz' --tree_type mitoleaf --tree /path/to/mitoleaf_tree.json
 */

nextflow.enable.dsl=2

// Parameters - only input is required
params.input = null                          // Input files (glob pattern)
params.outdir = 'results'                    // Output directory
params.tree_type = 'rcrs'                    // 'rcrs' (default) or 'rsrs' (bundled), or 'mitoleaf' (with --tree)
params.tree = null                           // Optional: path to a custom tree file
params.reference = null                      // Deprecated (removed in 2.0): changes nothing; passed only when set
params.method = 'auto'                       // Classification method
params.damage_filter = false                 // Ancient DNA damage filtering; BAM and CRAM inputs only
params.sample_id = null                      // One sample of a multi-sample VCF, HSD or FASTA
params.json = false                          // Also write a JSON result per sample (a second run of evehap)
params.evehap_version = null                 // The evehap release the conda profile installs (nextflow.config)
params.container = null                      // The evehap image, for -profile docker or singularity

// A value quoted for the shell: a path or sample id may hold a space or a quote
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

// The sample id: the file name without its extension and without a trailing .chrM/.chrMT/.MT
def sampleIdOf(file) {
    file.name
        .replaceAll(/\.(bam|cram|vcf\.gz|vcf|fasta|fa)$/, '')
        .replaceAll(/\.(chrM|chrMT|MT)$/, '')
}

// The index beside an input, if any: staged next to the input so evehap finds it
def indexFiles(file) {
    def names = []
    if (file.name.endsWith('.bam')) {
        names = ["${file.name}.bai", "${file.name}.csi", "${file.baseName}.bai"]
    } else if (file.name.endsWith('.cram')) {
        names = ["${file.name}.crai", "${file.baseName}.crai"]
    } else if (file.name.endsWith('.vcf.gz')) {
        names = ["${file.name}.tbi", "${file.name}.csi"]
    }
    names.collect { file.resolveSibling(it) }.findAll { it.exists() }
}

// Validate inputs
if (!params.input) {
    error """
    ════════════════════════════════════════════════════════════════════
    ERROR: --input is required

    Please provide input files:
      nextflow run main.nf --input 'samples/*.bam'
    ════════════════════════════════════════════════════════════════════
    """
}

if (!(params.tree_type in ['rcrs', 'rsrs', 'mitoleaf'])) {
    error """
    ════════════════════════════════════════════════════════════════════
    ERROR: --tree_type must be rcrs, rsrs or mitoleaf, not '${params.tree_type}'

    Options:
      --tree_type rcrs            Bundled rCRS tree (the default)
      --tree_type rsrs            Bundled RSRS tree
      --tree /path/to/tree.xml    A custom PhyloTree XML file (with the rcrs weights
                                  unless --tree_type rsrs)
      --tree_type mitoleaf        The mitoLeaf tree, given with --tree

    To download the mitoLeaf tree (6,409 nodes):
      evehap download --outdir ./evehap_data/ --resource mitoleaf-tree
      nextflow run main.nf --tree_type mitoleaf --tree ./evehap_data/mitoleaf_tree.json ...
    ════════════════════════════════════════════════════════════════════
    """
}

if (params.tree_type == 'mitoleaf' && !params.tree) {
    error """
    ════════════════════════════════════════════════════════════════════
    ERROR: --tree_type mitoleaf needs a tree: give --tree with the mitoLeaf tree file

    To download it:
      evehap download --outdir ./evehap_data/ --resource mitoleaf-tree
      nextflow run main.nf --tree_type mitoleaf --tree ./evehap_data/mitoleaf_tree.json ...
    ════════════════════════════════════════════════════════════════════
    """
}

if (workflow.containerEngine && !params.container) {
    error """
    ════════════════════════════════════════════════════════════════════
    ERROR: -profile docker and singularity need --container

    Give the evehap image to run, for example the biocontainer of the release
    you want (quay.io/biocontainers/evehap, under the tag bioconda built):
      nextflow run main.nf --input 'samples/*.bam' --container IMAGE -profile docker
    ════════════════════════════════════════════════════════════════════
    """
}

// Log parameters
log.info """
╔═══════════════════════════════════════════════╗
║           eveHap Haplogroup Pipeline          ║
╚═══════════════════════════════════════════════╝

Input files  : ${params.input}
Output dir   : ${params.outdir}
Tree type    : ${params.tree_type}
Tree         : ${params.tree ?: 'bundled'}
Reference    : ${params.reference ?: 'bundled rCRS'}
Method       : ${params.method}
Damage filter: ${params.damage_filter}
JSON results : ${params.json}
"""

// Processes
process EVEHAP_CLASSIFY {
    tag "${sample_id}"
    publishDir "${params.outdir}", mode: 'copy'

    conda "bioconda::evehap=${params.evehap_version}"

    input:
    tuple val(sample_id), path(input_file), path(index_files)

    output:
    tuple val(sample_id), path("${sample_id}.haplogroup.tsv"), emit: results
    path "${sample_id}.haplogroup.json", optional: true, emit: json

    script:
    def tree_type_opt = "--tree-type ${shellQuote(params.tree_type)}"
    def tree_opt = params.tree ? "--tree ${shellQuote(params.tree)}" : ""
    def ref_opt = params.reference ? "--reference ${shellQuote(params.reference)}" : ""
    def method_opt = "--method ${shellQuote(params.method)}"
    def damage_opt = params.damage_filter ? "--damage-filter" : ""
    def sample_opt = params.sample_id ? "--sample-id ${shellQuote(params.sample_id)}" : ""
    // After "--": an input staged as -x.bam is a path, not an option
    def input_arg = shellQuote(input_file)
    def tsv_out = shellQuote("${sample_id}.haplogroup.tsv")
    def json_out = shellQuote("${sample_id}.haplogroup.json")

    // The JSON result is a second run of evehap, so it is asked for (--json)
    def json_cmd = params.json ? """
    evehap classify \\
        ${tree_type_opt} \\
        ${tree_opt} \\
        ${ref_opt} \\
        ${method_opt} \\
        ${damage_opt} \\
        ${sample_opt} \\
        --output-format json \\
        -o ${json_out} \\
        -q \\
        -- ${input_arg}
    """ : ""

    """
    evehap classify \\
        ${tree_type_opt} \\
        ${tree_opt} \\
        ${ref_opt} \\
        ${method_opt} \\
        ${damage_opt} \\
        ${sample_opt} \\
        --output-format tsv \\
        -o ${tsv_out} \\
        -q \\
        -- ${input_arg}
    ${json_cmd}
    """
}

process EVEHAP_DAMAGE {
    tag "${sample_id}"
    publishDir "${params.outdir}/damage", mode: 'copy'

    conda "bioconda::evehap=${params.evehap_version}"

    input:
    tuple val(sample_id), path(bam_file), path(index_files)

    output:
    tuple val(sample_id), path("${sample_id}.damage.txt"), emit: damage

    when:
    bam_file.extension == 'bam' || bam_file.extension == 'cram'

    script:
    """
    evehap damage -- ${shellQuote(bam_file)} > ${shellQuote("${sample_id}.damage.txt")}
    """
}

process MERGE_RESULTS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path tsv_files

    output:
    path "all_haplogroups.tsv"

    script:
    """
    # Merge all TSV files, keeping header from first file only. awk ends each line with
    # a newline, whether or not a file ends with one
    awk 'FNR > 1 || NR == 1' *.haplogroup.tsv > all_haplogroups.tsv
    """
}

// Workflow
workflow {
    // Create input channel
    // Two inputs with one sample id would write one result file twice: refuse them
    Channel
        .fromPath(params.input)
        .map { file -> tuple(sampleIdOf(file), file, indexFiles(file)) }
        .toList()
        .flatMap { samples ->
            def clashes = samples.groupBy { it[0] }.findAll { id, rows -> rows.size() > 1 }
            if (clashes) {
                def lines = clashes.collect { id, rows -> "  ${id}: ${rows.collect { it[1] }.join(', ')}" }
                throw new nextflow.exception.AbortOperationException(
                    "More than one input has the same sample id:\n${lines.join('\n')}"
                )
            }
            samples
        }
        .set { input_ch }

    // Run classification
    EVEHAP_CLASSIFY(input_ch)

    // Estimate damage for BAM and CRAM inputs
    input_ch
        .filter { sample_id, file, index_files ->
            file.extension == 'bam' || file.extension == 'cram'
        }
        .set { bam_ch }
    EVEHAP_DAMAGE(bam_ch)

    // Merge results
    EVEHAP_CLASSIFY.out.results
        .map { sample_id, tsv -> tsv }
        .collect()
        .set { all_tsvs }

    MERGE_RESULTS(all_tsvs)
}

// Completion handler
workflow.onComplete {
    log.info """
    ════════════════════════════════════════════════
    Pipeline completed!
    Results: ${params.outdir}/all_haplogroups.tsv
    ════════════════════════════════════════════════
    """.stripIndent()
}
