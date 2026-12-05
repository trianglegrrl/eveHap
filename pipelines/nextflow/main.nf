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
 *   nextflow run main.nf --input 'samples/*.vcf.gz' --tree /path/to/tree.json --reference /path/to/ref.fasta
 */

nextflow.enable.dsl=2

// Parameters - only input is required
params.input = null                          // Input files (glob pattern)
params.outdir = 'results'                    // Output directory
params.tree_type = 'rcrs'                    // Bundled tree: 'rcrs' (default) or 'rsrs'
params.tree = null                           // Optional: path to a custom tree file
params.reference = null                      // Optional: path to a reference FASTA (default: bundled rCRS)
params.method = 'auto'                       // Classification method
params.damage_filter = false                 // Enable damage filtering
params.sample_id = null                      // Sample ID for multi-sample VCF

// A value quoted for the shell: a path or sample id may hold a space or a quote
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\"'\"'") + "'"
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

if (!(params.tree_type in ['rcrs', 'rsrs'])) {
    error """
    ════════════════════════════════════════════════════════════════════
    ERROR: --tree_type must be rcrs or rsrs, not '${params.tree_type}'

    Options:
      --tree_type rcrs            Bundled rCRS tree (the default)
      --tree_type rsrs            Bundled RSRS tree
      --tree /path/to/tree.json   A custom tree file (with the rcrs weights unless
                                  --tree_type rsrs)

    To download the mitoLeaf tree (6400+ haplogroups):
      evehap download --outdir ./evehap_data/
      nextflow run main.nf --tree ./evehap_data/mitoleaf_tree.json ...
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
"""

// Processes
process EVEHAP_CLASSIFY {
    tag "${sample_id}"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(sample_id), path(input_file)

    output:
    tuple val(sample_id), path("${sample_id}.haplogroup.tsv"), emit: results
    path "${sample_id}.haplogroup.json", emit: json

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
    """
}

process EVEHAP_DAMAGE {
    tag "${sample_id}"
    publishDir "${params.outdir}/damage", mode: 'copy'

    input:
    tuple val(sample_id), path(bam_file)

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
    Channel
        .fromPath(params.input)
        .map { file ->
            def sample_id = file.baseName.replaceAll(/\.(chrM|chrMT|MT)$/, '')
            tuple(sample_id, file)
        }
        .set { input_ch }

    // Run classification
    EVEHAP_CLASSIFY(input_ch)

    // Run damage analysis for BAM files
    input_ch
        .filter { sample_id, file ->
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
