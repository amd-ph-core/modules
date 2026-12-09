// Fold tier-2 and tier-3 enrichment hits into the tier-1 kraken2 bins.
process BINMAN_ASSIGNBINS {

    tag "${meta.id}"
    label 'process_medium'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'quay.io/biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(residual), path(bin_manifest), path(mmseqs_hits), path(rammap_paf)
    path rammap_blocks

    output:
    tuple val(meta), path("enriched/*.fastq.gz")             , emit: bins    , optional: true
    tuple val(meta), path("${meta.id}.residual_*.fastq.gz")  , emit: residual
    tuple val(meta), path("${meta.id}.assignment_report.tsv"), emit: report
    // A versions.yml file, not eval: the script is a Python template, and eval needs Bash.
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Thresholds reach the script through ext.args; its defaults are the validated settings.
    template 'assign_bins.py'

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def mate_list = meta.single_end ? '1' : '1 2'
    """
    mkdir -p enriched
    echo "" | gzip > enriched/taxid_12058_picornaviridae_enriched_R1.fastq.gz
    for m in ${mate_list}; do
        echo "" | gzip > ${prefix}.residual_\$m.fastq.gz
    done
    printf '%s\\n' 'metric\tvalue' 'enriched_into_bins\t0' > ${prefix}.assignment_report.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
