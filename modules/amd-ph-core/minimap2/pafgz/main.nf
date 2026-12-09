process MINIMAP2_PAFGZ {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0'
        : 'biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(reference)

    output:
    tuple val(meta), path("*.paf.gz"), emit: paf
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), topic: versions, emit: versions_minimap2
    tuple val("${task.process}"), val('bgzip'), eval("bgzip --version | head -n 1 | cut -d ' ' -f 3"), topic: versions, emit: versions_bgzip

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def args2  = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (!reference) {
        error "MINIMAP2_PAFGZ: a reference (FASTA or minimap2 index) is required"
    }
    // Reads are passed in the order given, as nf-core minimap2/align passes them.
    """
    set -o pipefail
    minimap2 \\
        ${args} \\
        -t ${task.cpus} \\
        ${reference} \\
        ${reads} \\
        | bgzip ${args2} --threads ${task.cpus} -c > ${prefix}.paf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.paf.gz
    """
}
