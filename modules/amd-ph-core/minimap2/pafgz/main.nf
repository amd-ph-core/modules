process MINIMAP2_PAFGZ {
    tag "${meta.id}"
    label 'process_high'

    // minimap2 2.30 with htslib's bgzip (1.23.1), from the BioContainers mulled
    // image nf-core's minimap2 modules use for minimap2 + samtools.
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:eb7d926a9d7da1ab8e5427cd947dbbb8795eabab-0'
        : 'biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:eb7d926a9d7da1ab8e5427cd947dbbb8795eabab-0'}"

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
    // The reads are passed in the order given, as nf-core minimap2/align passes
    // them, so for the same arguments the decompressed PAF is the same as that
    // module's: two files are one paired-end library, mate 1 first.
    //
    // minimap2's PAF goes straight into bgzip in this task, so only the
    // compressed file is ever written. pipefail fails the task when minimap2
    // fails, rather than leaving a valid-looking, truncated .paf.gz behind.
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
