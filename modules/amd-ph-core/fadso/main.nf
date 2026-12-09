process FADSO {
    tag "${meta.id}"
    label 'process_low'

    // No conda package or BioContainer: a private image built from a pinned commit, mapped in config.
    container 'oamd-bio-fadso:20230810_1fedb59_v0'

    input:
    tuple val(meta), path(reads)
    val max_reads
    val seed

    output:
    tuple val(meta), path("*.downsampled.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('fadso'), eval("echo 1fedb59"), topic: versions, emit: versions_fadso

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        fadso single \\
            ${args} \\
            -r ${seed} \\
            -k ${max_reads} \\
            -i ${reads} \\
            -o ${prefix}.downsampled.fastq.gz \\
            -z
        """
    }
    else {
        """
        fq=( ${reads} )
        fadso pair \\
            ${args} \\
            -r ${seed} \\
            -k ${max_reads} \\
            -1 "\${fq[0]}" \\
            -2 "\${fq[1]}" \\
            -a ${prefix}_1.downsampled.fastq.gz \\
            -b ${prefix}_2.downsampled.fastq.gz \\
            -z
        """
    }

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def outputs = meta.single_end
        ? "${prefix}.downsampled.fastq.gz"
        : "${prefix}_1.downsampled.fastq.gz ${prefix}_2.downsampled.fastq.gz"
    """
    for out in ${outputs}; do
        echo "" | gzip > "\$out"
    done
    """
}
