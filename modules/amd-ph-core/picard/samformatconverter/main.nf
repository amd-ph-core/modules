process PICARD_SAMFORMATCONVERTER {

    tag "${meta.id}"
    label 'process_medium'

    container 'us-cdcgov/cdc-amd/picard:3.4.0_ac49616_v8'

    input:
    tuple val(meta), path(alnSam)

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val("${task.process}"), val('picard'), eval('picard SamFormatConverter --version 2>&1 | sed -n "s/^Version://p"'), emit: versions_picard, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    picard SamFormatConverter \\
        INPUT=${alnSam} \\
        VALIDATION_STRINGENCY=${args} \\
        OUTPUT=${prefix}.bam
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam
    """
}
