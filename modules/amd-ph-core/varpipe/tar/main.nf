process VARPIPE_TAR {

    label 'process_single'

    container 'us-cdcgov/cdc-amd/ubuntu:24.04_e2e9f67_v9'

    input:
    val(metas)
    path(files)
    val(date)

    output:
    path("*.tar.gz"), emit: varpipe_zip
    tuple val("${task.process}"), val('tar'), eval('tar --version | head -1 | sed "s/^tar (GNU tar) //"'), emit: versions_tar, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "varpipe_outputs_${date}"
    def stage_files = [
        metas.collect { "mkdir -p ${prefix}/${it.id}" },
        metas.collect { "mv ${it.filenames.join(' ')} ${prefix}/${it.id}" }
    ].flatten().join(" && ")
    """
    ${stage_files}

    tar \\
        -czh \\
        -f ${prefix}.tar.gz \\
        ${prefix} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "varpipe_outputs_${date}"
    // Not `touch`: a zero-byte .tar.gz is not valid gzip. Lint accepts only this exact form.
    """
    echo "" | gzip > ${prefix}.tar.gz
    """
}
