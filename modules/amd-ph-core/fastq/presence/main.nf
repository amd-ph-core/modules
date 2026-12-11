// FASTQ_PRESENCE -- whether a sample's final reads hold any records: empty, nonempty,
// mixed (paired mates that disagree) or unknown (unreadable or malformed), from the first
// record of each file only (templates/fastq_presence.sh).

process FASTQ_PRESENCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4e/4e6db926ff90e6612e391c9b2cf5206b7f85785fa9156d2dd6a38b808c8dd0ed/data'
        : 'community.wave.seqera.io/library/python:3.12--5d0cbeb60cdfa6de'}"

    input:
    tuple val(meta), path(reads)               // a sample's final FASTQ: one file, or both mates

    output:
    tuple val(meta), env('PRESENCE'), emit: presence
    tuple val("${task.process}"), val('python'), eval('python3 -c "import platform; print(platform.python_version())"'), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // task.ext.args is read in the template.
    template 'fastq_presence.sh'

    stub:
    """
    PRESENCE=nonempty
    """
}
