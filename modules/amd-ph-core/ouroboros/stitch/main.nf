// OUROBOROS_STITCH: place the assembled consensus into the full reference frame: a base where the
// assembly aligned; N where it never spanned or a gap is below min_depth; '-' where a gap is
// covered (a real deletion). Reuses OUROBOROS_AMPLICONCALL's BAM and reference.

process OUROBOROS_STITCH {
    tag "${meta.id}_${gene}"
    label 'process_low'

    container 'oamd-bio-python:3.12-orb'

    input:
    tuple val(meta), val(gene), path(amended), path(bam), path(bai), path(ref)
    val min_depth

    output:
    tuple val(meta), val(gene), path("${gene}.stitched.fa"), emit: stitched
    tuple val("${task.process}"), val('pysam'), eval('python3 -c "import pysam; print(pysam.__version__)" 2>/dev/null || echo unknown'), emit: versions_pysam, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    stitch_consensus.py ${ref} ${amended} \\
        --bam ${bam} \\
        --min-depth ${min_depth} \\
        -N ${gene} \\
        -o ${gene}.stitched.fa
    """

    stub:
    """
    touch ${gene}.stitched.fa
    """
}
