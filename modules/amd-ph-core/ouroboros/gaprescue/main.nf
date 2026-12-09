// OUROBOROS_GAPRESCUE: fill divergence holes (N runs) in one bin's consensus, and nothing else,
// from soft-clipped and unrecruited reads aligned to the panel window at a relaxed identity.
// Needs polish with carry_uncovered and CALL with min_consensus_depth >= 1, so holes stay as N.
// Tunables go through ext.args (see gap_rescue.py --help).

process OUROBOROS_GAPRESCUE {
    tag "${meta.id}_${gene}"
    label 'process_low'

    container 'oamd-bio-python:3.12-orb'

    input:
    tuple val(meta), val(gene), path(consensus), path(bam), path(nomatch)
    path panel

    output:
    tuple val(meta), val(gene), path("${prefix}.fa") , emit: consensus
    tuple val(meta), val(gene), path("${prefix}.tsv"), emit: report
    tuple val("${task.process}"), val('python'), eval('python3 --version 2>/dev/null | sed -n "s/^Python //p"'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('blast'), eval('blastn -version 2>/dev/null | sed -n "s/^blastn. //p" | sed "s/+.*//"'), emit: versions_blast, topic: versions
    tuple val("${task.process}"), val('samtools'), eval('samtools --version 2>/dev/null | sed -n "1s/^samtools //p"'), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}__${gene}.rescued"
    """
    samtools index ${bam}

    gap_rescue.py \\
        --consensus ${consensus} \\
        --bam ${bam} \\
        --nomatch ${nomatch} \\
        --panel ${panel} \\
        --target ${gene} \\
        --sample ${meta.id} \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}__${gene}.rescued"
    """
    touch ${prefix}.fa ${prefix}.tsv
    """
}
