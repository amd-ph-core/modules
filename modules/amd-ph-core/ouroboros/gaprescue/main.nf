// OUROBOROS_GAPRESCUE — fill divergence holes in one bin's consensus, and nothing else.
//
// A divergence hole is a window where the sample sits below the recruiter's identity floor against
// its bin reference: no read is recruited there, polish leaves it uncovered, and CALL reports an N
// run. The reads are not missing from the library — they are either soft-clipped at the hole edge
// in this bin's BAM, or never recruited at all and sitting in the sample's nomatch residue.
//
// This step pulls both pools (unrecruited reads by exact k-mer to the PANEL window, which is the one
// place the window still holds real bases), blastn-aligns them onto the panel window at a relaxed
// identity floor that applies ONLY inside the hole, majority-calls each column at a depth floor, and
// splices the result into the consensus. Nothing outside an N run is read, written or re-called.
//
// Requires the consensus and BAM on the same coordinates with holes as N, i.e. polish run with
// carry_uncovered and CALL with min_consensus_depth >= 1. Without carry_uncovered, polish DROPS
// uncovered columns, the hole never appears as an N run, and this step is a no-op.
//
// Tunables go through task.ext.args (see gap_rescue.py --help): --pid, --kmer, --stride,
// --min-depth, --min-run, --flank, --reach, --min-hsp-len.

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
