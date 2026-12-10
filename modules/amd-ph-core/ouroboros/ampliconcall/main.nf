// OUROBOROS_AMPLICONCALL: reference-anchored, coverage-masked output for amplicon and
// patchy-coverage samples. Maps the recruited reads to the gene's full panel reference and emits
// the BAM, a consensus with N below min_depth, and the covered islands as BED.

process OUROBOROS_AMPLICONCALL {
    tag "${meta.id}_${gene}"
    label 'process_medium'

    container 'oamd-bio-python:3.12-orb'

    input:
    tuple val(meta), val(gene), path(reads), path(deflation_index), path(refs)
    val min_depth

    output:
    tuple val(meta), val(gene), path("${gene}.amplicon.bam"), path("${gene}.amplicon.bam.bai"), emit: bam
    tuple val(meta), val(gene), path("${gene}.amplicon.consensus.fa")                         , emit: consensus
    tuple val(meta), val(gene), path("${gene}.amplicon.islands.bed")                          , emit: bed
    tuple val(meta), val(gene), path("${gene}.ref")                                           , emit: ref
    tuple val("${task.process}"), val('irma_core'), eval('irma-core --version 2>&1 | grep -oE "[0-9][^ ]*" | head -1'), emit: versions_irmacore, topic: versions
    tuple val("${task.process}"), val('rammap'), eval('rammap --version 2>/dev/null | grep -oE "[0-9][^ ]*" | head -1'), emit: versions_rammap, topic: versions
    tuple val("${task.process}"), val('samtools'), eval('samtools --version 2>/dev/null | head -1 | grep -oE "[0-9.]+" | head -1'), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Inflate the recruited read patterns to real reads, so depth below is TRUE per-read depth.
    cat ${reads} > ${gene}_all.fa
    irma-core xflate --inflate ${deflation_index} ${gene}_all.fa > ${gene}.fastq

    # The gene's full-length panel record, matched on the defline's bin= tag (no tag: its own bin).
    awk -v g="${gene}" '/^>/{ n=split(substr(\$0,2),a," "); b=a[1];
                              for(i=2;i<=n;i++) if(a[i] ~ /^bin=/) b=substr(a[i],5);
                              p=(b==g) } p' ${refs} > ${gene}.ref
    if [ ! -s "${gene}.ref" ]; then
        echo "ERROR: no panel record for bin ${gene} in ${refs}" >&2
        exit 1
    fi

    # Map the inflated reads to the full reference, sort and index: the island BAM.
    rammap -a -x sr -t ${task.cpus} ${gene}.ref ${gene}.fastq 2>/dev/null \\
        | samtools sort -@ ${task.cpus} -o ${gene}.amplicon.bam -
    samtools index ${gene}.amplicon.bam

    # Reference-anchored, gap-masked consensus: a real base where depth >= min, N elsewhere.
    samtools consensus -a -f fasta -d ${min_depth} -o ${gene}.amplicon.consensus.fa ${gene}.amplicon.bam

    # Covered islands (depth >= min) as a BED.
    samtools depth -a ${gene}.amplicon.bam | awk -v d=${min_depth} 'BEGIN{OFS="\\t"}
        { cov=(\$3>=d)?1:0
          if(cov && !inq){st=\$2-1; inq=1}
          if(!cov && inq){print \$1, st, \$2-1; inq=0} }
        END{ if(inq) print \$1, st, \$2 }' > ${gene}.amplicon.islands.bed
    """

    stub:
    """
    touch ${gene}.amplicon.bam ${gene}.amplicon.bam.bai ${gene}.amplicon.consensus.fa \\
          ${gene}.amplicon.islands.bed ${gene}.ref
    """
}
