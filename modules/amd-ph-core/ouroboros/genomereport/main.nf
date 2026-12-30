// OUROBOROS_GENOMEREPORT: per-sample genomes / contamination screen. Aligns each consensus to its
// own panel records and reports identity and aligned fraction, which separate a real co-infection
// from a cross-mapped echo of the primary. Runs once per sample, after all bins.

process OUROBOROS_GENOMEREPORT {
    tag "${meta.id}"
    label 'process_low'

    container 'oamd-bio-python:3.12-orb'

    input:
    tuple val(meta), path(consensuses), path(panel_ref), path(sort_stats)

    output:
    tuple val(meta), path("*.genomes.tsv"), emit: report
    // The consensus-vs-own-panel-record alignments this process already builds to measure identity.
    // They are the only artefact of a run that is unambiguously in PANEL-RECORD coordinates: the BAMs
    // are against each sample's refined reference, whose length drifts with refinement, so a reader
    // comparing a sample against another pipeline or another run has otherwise to redo this alignment
    // from scratch. Optional because the script writes an empty SAM when rammap fails, and a sample
    // with no assembled genome produces none at all.
    tuple val(meta), path("*.sam"), emit: sam, optional: true
    tuple val("${task.process}"), val('rammap'), eval('rammap --version 2>/dev/null | grep -oE "[0-9][^ ]*" | head -1 || echo unknown'), emit: versions_rammap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def ss = (sort_stats && sort_stats.name != 'NO_FILE') ? "--sort-stats ${sort_stats}" : ''
    """
    # Every consensus except the panel itself, named from its FASTA header.
    for c in ${consensuses}; do
        [ "\$c" = "${panel_ref}" ] && continue
        tg=\$(head -1 "\$c" | sed 's/^>//; s/[ \\t].*//')
        # Every panel record of this bin (by its bin= tag, else its id), so rammap picks the best.
        awk -v n="\$tg" '/^>/{ k=split(substr(\$0,2),a," "); b=a[1];
                               for(i=2;i<=k;i++) if(a[i] ~ /^bin=/) b=substr(a[i],5);
                               p=(b==n) } p' ${panel_ref} > "\$tg.ref.fa"
        rammap -a --eqx "\$tg.ref.fa" "\$c" 2>/dev/null > "\$tg.sam" || : > "\$tg.sam"
    done

    CONS=\$(for c in ${consensuses}; do [ "\$c" = "${panel_ref}" ] || echo "\$c"; done)
    genome_report.py \$CONS \\
        --sample ${meta.id} \\
        --ref-fasta ${panel_ref} \\
        --sam-dir . \\
        ${ss} > ${meta.id}.genomes.tsv
    """

    stub:
    // One SAM per alignment target in a real run; the stub cannot know the targets, so it stands in
    // with a single sample-named file purely so the stub emits every declared output.
    """
    touch ${meta.id}.genomes.tsv
    touch ${meta.id}.sam
    """
}
