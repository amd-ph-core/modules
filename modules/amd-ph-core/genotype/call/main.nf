// GENOTYPE_CALL: tabular BLAST hits in, one genotype call per query out. Each call carries the
// runner-up subject and the margin; a margin inside `tie_margin` is called `ambiguous`.

process GENOTYPE_CALL {
    tag "${meta.id}"
    label 'process_single'

    container 'oamd-bio-python:3.12-orb'

    input:
    tuple val(meta), path(hits)
    val genotype_opts

    output:
    tuple val(meta), path("*.genotype.tsv"), emit: calls
    tuple val("${task.process}"), val("genotype_call"), eval("python3 --version 2>&1 | sed 's/^Python //'"), emit: versions_genotype, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Settings arrive as one Map, as in OUROBOROS_RECRUIT/POLISH; unset keys take defaults.
    def o          = genotype_opts ?: [:]
    def columns    = o.get('columns', 'qseqid sseqid pident length qstart qend qlen slen bitscore')
    def min_pident = o.get('min_pident', 0.0)
    def min_qcov   = o.get('min_qcov', 0.0)
    def tie_margin = o.get('tie_margin', 0.02)
    """
    genotype_call.py \\
        --hits ${hits} \\
        --sample ${meta.id} \\
        --columns '${columns}' \\
        --min-pident ${min_pident} \\
        --min-qcov ${min_qcov} \\
        --tie-margin ${tie_margin} \\
        -o ${meta.id}.genotype.tsv
    """

    stub:
    """
    printf 'sample\\tquery\\tsubject\\tpident\\tqcov\\tbitscore\\trunnerup\\trunnerup_bitscore\\tmargin\\tcall\\n' > ${meta.id}.genotype.tsv
    """
}
