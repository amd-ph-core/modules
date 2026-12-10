// Build the residual pool that tiers 2 and 3 search: kraken2's unclassified reads plus the
// unresolved bin (reads classified above the bin rank).
process BINMAN_RESIDUAL {

    tag "${meta.id}"
    label 'process_low'

    container 'quay.io/nf-core/ubuntu:24.04'

    input:
    tuple val(meta), path(unresolved), path(unclassified)

    output:
    tuple val(meta), path("${meta.id}.residual_pool_*.fastq.gz"), emit: residual
    tuple val("${task.process}"), val('gzip'), eval("gzip --version | sed -n '1s/.* //p'"), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def n_mates = meta.single_end ? 1 : 2
    // [x].flatten(): a bare Path is Iterable over its name segments.
    def unres = [unresolved].flatten().findAll { it }.sort { it.name }
    def unc = [unclassified].flatten().findAll { it }.sort { it.name }
    // A group may legitimately be absent -- a library with an empty unresolved bin is normal.
    // A group that is present but has the wrong number of files is not, and must stop the run.
    if (unres && unres.size() != n_mates) {
        error "BINMAN_RESIDUAL(${meta.id}): unresolved bin has ${unres.size()} file(s), " +
              "expected ${n_mates} for single_end=${meta.single_end}: ${unres*.name}"
    }
    if (unc && unc.size() != n_mates) {
        error "BINMAN_RESIDUAL(${meta.id}): unclassified stream has ${unc.size()} file(s), " +
              "expected ${n_mates} for single_end=${meta.single_end}: ${unc*.name}"
    }
    if (!unres && !unc) {
        error "BINMAN_RESIDUAL(${meta.id}): neither an unresolved bin nor an unclassified " +
              "stream was produced. On a real library the unclassified stream alone is " +
              "typically 60-80% of reads, so this means the upstream call failed, not that " +
              "the residual is genuinely empty."
    }
    // Sorted by name, each group's files are in mate order, so index i is mate i+1.
    def parts = (0..<n_mates).collect { i ->
        def srcs = []
        if (unres) { srcs << unres[i] }
        if (unc) { srcs << unc[i] }
        "cat ${srcs.join(' ')} > ${prefix}.residual_pool_${i + 1}.fastq.gz"
    }.join('\n    ')
    def inputs_m1 = ((unres ? [unres[0]] : []) + (unc ? [unc[0]] : [])).join(' ')
    """
    set -euo pipefail

    ${parts}

    # Concatenated gzip members are a valid gzip stream; verify it.
    for f in ${prefix}.residual_pool_*.fastq.gz; do
        gzip -t "\$f"
    done

    # Account for every input read.
    want=\$(zcat ${inputs_m1} | wc -l)
    got=\$(zcat ${prefix}.residual_pool_1.fastq.gz | wc -l)
    if [ "\$want" -ne "\$got" ]; then
        echo "BINMAN_RESIDUAL(${meta.id}): mate 1 residual pool has \$got lines but its inputs have \$want" >&2
        exit 1
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def mate_list = meta.single_end ? '1' : '1 2'
    """
    for m in ${mate_list}; do
        echo "" | gzip > ${prefix}.residual_pool_\$m.fastq.gz
    done
    """
}
