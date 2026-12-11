process BBMAP_BBDUKSPLIT {
    tag "${meta.id}"
    label 'process_medium'

    // Unlike nf-core bbmap/bbduk, this splits the reads and keeps both streams.
    conda "${moduleDir}/environment.yml"
    // bbmap >= 40.04: 39.x's paired streamer aborts on a PairStreamer assertion.
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bbmap:40.05--h09cc210_0'
        : 'biocontainers/bbmap:40.05--h09cc210_0'}"

    // stats_mqc is the stats file cut to its header and top records, for MultiQC: the
    // full file has a row per matched reference record.

    input:
    tuple val(meta), path(reads, stageAs: "input_reads/")
    path ref

    output:
    tuple val(meta), path("*.depleted{,_1,_2}.fastq.gz"), emit: reads
    tuple val(meta), path("*.matched{,_1,_2}.fastq.gz") , emit: matched, optional: true
    tuple val(meta), path("*.bbduk.txt")         , emit: stats
    tuple val(meta), path("*.bbduk.summary.txt") , emit: stats_mqc
    tuple val(meta), path("*.bbduk.rpkm.txt")    , emit: rpkm
    tuple val(meta), path("*.bbduk.refstats.txt"), emit: refstats
    tuple val(meta), path("*.bbduk.log")         , emit: log
    tuple val(meta), path("*.args.txt")          , emit: args
    tuple val("${task.process}"), val('bbduk'), eval("bbduk.sh --version 2>&1 | sed -n 's/^BBTools version //p' | head -n 1"), topic: versions, emit: versions_bbduk

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Sorted on the full name so mate 1 is first (simpleName drops the R1/R2 suffix).
    def sorted_reads = meta.single_end ? [reads].flatten() : reads.sort { read -> read.name }
    def in_cmd  = meta.single_end
        ? "in=${sorted_reads[0]}"
        : "in=${sorted_reads[0]} in2=${sorted_reads[1]}"
    // out: reads that did not match the reference; outm: reads that did.
    def out_cmd = meta.single_end
        ? "out=${prefix}.depleted.fastq.gz outm=${prefix}.matched.fastq.gz"
        : "out=${prefix}.depleted_1.fastq.gz out2=${prefix}.depleted_2.fastq.gz " +
          "outm=${prefix}.matched_1.fastq.gz outm2=${prefix}.matched_2.fastq.gz"
    // BBTools sizes its heap from the host, not the task. 85% leaves room for non-heap memory.
    def heap_mb = task.memory ? (task.memory.toMega() * 0.85) as long : 0L
    def mem = task.memory ? "-Xmx${heap_mb}m" : ''
    // 20 rows: MultiQC's default bar count for this plot.
    def mqc_rows = 20
    // `path ref` may be a list; bbduk wants it comma-separated.
    def ref_arg = [ref].flatten().join(',')
    // The log has the exact counts of reads removed and kept (#Matched in stats= undercounts
    // paired-end removal). It is replayed to stderr, on failure too.
    """
    printf '%s\\t%s\\n' bbduk ${shellQuote(oneLine(args))} > ${prefix}.args.txt

    bbduk.sh \\
        ${mem} \\
        ${in_cmd} \\
        ${out_cmd} \\
        ref=${ref_arg} \\
        stats=${prefix}.bbduk.txt \\
        rpkm=${prefix}.bbduk.rpkm.txt \\
        refstats=${prefix}.bbduk.refstats.txt \\
        threads=${task.cpus} \\
        ${args} \\
        2> ${prefix}.bbduk.log \\
        || { rc=\$?; cat ${prefix}.bbduk.log >&2; exit \$rc; }
    cat ${prefix}.bbduk.log >&2

    # Header (4 lines) plus the top records, which are already sorted by reads.
    head -n \$((4 + ${mqc_rows})) ${prefix}.bbduk.txt > ${prefix}.bbduk.summary.txt
    """

    stub:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def outputs = meta.single_end
        ? ["${prefix}.depleted.fastq.gz", "${prefix}.matched.fastq.gz"]
        : ["${prefix}.depleted_1.fastq.gz", "${prefix}.depleted_2.fastq.gz",
           "${prefix}.matched_1.fastq.gz", "${prefix}.matched_2.fastq.gz"]
    """
    printf '%s\\t%s\\n' bbduk ${shellQuote(oneLine(args))} > ${prefix}.args.txt

    for f in ${outputs.join(' ')}; do
        echo "" | gzip > \$f
    done

    printf '%s\\n' \\
        '#File\tstub' \\
        '#Total\t0' \\
        '#Matched\t0\t0.00000%' \\
        '#Name\tReads\tReadsPct' > ${prefix}.bbduk.txt

    cp ${prefix}.bbduk.txt ${prefix}.bbduk.summary.txt

    printf '%s\\n' \\
        '#File\tstub' \\
        '#Reads\t0' \\
        '#Mapped\t0' \\
        '#RefSequences\t0' \\
        '#Name\tLength\tBases\tCoverage\tReads\tRPKM' > ${prefix}.bbduk.rpkm.txt

    printf '%s\\n' \\
        '#File\tstub' \\
        '#Reads\t0' \\
        '#Mapped\t0' \\
        '#References\t0' \\
        '#Name\tLength\tScaffolds\tBases\tCoverage\tReads\tRPKM' > ${prefix}.bbduk.refstats.txt

    printf '%s\\n' \\
        'Input:                  \t0 reads \t\t0 bases.' \\
        'Total Removed:          \t0 reads (0.00%) \t0 bases (0.00%)' \\
        'Result:                 \t0 reads (0.00%) \t0 bases (0.00%)' > ${prefix}.bbduk.log
    """
}

// Single-quote a string for the shell, so it is written out literally.
def shellQuote(text) {
    return "'" + text.toString().replace("'", "'\\''") + "'"
}

// The options as the shell reads them, on one line: continuations joined, whitespace collapsed.
def oneLine(text) {
    return text.toString().replaceAll(/\\\r?\n/, '').replaceAll(/[\t\r\n ]+/, ' ').trim()
}
