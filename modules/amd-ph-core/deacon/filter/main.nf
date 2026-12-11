process DEACON_FILTER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container 'us-cdcgov/cdc-amd/deacon:0.20.0_45a7291_v0'

    input:
    tuple val(meta), path(reads, stageAs: "input_reads/")
    path index

    output:
    tuple val(meta), path("*.clean{,_1,_2}.fq.gz"), emit: fastq
    tuple val(meta), path("*.deacon.json") , emit: json
    tuple val(meta), path("*.args.txt")    , emit: args
    tuple val("${task.process}"), val('deacon'), eval("deacon --version | sed 's/.* //'"), topic: versions, emit: versions_deacon
    // "none" on an image without bgzip, where the gzip fallback writes the output.
    tuple val("${task.process}"), val('bgzip'), eval("bgzip --version 2>/dev/null | sed '1!d; s/.* //' | grep . || echo none"), topic: versions, emit: versions_bgzip

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def args2  = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Sorted so mate 1 is always first: the glob that stages the reads makes
    // no ordering promise, and passing them the wrong way round would swap the
    // output mates silently. Matches how hostess does it.
    //
    // On the full name, not simpleName. simpleName strips every extension, so
    // `sample.R1.fastq.gz` and `sample.R2.fastq.gz` both reduce to `sample`,
    // the sort has nothing left to order on, and a pair arriving reversed stays
    // reversed -- which is the swap this line exists to prevent. Underscored
    // names like `sample_1.fastq.gz` sorted correctly under either key, which
    // is why this held up in practice.
    def sorted_reads = meta.single_end ? [reads].flatten() : reads.sort { read -> read.name }
    def reads_cmd    = meta.single_end ? "${sorted_reads[0]}" : "${sorted_reads[0]} ${sorted_reads[1]}"
    // Named for the mate they came from, and kept distinct from the input names
    // so an input already called <prefix>.fq.gz cannot be overwritten.
    def outputs      = meta.single_end ? ["${prefix}.clean.fq.gz"] : ["${prefix}.clean_1.fq.gz", "${prefix}.clean_2.fq.gz"]
    def fifos        = outputs.collect { output -> output.replaceAll(/\.fq\.gz$/, '.fifo') }
    // -o is the first output and -O the second; deacon takes no -O at all for
    // single-end input.
    def out_flags    = ['-o', '-O']
    def gz_args      = (0..<outputs.size()).collect { i -> "${out_flags[i]} ${outputs[i]}" }.join(' ')
    def fifo_args    = (0..<fifos.size()).collect { i -> "${out_flags[i]} ${fifos[i]}" }.join(' ')
    // On the bgzip path the task's CPUs are shared, not handed to every program:
    // half to deacon, half split across the bgzip streams (one per mate). Giving
    // each its own task.cpus ran three times as many threads as CPUs for a pair.
    // The output does not depend on the split: BGZF blocks are the same at any
    // thread count, and deacon runs --ordered.
    def bgzip_cpus   = Math.max(1, task.cpus.intdiv(2 * outputs.size()))
    def deacon_cpus  = Math.max(1, task.cpus - bgzip_cpus * outputs.size())
    def consumers    = (0..<outputs.size()).collect { i ->
        "bgzip ${args2} --threads ${bgzip_cpus} -c < ${fifos[i]} > ${outputs[i]} &\n        bgzip_pid_${i}=\$!"
    }.join('\n        ')
    def waits        = (0..<outputs.size()).collect { i -> "wait \$bgzip_pid_${i}" }.join('\n        ')
    // Options only, not paths or threads; bgzip gets a line only when it runs.
    def deacon_opts  = [oneLine(args), '--deplete'].findAll { opt -> opt }.join(' ')
    """
    printf '%s\\t%s\\n' deacon ${shellQuote(deacon_opts)} > ${prefix}.args.txt

    # Deacon writes plain gzip when handed a .gz output path. bgzip writes BGZF
    # instead: still a valid gzip stream, but block-compressed, so downstream
    # tools can index it and read it in parallel. It is also what hostess
    # produces, through samtools, so the two dehosters emit the same format.
    #
    # The module's cdc-amd/deacon image and its conda environment both carry
    # bgzip. An image substituted without it (the bare deacon BioContainer, for
    # one) gets deacon's own parallel gzip writer, with all the task's CPUs,
    # as the fallback. The reads are identical either way.
    #
    # The bgzip path streams through FIFOs rather than writing the FASTQ out and
    # compressing it afterwards, which would put the whole uncompressed sample
    # on disk. Each consumer is waited on explicitly: a bgzip that dies would
    # otherwise leave a truncated output and a zero exit status.
    run_deacon() {
        deacon filter \\
            ${args} \\
            --threads "\$1" \\
            --deplete \\
            --summary ${prefix}.deacon.json \\
            ${index} \\
            ${reads_cmd} \\
            "\${@:2}"
    }

    if command -v bgzip > /dev/null 2>&1; then
        printf '%s\\t%s\\n' bgzip ${shellQuote(oneLine(args2))} >> ${prefix}.args.txt
        # On any exit path, not just the happy one. Under `set -e` a deacon that
        # fails skips the waits and the rm below, leaving the FIFOs behind and
        # the bgzip consumers blocked on them.
        trap 'rm -f ${fifos.join(' ')}; jobs -p | xargs -r kill 2>/dev/null || true' EXIT
        mkfifo ${fifos.join(' ')}
        ${consumers}
        run_deacon ${deacon_cpus} ${fifo_args}
        ${waits}
    else
        run_deacon ${task.cpus} ${gz_args}
    fi
    """

    stub:
    def args        = task.ext.args ?: ''
    def args2       = task.ext.args2 ?: ''
    def prefix      = task.ext.prefix ?: "${meta.id}"
    def outputs     = meta.single_end ? ["${prefix}.clean.fq.gz"] : ["${prefix}.clean_1.fq.gz", "${prefix}.clean_2.fq.gz"]
    def deacon_opts = [oneLine(args), '--deplete'].findAll { opt -> opt }.join(' ')
    """
    printf '%s\\t%s\\n' deacon ${shellQuote(deacon_opts)} > ${prefix}.args.txt
    if command -v bgzip > /dev/null 2>&1; then
        printf '%s\\t%s\\n' bgzip ${shellQuote(oneLine(args2))} >> ${prefix}.args.txt
    fi

    for f in ${outputs.join(' ')}; do
        echo "" | gzip > \$f
    done

    printf '%s\\n' \\
        '{' \\
        '    "version": "deacon stub",' \\
        '    "index": "${index}",' \\
        '    "deplete": true,' \\
        '    "seqs_in": 0,' \\
        '    "seqs_out": 0,' \\
        '    "seqs_out_proportion": 0.0,' \\
        '    "seqs_removed": 0,' \\
        '    "seqs_removed_proportion": 0.0,' \\
        '    "bp_in": 0,' \\
        '    "bp_out": 0,' \\
        '    "bp_out_proportion": 0.0,' \\
        '    "bp_removed": 0,' \\
        '    "bp_removed_proportion": 0.0' \\
        '}' > ${prefix}.deacon.json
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
