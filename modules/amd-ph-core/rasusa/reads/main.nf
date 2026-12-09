process RASUSA_READS {
    tag "${meta.id}"
    // rasusa is single-threaded.
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/rasusa:5.1.0--hfa8f182_0'
        : 'biocontainers/rasusa:5.1.0--hfa8f182_0'}"

    input:
    // Staged in a subdirectory: rasusa truncates an input that shares the output's path.
    tuple val(meta), path(reads, stageAs: "input_reads/*")
    val max_reads
    val seed

    output:
    tuple val(meta), path("*.downsampled.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('rasusa'), eval("rasusa --version | sed 's/.* //'"), topic: versions, emit: versions_rasusa

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Sorted on the full name so mate 1 is first: rasusa pairs each --output with an input by
    // position, and simpleName would drop the R1/R2 suffix.
    def sorted_reads = meta.single_end ? [reads].flatten() : reads.sort { read -> read.name }
    def outputs = meta.single_end
        ? ["${prefix}.downsampled.fastq.gz"]
        : ["${prefix}_1.downsampled.fastq.gz", "${prefix}_2.downsampled.fastq.gz"]
    def reads_cmd = sorted_reads.collect { read -> shellQuote(read) }.join(' ')
    def out_args   = outputs.collect { output -> "--output ${shellQuote(output)}" }.join(' \\\n            ')
    def empty_outs = outputs.collect { output -> "gzip -c < /dev/null > ${shellQuote(output)}" }.join('\n        ')
    """
    # rasusa fails on an input with no reads, so an empty sample gets empty outputs instead.
    # The BioContainer's gzip is BusyBox's (no -f), so gzip is detected by its magic bytes.
    has_reads() {
        if [ ! -s "\$1" ]; then return 1; fi
        if [ "\$(head -c 2 "\$1" | od -An -tx1 | tr -d ' \\n')" != 1f8b ]; then return 0; fi
        if [ -n "\$(gzip -cd -- "\$1" 2>/dev/null | head -c 1 || true)" ]; then return 0; fi
        gzip -cd -- "\$1" > /dev/null || { echo "RASUSA_READS: \$1: not a readable gzip FASTQ" >&2; exit 1; }
        return 1
    }

    any_reads=false
    for f in ${reads_cmd}; do
        if has_reads "\$f"; then any_reads=true; fi
    done

    if ! \$any_reads; then
        printf 'RASUSA_READS: %s: no reads in the input; rasusa skipped, empty outputs written\\n' ${shellQuote(prefix)} >&2
        ${empty_outs}
    else
        # No --strict: an input with fewer than --num reads passes through whole.
        rasusa reads \\
            ${args} \\
            --num ${max_reads} \\
            --seed ${seed} \\
            ${out_args} \\
            ${reads_cmd}
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def outputs = meta.single_end
        ? ["${prefix}.downsampled.fastq.gz"]
        : ["${prefix}_1.downsampled.fastq.gz", "${prefix}_2.downsampled.fastq.gz"]
    """
    for f in ${outputs.collect { output -> "'" + output.toString().replace("'", "'\\''") + "'" }.join(' ')}; do
        echo "" | gzip > "\$f"
    done
    """
}

def shellQuote(path) {
    return "'" + path.toString().replace("'", "'\\''") + "'"
}
