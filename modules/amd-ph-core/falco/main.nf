process FALCO {
    tag "${meta.id}"
    // Two cores: paired-end input runs one falco per mate concurrently.
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container 'us-cdcgov/cdc-amd/falco:2.0.4_f274d04_v0'

    input:
    // A subdirectory, so an input already named like its link cannot collide with it.
    tuple val(meta), path(reads, stageAs: "input_reads/*")

    // falco 2.x fails on an empty file, so a mate with no reads gets no report.
    output:
    tuple val(meta), path("*_fastqc_report.html"), emit: html   , optional: true
    tuple val(meta), path("*_fastqc_data.txt")   , emit: txt    , optional: true
    tuple val(meta), path("*_summary.txt")       , emit: summary, optional: true
    tuple val("${task.process}"), val('falco'), eval("falco --version | head -n 1"), topic: versions, emit: versions_falco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Mates are named by position (<prefix>_R1, <prefix>_R2), not by filename.
    def files   = [reads].flatten()
    def links   = []
    def runs    = []
    def renames = []
    def outdirs = []
    files.eachWithIndex { read, i ->
        def name = files.size() == 1 ? prefix : "${prefix}_R${i + 1}"
        def link = "${name}${fastqExtension(read)}"
        def out  = "falco_${name}"
        links   << "ln -s \"\$(readlink -f ${shellQuote(read)})\" ${shellQuote(link)}"
        runs    << """if has_reads ${shellQuote(link)}; then
        falco ${args} --threads 1 --output ${shellQuote(out)} ${shellQuote(link)} &
        pids="\$pids \$!"
    else
        echo FALCO: ${shellQuote(name)}: no reads, no report >&2
    fi"""
        renames << """if [ -d ${shellQuote("${out}/${name}")} ]; then
        mv ${shellQuote("${out}/${name}/fastqc_data.txt")} ${shellQuote("${name}_fastqc_data.txt")}
        mv ${shellQuote("${out}/${name}/summary.txt")} ${shellQuote("${name}_summary.txt")}
        mv ${shellQuote("${out}/${name}/fastqc_report.html")} ${shellQuote("${name}_fastqc_report.html")}
    fi"""
        outdirs << shellQuote(out)
    }
    // MultiQC names the sample from the filename falco records, so falco reads a link
    // named for the mate. One single-threaded falco per mate: at --threads > 1 the
    // per-tile figures vary between runs.
    //
    // has_reads skips a mate with no reads. A file that yields no bytes is decompressed
    // in full, so a damaged gzip fails the task instead of passing as empty.
    """
    has_reads() {
        if [ ! -s "\$1" ]; then return 1; fi
        if [ -n "\$(gzip -cdf -- "\$1" 2>/dev/null | head -c 1 || true)" ]; then return 0; fi
        gzip -cdf -- "\$1" > /dev/null || { echo "FALCO: \$1: not a readable FASTQ" >&2; exit 1; }
        return 1
    }

    ${links.join('\n    ')}

    pids=''
    ${runs.join('\n    ')}
    for pid in \$pids; do
        wait "\$pid"
    done

    ${renames.join('\n    ')}
    rm -rf ${outdirs.join(' ')}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ([reads].flatten().size() == 1) {
        """
        touch ${shellQuote("${prefix}_fastqc_data.txt")}
        touch ${shellQuote("${prefix}_summary.txt")}
        touch ${shellQuote("${prefix}_fastqc_report.html")}
        """
    }
    else {
        """
        for mate in 1 2; do
            read_base=${shellQuote(prefix)}"_R\${mate}"
            touch "\${read_base}_fastqc_data.txt"
            touch "\${read_base}_summary.txt"
            touch "\${read_base}_fastqc_report.html"
        done
        """
    }
}

// falco detects compression from the file extension.
def fastqExtension(read) {
    return read.name.endsWith('.gz') ? '.fastq.gz' : '.fastq'
}

def shellQuote(path) {
    return "'" + path.toString().replace("'", "'\\''") + "'"
}
