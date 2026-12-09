process SRAHUMANSCRUBBER_BUILDDB {
    tag "${meta.id}"
    label 'process_high'

    // The STAT database tools have no BioContainer; the cdc-amd scrubber image carries them.
    container 'us-cdcgov/cdc-amd/sra-human-scrubber:2.2.1_7db269b_v5'

    input:
    tuple val(meta), path(fasta, stageAs: "host/*")
    path(protect, stageAs: "protect/*")
    val window

    output:
    tuple val(meta), path("*.db")                    , emit: db
    tuple val(meta), path("*.builddb.json")          , emit: json
    tuple val("${task.process}"), val('aligns_to'), eval('aligns_to 2>&1 | grep -o "aligns_to version [0-9.]*" | head -n 1 | cut -d " " -f 3 | grep . || echo unknown'), topic: versions, emit: versions_aligns_to
    tuple val("${task.process}"), val('build_index_of_each_file'), eval('build_index_of_each_file 2>&1 | grep -o "build_index_of_each_file version [0-9.]*" | head -n 1 | cut -d " " -f 3 | grep . || echo unknown'), topic: versions, emit: versions_build_index_of_each_file

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix      = task.ext.prefix ?: "${meta.id}"
    def protect_set = protect ? [protect].flatten() : []
    def kmer_len    = 32
    def db_out      = shellQuote("${prefix}.db")
    def json_out    = shellQuote("${prefix}.builddb.json")
    def protect_in  = protect_set.collect { f -> shellQuote(f) }.join(' ')
    """
    set -o pipefail

    # build_index_of_each_file keeps the smallest-hash k-mer of each window (window 1 keeps all).
    db_kmers() { echo \$(( (\$(stat -c %s "\$1") - 24) / 8 )); }

    mkdir -p work/plain

    # Plain uppercase FASTA: the tools don't read gzip and skip lowercase (soft-masked) bases.
    upper() { gzip -cdf "\$1" | tr '[:lower:]' '[:upper:]'; }
    # Named after the full staged name, so ref.fa and ref.fa.gz stay two files.
    for f in host/*; do
        upper "\$f" > "work/plain/\$(basename "\$f").plain.fa"
    done
    : > work/host.list
    host_bytes=0
    for f in work/plain/*; do
        size=\$(stat -c %s "\$f")
        host_bytes=\$(( host_bytes + size ))
        printf '%s\\t%s\\n' "\$size" "\$PWD/\$f" >> work/host.list
    done
    build_index_of_each_file work/host.list ${window} ${kmer_len} .w${window}.db
    # merge_db sizes its hash table up front: about two slots per expected k-mer.
    expected=\$(( 2 * host_bytes / ${window} + 1000 ))
    merge_db work/host.list .w${window}.db work/host.db "\$expected"
    host_kmers=\$(db_kmers work/host.db)

    shared_kmers=0
    if ${protect_set ? 'true' : 'false'}; then
        # Drop every host k-mer found in the protected sequences.
        : > work/shared.txt
        for f in ${protect_in}; do
            upper "\$f" > work/protect.fa
            aligns_to -db work/host.db -num_threads ${task.cpus} -print_kmers_only work/protect.fa >> work/shared.txt
        done
        # One FASTA record per distinct k-mer, named k1, k2, ...
        sort -u work/shared.txt > work/shared.sorted
        n_shared=\$(wc -l < work/shared.sorted)
        if [ "\$n_shared" -gt 0 ]; then
            paste -d '\\n' <(seq -f '>k%.0f' 1 "\$n_shared") work/shared.sorted > work/shared.fa
            printf '%s\\t%s\\n' "\$(stat -c %s work/shared.fa)" "\$PWD/work/shared.fa" > work/shared.list
            build_index_of_each_file work/shared.list 1 ${kmer_len} .w1.db
            shared_kmers=\$(db_kmers work/shared.fa.w1.db)
            subtract_db work/host.db work/shared.fa.w1.db ${db_out}
        else
            mv work/host.db ${db_out}
        fi
    else
        mv work/host.db ${db_out}
    fi
    final_kmers=\$(db_kmers ${db_out})
    rm -rf work

    printf '{\\n  "kmer_len": %d,\\n  "window": %d,\\n  "host_files": %d,\\n  "protect_files": %d,\\n  "host_kmers": %d,\\n  "shared_kmers_removed": %d,\\n  "kmers": %d\\n}\\n' \\
        ${kmer_len} ${window} ${[fasta].flatten().size()} ${protect_set.size()} \\
        "\$host_kmers" "\$shared_kmers" "\$final_kmers" > ${json_out}
    """

    stub:
    def prefix      = task.ext.prefix ?: "${meta.id}"
    def protect_set = protect ? [protect].flatten() : []
    """
    touch ${shellQuote("${prefix}.db")}
    printf '{\\n  "kmer_len": 32,\\n  "window": %d,\\n  "host_files": %d,\\n  "protect_files": %d,\\n  "host_kmers": 0,\\n  "shared_kmers_removed": 0,\\n  "kmers": 0\\n}\\n' \\
        ${window} ${[fasta].flatten().size()} ${protect_set.size()} > ${shellQuote("${prefix}.builddb.json")}
    """
}

def shellQuote(path) {
    return "'" + path.toString().replace("'", "'\\''") + "'"
}
