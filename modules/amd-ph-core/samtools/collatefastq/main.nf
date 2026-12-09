process SAMTOOLS_COLLATEFASTQ {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/samtools:1.25--h9dcdb79_0'
        : 'biocontainers/samtools:1.25--h9dcdb79_0'}"

    input:
    // Staged into a subdirectory so the output globs below can never match an input.
    tuple val(meta), path(input, stageAs: "input/*")
    // Reference, for CRAM only. Pass [ [:], [], [] ] for BAM or SAM.
    tuple val(meta2), path(fasta), path(fai)

    output:
    // All four files are always written; read_counts says which hold reads.
    tuple val(meta), path("*_{1,2}.fq.gz"),   emit: fastq
    tuple val(meta), path("*_other.fq.gz"),     emit: fastq_other
    tuple val(meta), path("*_singleton.fq.gz"), emit: fastq_singleton
    // Reads in each file, in the order read 1, read 2, other, singleton.
    //   paired-end input:  read_1 = read_2 > 0; other + singleton are orphans
    //   single-end input:  read_1 = read_2 = 0; the reads are in other
    tuple val(meta), eval("cat read_counts/1"), eval("cat read_counts/2"), eval("cat read_counts/other"), eval("cat read_counts/singleton"), emit: read_counts
    tuple val("${task.process}"), val('samtools'), eval("samtools version | head -n 1 | cut -d ' ' -f 2"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def args2  = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reference = fasta ? "--reference ${shellQuote(fasta)}" : ""
    // collate -f writes only paired records, so a single-end input would come out empty.
    // Refuse f in a leading cluster of collate's no-value flags (-h -u -O -f).
    if (args.tokenize().any { token -> token =~ /^-[huOf]*f/ }) {
        error "SAMTOOLS_COLLATEFASTQ: `samtools collate -f` drops every unpaired read, so a single-end input comes out empty. Remove -f from ext.args."
    }
    """
    set -o pipefail

    # Collate so mates are adjacent whatever the sort order.
    samtools collate \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reference} \\
        -O \\
        ${shellQuote(input)} \\
        collate_tmp |
    samtools fastq \\
        ${args2} \\
        --threads ${task.cpus} \\
        ${reference} \\
        -1 ${shellQuote("${prefix}_1.fq.gz")} \\
        -2 ${shellQuote("${prefix}_2.fq.gz")} \\
        -0 ${shellQuote("${prefix}_other.fq.gz")} \\
        -s ${shellQuote("${prefix}_singleton.fq.gz")}

    # Count lines: `samtools view -c` fails on a FASTQ with no reads.
    mkdir read_counts
    for part in 1 2 other singleton; do
        lines=\$(gzip -cd ${shellQuote(prefix)}"_\${part}.fq.gz" | wc -l)
        echo \$(( lines / 4 )) > "read_counts/\${part}"
    done
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir read_counts
    for part in 1 2 other singleton; do
        echo | gzip > "${prefix}_\${part}.fq.gz"
        echo 0 > "read_counts/\${part}"
    done
    """
}

def shellQuote(path) {
    return "'" + path.toString().replace("'", "'\\''") + "'"
}
