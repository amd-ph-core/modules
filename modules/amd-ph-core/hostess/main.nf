process HOSTESS {
    tag "${meta.id}"
    label 'process_medium'

    // hostess has no BioContainer; it ships in a private hostile image, which consumers map in config.
    container 'oamd-bio-hostile:2.0.2'

    input:
    tuple val(meta), path(reads, stageAs: "input_reads/")
    tuple val(reference_name), path(reference_dir)
    val aligner

    output:
    tuple val(meta), path("*.clean*.fastq.gz")     , emit: fastq
    tuple val(meta), path("*.hostess.json")        , emit: json
    tuple val(meta), path("*.host.bam")            , emit: bam     , optional: true
    tuple val(meta), path("*.host.bam.bai")        , emit: bai     , optional: true
    tuple val(meta), path("*.host.flagstat.txt")   , emit: flagstat, optional: true
    tuple val(meta), path("*.host.stats.txt")      , emit: stats   , optional: true
    // hostess wraps hostile, so both versions are recorded.
    tuple val("${task.process}"), val('hostess'), eval("python3 -c 'from importlib.metadata import version; print(version(\"hostess\"))' 2>/dev/null || echo unknown"), topic: versions, emit: versions_hostess
    tuple val("${task.process}"), val('hostile'), eval("python3 -c 'from importlib.metadata import version; print(version(\"hostile\"))' 2>/dev/null || echo unknown"), topic: versions, emit: versions_hostile

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    // aligner sets the --index form: bowtie2 takes an index prefix, minimap2 one .mmi or
    // FASTA. hostess's `auto` is refused for that reason. The reference is a directory or
    // the staged index files.
    def staged    = reference_dir instanceof List
    def index_ref = aligner == 'minimap2'
        ? (staged ? "${reference_name}.mmi"
            : reference_dir.isDirectory() ? "${reference_dir}/${reference_name}.mmi" : reference_dir.toString())
        : (staged ? reference_name : "${reference_dir}/${reference_name}")
    // Sorted on the full name so mate 1 is first (simpleName drops the R1/R2 suffix).
    def sorted_reads = meta.single_end ? [reads].flatten() : reads.sort { read -> read.name }
    def reads_cmd    = meta.single_end
        ? "--fastq1 \"${sorted_reads[0]}\""
        : "--fastq1 \"${sorted_reads[0]}\" --fastq2 \"${sorted_reads[1]}\""
    // After the declarations: on Nextflow 24.10 a statement before them fails to compile.
    if (!(aligner in ['bowtie2', 'minimap2'])) {
        error("HOSTESS requires aligner to be 'bowtie2' or 'minimap2', not '${aligner}' (sample '${meta.id}'). hostess accepts 'auto', but this module has to know which index form to build.")
    }
    """
    hostess clean \\
        ${args} \\
        --aligner ${aligner} \\
        --threads ${task.cpus} \\
        ${reads_cmd} \\
        --index "${index_ref}" \\
        --prefix "${prefix}" \\
        --output . \\
        --force
    """

    stub:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def want_bam = (task.ext.args ?: '').contains('--bam')
    def fastqs   = (meta.single_end
        ? ["${prefix}.clean.fastq.gz"]
        : ["${prefix}.clean_1.fastq.gz", "${prefix}.clean_2.fastq.gz"]).collect { name -> "\"${name}\"" }.join(' ')
    def bam_stub = want_bam
        ? "touch \"${prefix}.host.bam\" \"${prefix}.host.bam.bai\" \"${prefix}.host.flagstat.txt\" \"${prefix}.host.stats.txt\""
        : "true"
    // Same guard as the script, so the stub tests cover the rejection.
    if (!(aligner in ['bowtie2', 'minimap2'])) {
        error("HOSTESS requires aligner to be 'bowtie2' or 'minimap2', not '${aligner}' (sample '${meta.id}'). hostess accepts 'auto', but this module has to know which index form to build.")
    }
    """
    for f in ${fastqs}; do
        echo "" | gzip > "\$f"
    done
    ${bam_stub}

    printf '%s\\n' \\
        '[' \\
        '    {' \\
        '        "version": "stub",' \\
        '        "aligner": "${aligner}",' \\
        '        "index": "${reference_name}",' \\
        '        "options": [],' \\
        '        "fastq1_in_name": "${prefix}",' \\
        '        "reads_in": 0,' \\
        '        "reads_out": 0,' \\
        '        "reads_removed": 0,' \\
        '        "reads_removed_proportion": 0.0' \\
        '    }' \\
        ']' > "${prefix}.hostess.json"
    """
}
