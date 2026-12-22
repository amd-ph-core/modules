// Derived from nf-core/modules hostile/clean (7b3452a2), copyright (c) the nf-core
// community under an open-source MIT license: https://github.com/nf-core/modules
//
// Kept as a fork rather than an nf-core patch because it adds an input, which a patch
// cannot carry cleanly (nf-core lint checks a patched module's main.nf against the
// unpatched meta.yml). The differences from upstream:
//   - an `aligner` value as a third input; the module emits --aligner itself and uses it to pass the
//     index the way each aligner needs (bowtie2: a name inside HOSTILE_CACHE_DIR;
//     minimap2: a path to a FASTA or .mmi, with the task directory as the cache).
//   - mates sorted on the full file name, not simpleName (sent upstream separately).
//   - version outputs for bowtie2, minimap2 and samtools, which hostile runs, and for
//     python, which the inline step that rewrites the JSON report's file names runs.
// Same container and process name, so it drops in for HOSTILE_CLEAN.

process HOSTILE_CLEAN {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7c/7caca3a47606de8e3460b35823193a471272aa6ab7cfafbf9aabf4615c9fa181/data'
        : 'community.wave.seqera.io/library/hostile:2.0.2--a7f5e5d341b6b94b'}"

    input:
    tuple val(meta)          , path(reads, stageAs: "input_reads/")
    tuple val(reference_name), path(reference_dir)
    val aligner

    output:
    tuple val(meta), path('*.fastq.gz'), emit: fastq
    tuple val(meta), path('*.json')    , emit: json
    tuple val(meta), path('*.args.txt'), emit: args
    tuple val("${task.process}"), val('hostile'), eval("hostile --version"), emit: versions_hostile, topic: versions
    // Tools hostile runs; environment.yml pins only hostile itself.
    tuple val("${task.process}"), val('bowtie2'), eval("bowtie2 --version | sed '1!d; s/.* //'"), emit: versions_bowtie2, topic: versions
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), emit: versions_minimap2, topic: versions
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | sed '1!d; s/.* //'"), emit: versions_samtools, topic: versions
    // The module's own inline step (rewriting output names in the JSON report) runs python3.
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/^Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    // The aligner arrives as an input rather than being read out of meta:
    // ph-core allows only meta.id and meta.single_end, and the caller already
    // knows which aligner each alias is for -- it feeds them from separate
    // branches with their own reference channels. bowtie2 wants an index
    // prefix, minimap2 a FASTA or a .mmi, which is why the two differ here.
    //
    // The reference is a directory holding the index, or the index files themselves
    // (<name>.*.bt2, or one <name>.mmi), which Nextflow stages into the task
    // directory -- where test data served over HTTPS has to come from, since a
    // directory cannot be fetched that way.
    def long_read = aligner == 'minimap2'
    def staged    = reference_dir instanceof List
    def index_ref = long_read
    ? (staged
        ? "${reference_name}.mmi"
        : reference_dir.isDirectory()
            ? "${reference_dir}/${reference_name}.mmi"
            : reference_dir.toString())
    : reference_name
    def cache_dir = long_read || staged ? '.' : reference_dir.toString()
    // Sorted on the full file name so mate 1 is always first. simpleName strips every
    // extension, so sample.R1.fastq.gz and sample.R2.fastq.gz both reduce to `sample`
    // and a reversed pair would stay reversed, swapping the output mates.
    def sorted_reads = meta.single_end ? [reads].flatten() : reads.sort { read -> read.name }
    def reads_cmd    = meta.single_end ? "--fastq1 ${sorted_reads[0]}" : "--fastq1 ${sorted_reads[0]} --fastq2 ${sorted_reads[1]}"
    // hostile names its outputs after the input files: <stem>.clean.fastq.gz, or
    // <stem>.clean_1/_2.fastq.gz for a pair. They are renamed to ${prefix} below.
    def suffixes     = meta.single_end ? 'clean.fastq.gz' : 'clean_1.fastq.gz clean_2.fastq.gz'
    // Options only, not paths or threads.
    def hostile_opts = [oneLine(args), "--aligner ${aligner}", '--reorder', '--airplane'].findAll { opt -> opt }.join(' ')
    """
    export HOSTILE_CACHE_DIR=${cache_dir}
    printf '%s\\t%s\\n' hostile ${shellQuote(hostile_opts)} > ${prefix}.args.txt

    ## Reorder the reads for reproducibility
    ## Set offline as we never want this process to auto-download reference files as required input channel
    hostile \\
        clean \\
        ${args} \\
        --aligner ${aligner} \\
        --threads ${task.cpus} \\
        ${reads_cmd} \\
        --index ${index_ref} \\
        --output . \\
        --reorder \\
        --airplane \\
        | tee > ${prefix}.json

    ## hostile's names depend on what the input files were called, which is whatever
    ## ran upstream (X_1.merged.clean_1.fastq.gz, X_run1_R1.fastp.clean_1.fastq.gz).
    ## Rename them to the prefix so the names are stable and match the stub. Exactly
    ## one file per suffix is expected; anything else stops the task. hostile writes
    ## the original names into its JSON report, so the report is updated to match.
    renamed=()
    for suffix in ${suffixes}; do
        found=( *."\$suffix" )
        if [ "\${#found[@]}" -ne 1 ] || [ ! -e "\${found[0]}" ]; then
            echo "HOSTILE_CLEAN: expected one *.\$suffix, found: \${found[*]}" >&2
            exit 1
        fi
        if [ "\${found[0]}" != "${prefix}.\$suffix" ]; then
            mv -- "\${found[0]}" "${prefix}.\$suffix"
            renamed+=( "\${found[0]}" "${prefix}.\$suffix" )
        fi
    done
    if [ "\${#renamed[@]}" -gt 0 ]; then
        python3 - ${prefix}.json "\${renamed[@]}" <<'END_PYTHON'
import json, os, sys
report_path, pairs = sys.argv[1], sys.argv[2:]
renamed = dict(zip(pairs[0::2], pairs[1::2]))
with open(report_path) as fh:
    report = json.load(fh)
for record in report if isinstance(report, list) else [report]:
    for mate in ('fastq1', 'fastq2'):
        old = record.get(mate + '_out_name')
        if old in renamed:
            record[mate + '_out_name'] = renamed[old]
            if record.get(mate + '_out_path'):
                record[mate + '_out_path'] = os.path.join(os.path.dirname(record[mate + '_out_path']), renamed[old])
with open(report_path, 'w') as fh:
    json.dump(report, fh, indent=4)
    fh.write('\\n')
END_PYTHON
    fi
    """

    stub:
    def args         = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    def hostile_opts = [oneLine(args), "--aligner ${aligner}", '--reorder', '--airplane'].findAll { opt -> opt }.join(' ')
    def cache_dir  = aligner == 'minimap2' || reference_dir instanceof List ? '.' : reference_dir.toString()
    def stub_reads   = meta.single_end
        ? "echo '' | gzip > ${prefix}.clean.fastq.gz"
        : "echo '' | gzip > ${prefix}.clean_1.fastq.gz\n    echo '' | gzip > ${prefix}.clean_2.fastq.gz"
    """
    export HOSTILE_CACHE_DIR=${cache_dir}
    printf '%s\\t%s\\n' hostile ${shellQuote(hostile_opts)} > ${prefix}.args.txt
    ${stub_reads}

    touch ${prefix}.json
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
