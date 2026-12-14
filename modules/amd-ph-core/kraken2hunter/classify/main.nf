// Classify reads and write per-rank taxonomic bins in the same pass, with Hunter Seabolt's
// kraken2 fork (hseabolt/kraken2 @ 23af0bd, on upstream 2.17.1). No conda: bioconda's kraken2
// has no --bin-out.
//
// bin_rank null or empty means classification only: no --bin-out, no --bin-rank, no bins. That
// mode uses none of the fork's flags, so it also runs on a stock kraken2 image -- which is what
// it is for, as a bridge for consumers that cannot pull the fork yet. Binning is the fork's
// reason to exist; with a rank set, a stock binary still fails on --bin-out as it always did.
process KRAKEN2HUNTER_CLASSIFY {

    tag "${meta.id}"
    label 'process_high'

    // A private image; consumers map it in config.
    container 'oamd-bio-kraken2-hunter:2.17.1_9601df8_v0'

    input:
    tuple val(meta), path(reads)
    path db
    val bin_rank

    output:
    tuple val(meta), path("${meta.id}.kraken2.report.txt")          , emit: report
    tuple val(meta), path("bins/bins.tsv")                          , emit: bin_manifest     , optional: true
    tuple val(meta), path("bins/taxid_*.fastq.gz")                  , emit: bins              , optional: true
    tuple val(meta), path("bins/unresolved_*.fastq.gz")             , emit: unresolved        , optional: true
    tuple val(meta), path("${meta.id}.unclassified*.fastq.gz")      , emit: unclassified      , optional: true
    tuple val(meta), path("${meta.id}.kraken2.output.txt.gz")       , emit: classified_reads  , optional: true
    tuple val("${task.process}"), val('kraken2-hunter'), eval('kraken2 --version | sed -n "s/^Kraken version //p"'), emit: versions_kraken2hunter, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def paired = meta.single_end ? '' : '--paired'
    // kraken2 replaces '#' with '_1'/'_2'.
    def unc = meta.single_end ? "${prefix}.unclassified.fastq" : "${prefix}.unclassified#.fastq"
    def rank = bin_rank?.toString()?.trim()
    def bin_args = rank ? "--bin-out bins --bin-rank ${rank}" : ''
    """
    set -euo pipefail

    ${rank ? 'mkdir -p bins' : ''}

    kraken2 \\
        --db ${db} \\
        --threads ${task.cpus} \\
        ${paired} \\
        --gzip-compressed \\
        --report ${prefix}.kraken2.report.txt \\
        --output ${prefix}.kraken2.output.txt \\
        --unclassified-out '${unc}' \\
        ${bin_args} \\
        ${args} \\
        ${reads}

    # The tool gzips the bins (--bin-compression gzip in ext.args); these two are compressed here.
    # On 0 input sequences kraken2 writes neither, so each is compressed only if it exists: both
    # emits are optional, and a library that is empty after upstream depletion classifies as
    # nothing rather than failing the task (it still gets an empty report and bins.tsv's header).
    for f in ${prefix}.kraken2.output.txt ${prefix}.unclassified*.fastq; do
        [ -e "\$f" ] || continue
        gzip -n "\$f"
    done

    # bins.tsv is the tool's manifest; downstream joins on its taxids, not on filenames. With no
    # bin_rank nothing writes it, and bin_manifest is optional, so the check only applies when binning ran.
    ${rank ? 'test -s bins/bins.tsv' : ''}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p bins
    touch ${prefix}.kraken2.report.txt
    printf '%s\\n' 'bin_taxid\trank\tscientific_name\tfragments\treads\tbases\tsequence_file_1\tsequence_file_2' > bins/bins.tsv
    echo "" | gzip > bins/taxid_12058_Picornaviridae_R1.fastq.gz
    echo "" | gzip > bins/taxid_12058_Picornaviridae_R2.fastq.gz
    echo "" | gzip > bins/unresolved_family_R1.fastq.gz
    echo "" | gzip > bins/unresolved_family_R2.fastq.gz
    echo "" | gzip > ${prefix}.unclassified_1.fastq.gz
    echo "" | gzip > ${prefix}.unclassified_2.fastq.gz
    echo "" | gzip > ${prefix}.kraken2.output.txt.gz
    """
}
