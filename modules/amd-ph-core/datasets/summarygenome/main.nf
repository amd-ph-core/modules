// Enumerate every assembly under a parent taxon in one `datasets summary` call, without
// fetching genome data. Ported from securebio/nao-mgs-workflow ENUMERATE_VIRAL_ACCESSIONS,
// without `dataformat`, which source-built images lack.
process DATASETS_SUMMARYGENOME {

    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'quay.io/staphb/ncbi-datasets:18.35.0'

    input:
    tuple val(meta), val(taxon)

    output:
    tuple val(meta), path("*.assembly_report.jsonl.gz"), emit: report
    tuple val(meta), path("*.accessions.txt")          , emit: accessions
    tuple val("${task.process}"), val('ncbi-datasets-cli'), eval('datasets --version 2>&1 | sed "s/datasets version: //"'), emit: versions_ncbidatasetscli, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: '--assembly-source all'
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail

    # 1. Enumerate all assemblies under the taxon.
    datasets summary genome taxon ${taxon} \\
        --as-json-lines \\
        ${args} \\
        > ${prefix}.assembly_report.jsonl

    # 2. Take each record's first "accession" (not the nested paired_ or current_accession).
    awk 'match(\$0, /"accession":"[^"]*"/) { print substr(\$0, RSTART+13, RLENGTH-14) }' \\
        ${prefix}.assembly_report.jsonl \\
        | LC_ALL=C sort \\
        > ${prefix}.accessions.txt

    # A taxon with no assemblies is a bad input.
    if [ ! -s ${prefix}.accessions.txt ]; then
        echo "No assemblies found for taxon ${taxon}" >&2
        exit 1
    fi

    gzip -n ${prefix}.assembly_report.jsonl
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Lint accepts only this exact form.
    """
    echo "" | gzip > ${prefix}.assembly_report.jsonl.gz
    touch ${prefix}.accessions.txt
    """
}
