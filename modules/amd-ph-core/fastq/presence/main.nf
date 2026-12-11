// FASTQ_PRESENCE -- whether a sample's final reads hold any records: empty, nonempty,
// mixed (paired mates that disagree) or unknown (unreadable or malformed), from the first
// record of each file only.

process FASTQ_PRESENCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4e/4e6db926ff90e6612e391c9b2cf5206b7f85785fa9156d2dd6a38b808c8dd0ed/data'
        : 'community.wave.seqera.io/library/python:3.12--5d0cbeb60cdfa6de'}"

    input:
    tuple val(meta), path(reads)               // a sample's final FASTQ: one file, or both mates

    output:
    tuple val(meta), env('PRESENCE'), emit: presence
    tuple val("${task.process}"), val('gzip'), eval("gzip --version | sed '1!d; s/^gzip //'"), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    export LC_ALL=C

    # One file: empty, nonempty or unknown, with the reason for unknown on stderr.
    file_presence() {
        local path=\$1 status
        if [ ! -r "\$path" ]; then
            echo "\$path: could not establish FASTQ presence: not readable" >&2
            echo unknown
            return
        fi
        # gzip reads a 0-byte file as an empty stream, so the magic bytes come first.
        if [ "\$(head -c 2 -- "\$path")" != \$'\\x1f\\x8b' ]; then
            echo "\$path: not a gzip stream (no gzip header)" >&2
            echo unknown
            return
        fi
        # ! exempts the pipeline from errexit and pipefail; >| from noclobber (-C).
        ! gzip -cd -- "\$path" 2>| gzip.err | head -n 4 >| first_record
        status=\${PIPESTATUS[0]}
        # 141: SIGPIPE, once head has its four lines.
        if [ "\$status" -ne 0 ] && [ "\$status" -ne 141 ]; then
            echo "\$path: could not establish FASTQ presence: \$(cat gzip.err)" >&2
            echo unknown
            return
        fi
        # Lines end at \\r\\n, \\r or \\n, as in Python's universal newlines.
        awk -v path="\$path" '
            BEGIN { RS = "\\r\\n|\\r|\\n" }
            { line[NR] = \$0 }
            NR == 4 { exit }
            END {
                if (NR == 0) { print "empty"; exit }
                if (NR == 4 && line[1] ~ /^@/ && line[3] ~ /^[+]/ && length(line[2]) == length(line[4])) { print "nonempty"; exit }
                print path ": first FASTQ record is malformed or truncated" > "/dev/stderr"
                print "unknown"
            }
        ' first_record
    }

    states=()
    for path in ${reads}; do
        states+=("\$(file_presence "\$path")")
    done
    all=" \${states[*]} "
    if [ \${#states[@]} -eq 0 ] || [[ \$all == *" unknown "* ]]; then
        PRESENCE=unknown
    elif [[ \$all != *" nonempty "* ]]; then
        PRESENCE=empty
    elif [[ \$all != *" empty "* ]]; then
        PRESENCE=nonempty
    else
        PRESENCE=mixed
    fi
    """

    stub:
    """
    PRESENCE=nonempty
    """
}
