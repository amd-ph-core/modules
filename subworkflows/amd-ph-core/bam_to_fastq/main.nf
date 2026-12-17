//
// Convert BAMs to FASTQ, reading whether each is paired from its records
// (meta.single_end). A BAM with no reads continues as an empty run with a warning;
// one with no pairs but both kinds of unpaired reads is refused.
//
include { SAMTOOLS_COLLATEFASTQ } from '../../../modules/amd-ph-core/samtools/collatefastq/main'

workflow BAM_TO_FASTQ {

    take:
    ch_bam // channel: [ val(meta), path(bam) ]; meta.single_end is read only for a BAM with no reads, as its layout (unset: single-end)

    main:
    SAMTOOLS_COLLATEFASTQ (
        ch_bam,
        channel.value([ [:], [], [] ])  // no reference: BAM (or SAM) only
    )

    SAMTOOLS_COLLATEFASTQ.out.read_counts
        .join(SAMTOOLS_COLLATEFASTQ.out.fastq, failOnMismatch: true, failOnDuplicate: true)
        .join(SAMTOOLS_COLLATEFASTQ.out.fastq_other, failOnMismatch: true, failOnDuplicate: true)
        .join(SAMTOOLS_COLLATEFASTQ.out.fastq_singleton, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_bam, failOnMismatch: true, failOnDuplicate: true)
        .multiMap { meta, n_1, _n_2, n_other, n_singleton, pair, other, singleton, bam ->
            def paired   = (n_1 as long) > 0
            def unpaired = [ [ other, n_other as long ], [ singleton, n_singleton as long ] ].findAll { _f, n -> n > 0 }
            def reads
            def orphans  = []
            def empty_paired = false
            if (paired) {
                // sort(false) sorts a copy: pair is the task's output list, which publishDir may still be reading.
                reads   = pair.sort(false) { f -> f.name }
                orphans = unpaired
            }
            else if (unpaired.size() == 1) {
                reads = unpaired[0][0]
            }
            else if (unpaired.isEmpty()) {
                // No records: an empty run, laid out by the caller's meta.single_end (unset: single-end).
                empty_paired = meta.single_end == false
                log.warn "BAM_TO_FASTQ: '${meta.id}': the BAM ${bam.name} holds no primary reads; it continues as an empty ${empty_paired ? 'paired-end' : 'single-end'} run."
                reads = empty_paired ? pair.sort(false) { f -> f.name } : other
            }
            else {
                error "BAM_TO_FASTQ: '${meta.id}': the BAM ${bam.name} holds no read pairs but both unflagged reads and reads flagged paired with no mate, so its layout is ambiguous. Convert it to FASTQ by hand."
            }
            def out_meta = meta + [ single_end: !(paired || empty_paired) ]
            reads:   [ out_meta, reads ]
            orphans: [ out_meta, orphans.collect { f, _n -> f }, orphans.sum(0L) { _f, n -> n } ]
        }
        .set { ch_converted }

    emit:
    reads   = ch_converted.reads   // channel: [ val(meta), path(reads) ], meta.single_end set from the records
    orphans = ch_converted.orphans // channel: [ val(meta), [ path(fastq) ], val(n_reads) ], one per BAM; empty list and 0 when it had none
}
