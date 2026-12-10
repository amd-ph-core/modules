//
// Sort reads into bins at a taxonomic rank: kraken2 first, then optional translated (mmseqs)
// and dense-panel (minimap2) searches over the reads kraken2 left unbinned.
//

include { KRAKEN2HUNTER_CLASSIFY } from '../../../modules/amd-ph-core/kraken2hunter/classify/main'
include { BINMAN_RESIDUAL        } from '../../../modules/amd-ph-core/binman/residual/main'
include { MMSEQS_EASYSEARCH      } from '../../../modules/nf-core/mmseqs/easysearch/main'
include { MINIMAP2_ALIGN         } from '../../../modules/nf-core/minimap2/align/main'
include { BINMAN_ASSIGNBINS      } from '../../../modules/amd-ph-core/binman/assignbins/main'

workflow BINMAN_BIN_READS {

    take:
    ch_reads          // channel: [ val(meta), [ reads ] ]
    ch_kraken2_db     // channel: path(db)
    bin_rank          // val: rank bins resolve to, e.g. 'family'
    ch_mmseqs_db      // channel: path(db)            -- ignored unless run_mmseqs
    ch_panel          // channel: path(fasta)         -- ignored unless run_minimap2
    ch_panel_blocks   // channel: path(tsv)           -- ignored unless run_minimap2
    run_mmseqs        // val: enable the translated-search tier
    run_minimap2      // val: enable the dense-panel nucleotide tier

    main:
    // Versions go to the versions topic. Set a tier's flag only when its reference is supplied.

    // Tier 1: classify and bin at the requested rank in one pass.
    KRAKEN2HUNTER_CLASSIFY(ch_reads, ch_kraken2_db, bin_rank)

    // The residual pool. A sample with no unresolved bin still gets one.
    ch_residual_in = ch_reads
        .map { meta, _reads -> [ meta, [] ] }
        .join(KRAKEN2HUNTER_CLASSIFY.out.unresolved,   remainder: true)
        .join(KRAKEN2HUNTER_CLASSIFY.out.unclassified, remainder: true)
        .map { meta, _placeholder, unres, unc -> [ meta, unres ?: [], unc ?: [] ] }

    BINMAN_RESIDUAL(ch_residual_in)

    // Tier 2: translated search. A tier that is off emits a per-sample [] placeholder, not
    // channel.empty(), so the joins below always find a partner.
    ch_mmseqs_hits = ch_reads.map { meta, _reads -> [ meta, [] ] }
    if (run_mmseqs) {
        // MMSEQS_EASYSEARCH wants a meta on the database; .first() makes it a value channel.
        MMSEQS_EASYSEARCH(
            BINMAN_RESIDUAL.out.residual,
            ch_mmseqs_db.map { db -> [ [ id:'target' ], db ] }.first(),
        )
        ch_mmseqs_hits = MMSEQS_EASYSEARCH.out.tsv
    }

    // Tier 3: dense-panel nucleotide recruitment. The caller sets the preset and -f 0 through
    // ext.args. No MAPQ filter: on a dense panel MAPQ is near zero for the reads it exists to catch.
    ch_paf = ch_reads.map { meta, _reads -> [ meta, [] ] }
    if (run_minimap2) {
        MINIMAP2_ALIGN(
            BINMAN_RESIDUAL.out.residual,
            ch_panel.map { panel -> [ [ id:'panel' ], panel ] }.first(),
            false,  // bam_format
            '',     // bam_index_extension
            false,  // cigar_paf_format
            false,  // cigar_bam
        )
        ch_paf = MINIMAP2_ALIGN.out.paf
    }

    // Fold enrichment hits into the tier-1 bins.
    ch_assign = BINMAN_RESIDUAL.out.residual
        .join(KRAKEN2HUNTER_CLASSIFY.out.bin_manifest)
        .join(ch_mmseqs_hits)
        .join(ch_paf)

    // .first() makes a value channel; a queue channel would feed only the first sample.
    BINMAN_ASSIGNBINS(ch_assign, ch_panel_blocks.ifEmpty([]).first())

    emit:
    report        = KRAKEN2HUNTER_CLASSIFY.out.report       // channel: [ meta, txt ]
    bins          = KRAKEN2HUNTER_CLASSIFY.out.bins         // channel: [ meta, [ fastq.gz ] ]
    bin_manifest  = KRAKEN2HUNTER_CLASSIFY.out.bin_manifest // channel: [ meta, tsv ]
    bins_enriched = BINMAN_ASSIGNBINS.out.bins              // channel: [ meta, [ fastq.gz ] ]
    residual      = BINMAN_ASSIGNBINS.out.residual          // channel: [ meta, [ fastq.gz ] ]
    assignment    = BINMAN_ASSIGNBINS.out.report            // channel: [ meta, tsv ]
}
