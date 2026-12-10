#!/usr/bin/env nextflow

//
// GENOTYPE: type an assembled sequence against a reference database.
//
// Nothing here is pathogen-specific: the database, the thresholds and the meaning of a subject
// name are inputs. Type after assembly, against a dense database; recruitment wants a sparse one.
//

include { BLAST_MAKEBLASTDB } from '../../../modules/nf-core/blast/makeblastdb/main'
include { BLAST_BLASTN      } from '../../../modules/nf-core/blast/blastn/main'
include { GENOTYPE_CALL     } from '../../../modules/amd-ph-core/genotype/call/main'

workflow GENOTYPE {

    take:
        ch_query       // channel: [ val(meta), path(fasta) ]  — sequences to type
        ch_db          // channel: [ val(meta2), path(db) ]    — FASTA when build_db, else a prebuilt BLAST db dir
        build_db       // value:   boolean — build the db from ch_db, or use it as-is
        genotype_opts  // value:   map — columns, min_pident, min_qcov, tie_margin

    main:
        if ( build_db ) {
            BLAST_MAKEBLASTDB( ch_db, [] )
            ch_blast_db = BLAST_MAKEBLASTDB.out.db
        }
        else {
            ch_blast_db = ch_db
        }

        // No taxonomic filtering: curated typing databases generally carry no taxids.
        BLAST_BLASTN( ch_query, ch_blast_db, [], [], false )

        GENOTYPE_CALL( BLAST_BLASTN.out.txt, genotype_opts )

    // Versions go to the versions topic.
    emit:
        calls = GENOTYPE_CALL.out.calls   // channel: [ val(meta), path(*.genotype.tsv) ]
        hits  = BLAST_BLASTN.out.txt      // channel: [ val(meta), path(*.txt) ] — raw hits, for audit
}
