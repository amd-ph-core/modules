// OUROBOROS_POLISH: the iterative polish loop for one bin, in one task. Each iteration aligns
// the reads to the current reference, winnows to best-per-read, scores, and amends the reference
// from the pileup, until the reference stops changing, the score plateaus, or max_iter. The
// highest-scoring iteration's reference and SAM go to variant calling.
//
// The loop runs inside the task because Nextflow's in-workflow iteration does not handle many
// bins in flight. RAMMAP is the default aligner; LOCALSW is for the sub-5% minority-variant layer.

process OUROBOROS_POLISH {
    tag "${meta.id}_${gene}"
    label 'process_high'

    container 'oamd-bio-python:3.12-orb'

    input:
    tuple val(meta), val(gene), path(reads), path(ref), path(deflation)
    val align_opts
    val max_iter

    output:
    tuple val(meta), val(gene), path("polished.ref"), path("polished.sam"), env('CONVERGE_REASON'), emit: aligned
    tuple val(meta), val(gene), env('INDELS_FOLDED')                      , emit: indels_folded
    tuple val(meta), val(gene), path("iter_timings.tsv")                  , emit: timings
    tuple val("${task.process}"), val('irma_core'), eval('irma-core --version 2>&1 | grep -oE "[0-9][^ ]*" | head -1'), emit: versions_irmacore, topic: versions
    tuple val("${task.process}"), val('rammap'), eval('rammap --version 2>/dev/null | grep -oE "[0-9][^ ]*" | head -1 || echo unknown'), emit: versions_rammap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def required = ['aligner', 'sw_match', 'sw_mismatch', 'sw_gap_open', 'sw_gap_extend', 'term_ext',
                    'ins_fold_freq', 'del_fold_freq', 'mut_min_strand_frac']
    def missing = required.findAll { k -> !align_opts.containsKey(k) }
    if (missing) {
        error "OUROBOROS_POLISH: align_opts is missing required key(s): ${missing.join(', ')}"
    }

    def o  = align_opts
    // local_sw's gap-open excludes the first extension; IRMA's includes it.
    def go = (o.sw_gap_open as int) - (o.sw_gap_extend as int)
    // 1-based SAM column of AS:i:, which differs by aligner.
    def AS_COL = [ RAMMAP:14 ]          // local_sw's AS is column 12, winnow_pileup's default
    def sf = AS_COL.containsKey(o.aligner) ? "--score-field ${AS_COL[o.aligner]}" : ''
    def known = ['RAMMAP','LOCALSW']
    if (!known.contains(o.aligner)) {
        error "OUROBOROS_POLISH: unknown aligner '${o.aligner}'. Known: ${known.join(', ')}"
    }
    def mut_opt = ((o.mut_min_strand_frac as float) > 0 ? "--mut-min-strand-frac ${o.mut_min_strand_frac} " : '') +
                  ((o.get('mut_min_depth', 0) as int) > 0 ? "--mut-min-depth ${o.mut_min_depth} " : '')
    // Keep zero-coverage columns as N so coordinates stay fixed. Compared as a string: a CLI
    // param "false" is truthy in Groovy.
    def maskunc = o.get('mask_uncovered', false).toString().toLowerCase() == 'true' ? '--mask-uncovered' : ''
    // Keep the reference base at uncovered columns so the next iteration can still align there.
    // Pair with CALL's min_consensus_depth >= 1.
    def carryunc = o.get('carry_uncovered', false).toString().toLowerCase() == 'true' ? '--carry-uncovered' : ''
    """
    set -e
    # Files are rewritten on every pass; tasks run under noclobber.
    set +C

    # Inflate once: only the reference changes between iterations.
    cat ${reads} > all_patterns.fa
    irma-core xflate --inflate ${deflation} all_patterns.fa > reads.fastq

    REF=${ref}
    BEST_SCORE=""
    INDELS_FOLDED=0
    PREV_SCORE=""

    # Seed the outputs, so a bin that never aligns still reports a result.
    cp "\$REF" polished.ref
    : > polished.sam
    printf 'iter\\tseconds\\tindex_s\\talign_s\\tscore\\tconverged\\treason\\n' > iter_timings.tsv

    for iter in \$(seq 1 ${max_iter}); do
        t0=\$(date +%s)
        DONE=0
        REASON=not_converged

        # ── ALIGN (threaded over this bin's reads; the SW kernel is itself SIMD) ────────────────────
        ti=\$(date +%s)
        case "${o.aligner}" in
          LOCALSW)
            local_sw "\$REF" reads.fastq ${o.sw_match} ${o.sw_mismatch} ${go} ${o.sw_gap_extend} \\
                ${task.cpus} ${o.term_ext} > raw_\${iter}.sam ;;
          RAMMAP)
            rammap -a -x sr --secondary no -t ${task.cpus} "\$REF" reads.fastq > raw_\${iter}.sam 2>/dev/null ;;
        esac
        talign=\$(date +%s)

        # ── WINNOW + PILEUP + SCORE (one streaming pass, no concatenated intermediate SAM) ──────────
        SCORE=\$(winnow_pileup.py ${sf} "\$REF" win_\${iter}.sam pileup_\${iter}.json --in-sams raw_\${iter}.sam)
        rm -f raw_\${iter}.sam

        # ── REFINE: amend the reference from this iteration's pileup ────────────────────────────────
        combine_sam_stats.py "\$REF" \\
            --name ${gene} \\
            --insertion-threshold ${o.ins_fold_freq} \\
            --deletion-threshold ${o.del_fold_freq} \\
            ${mut_opt} ${maskunc} ${carryunc} \\
            --indel-flag-file indel.flag \\
            pileup_\${iter}.json > next_\${iter}.ref

        # folded is OR-accumulated: ANY iteration folding an indel marks the bin for the stitch gate.
        [ "\$(cat indel.flag)" != "0" ] && INDELS_FOLDED=1

        # Nothing aligned, so the amended reference is empty: stop and keep the last good one.
        if ! grep -q '[ACGTNacgtn]' next_\${iter}.ref 2>/dev/null; then
            DONE=1
            REASON=no_alignments
            t1=\$(date +%s)
            printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "\$iter" "\$(( t1 - t0 ))" \\
                "\$(( ti - t0 ))" "\$(( talign - ti ))" "\$SCORE" "\$DONE" "\$REASON" >> iter_timings.tsv
            break
        fi

        # ── track the BEST-scoring iteration: its (ref, sam) is what CALL consumes ──────────────────
        if [ -z "\$BEST_SCORE" ] || [ "\$SCORE" -gt "\$BEST_SCORE" ]; then
            BEST_SCORE=\$SCORE
            cp "\$REF" polished.ref
            cp win_\${iter}.sam polished.sam
        fi

        # ── CONVERGENCE: byte fixpoint, or a score plateau ──────────────────────────────────────────
        # The plateau test stops references that alternate between two states.
        if cmp -s "\$REF" next_\${iter}.ref; then
            DONE=1; REASON=reference_stable
        elif [ -n "\$PREV_SCORE" ] && [ "\$SCORE" -le "\$PREV_SCORE" ]; then
            DONE=1; REASON=score_plateau
        fi

        t1=\$(date +%s)
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "\$iter" "\$(( t1 - t0 ))" \\
            "\$(( ti - t0 ))" "\$(( talign - ti ))" "\$SCORE" "\$DONE" "\$REASON" >> iter_timings.tsv

        PREV_SCORE=\$SCORE
        REF=next_\${iter}.ref
        [ "\$DONE" -eq 1 ] && break
        rm -f win_\$(( iter - 1 )).sam 2>/dev/null || true
    done

    # Terminal state, exported so the caller can route a bin that produced nothing away from variant
    # calling rather than feeding it a zero-byte SAM.
    CONVERGE_REASON=\$REASON
    """

    stub:
    """
    touch polished.ref polished.sam
    INDELS_FOLDED=0
    CONVERGE_REASON=reference_stable
    printf 'iter\\tseconds\\tindex_s\\talign_s\\tscore\\tconverged\\treason\\n1\\t0\\t0\\t0\\t0\\t1\\treference_stable\\n' > iter_timings.tsv
    """
}
