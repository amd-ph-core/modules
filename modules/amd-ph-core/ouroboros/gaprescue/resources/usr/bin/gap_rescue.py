#!/usr/bin/env python3
"""gap_rescue.py -- fill divergence holes in one bin's consensus, and touch nothing else.

A *divergence hole* is a window where the sample sits below the recruiter's identity floor
against its bin reference: no read is recruited there, the column is uncovered, and CALL
reports it as an N run. Pathogen-agnostic; characterised on lyssavirus, where the holes land
in the P gene and the G-L pseudogene (lab notebook 2026-08-31, 2026-09-01, 2026-12-03).

Two read pools carry the missing sequence:

  clipped        reads that WERE recruited and align up to the hole edge, then soft-clip.
  unrecruited    reads that never entered any bin (the sample's .nomatch residue), pulled by
                 exact k-mer match to the PANEL record's window -- the panel is the one place
                 that window still holds real bases.

The pool is blastn-aligned onto the panel window at a RELAXED identity floor that applies only
inside the window, and each column is majority-called at a depth floor. Rescued bases are
spliced into the consensus; nothing outside an N run is read, written or re-called.

Inputs are one bin: its consensus, its BAM (on the same coordinates, i.e. polish run with
carry_uncovered), the sample's nomatch FASTA, and the panel. Reads are deflated: a header
`>C371%2` is one pattern standing for two reads, and is counted twice.

Outputs:
  <prefix>.fa   the consensus with holes filled (UPPERCASE; header carries rescued=<n>)
  <prefix>.tsv  one row per hole: coordinates, pool sizes, bases filled, depth, identity
"""

import argparse
import collections
import csv
import os
import subprocess
import sys
import tempfile

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    """[(name, uppercase sequence)] in file order."""
    recs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf).upper()))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf).upper()))
    return recs


def pattern_count(name):
    """Deflated reads are named <id>%<count>; anything else counts once."""
    if "%" in name:
        try:
            return max(1, int(name.rsplit("%", 1)[1].split()[0]))
        except ValueError:
            return 1
    return 1


# ------------------------------------------------------------------ locating the holes
def n_runs(seq, min_run):
    """[(start, end)] 1-based inclusive runs of non-ACGT at least min_run long."""
    runs, i, n = [], 0, len(seq)
    while i < n:
        if seq[i] not in "ACGT":
            j = i
            while j < n and seq[j] not in "ACGT":
                j += 1
            if j - i >= min_run:
                runs.append((i + 1, j))
            i = j
        else:
            i += 1
    return runs


def map_to_panel(consensus, panel_seq, threads, tmp):
    """consensus 1-based position -> panel 1-based position, from blastn HSPs.

    The consensus carries indels the panel record does not, so a hole at consensus 4455-5020
    is NOT panel 4455-5020. Only positions OUTSIDE the holes are needed (they are the anchors),
    and those are exactly what the HSPs cover. Plus-strand HSPs are taken best-first and kept
    only if they overlap no already-mapped consensus position, so a repeat cannot remap a
    region twice.
    """
    q, s = os.path.join(tmp, "cons.fa"), os.path.join(tmp, "panel.fa")
    with open(q, "w") as fh:
        fh.write(f">c\n{consensus}\n")
    with open(s, "w") as fh:
        fh.write(f">p\n{panel_seq}\n")
    out = subprocess.run(
        [
            "blastn",
            "-task",
            "blastn",
            "-dust",
            "no",
            "-evalue",
            "1e-10",
            "-query",
            q,
            "-subject",
            s,
            "-outfmt",
            "6 qstart qend sstart send bitscore qseq sseq",
        ],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    hsps = []
    for line in out.splitlines():
        qs, qe, ss, se, bits, qseq, sseq = line.split("\t")
        if int(se) < int(ss):
            continue
        hsps.append((float(bits), int(qs), int(qe), int(ss), qseq.upper(), sseq.upper()))
    m = {}
    for _bits, qs, qe, ss, qseq, sseq in sorted(hsps, reverse=True):
        if any(p in m for p in range(qs, qe + 1)):
            continue
        ci, pi = qs - 1, ss - 1
        for a, b in zip(qseq, sseq):
            if a != "-":
                ci += 1
            if b != "-":
                pi += 1
            if a != "-" and b != "-":
                m[ci] = pi
    return m


def panel_window(cmap, start, end, panel_len, flank):
    """(panel_start, panel_end, inner_left, inner_right) for a consensus hole, or None.

    Anchors are the nearest MAPPED consensus positions outside the hole. A terminal hole has
    an anchor on one side only; the align fill places each read independently and needs no
    anchor, so the missing side is bounded by the hole length instead of being dropped.
    """
    left = max((cmap[q] for q in range(start - 1, max(0, start - 400), -1) if q in cmap), default=None)
    right = min((cmap[q] for q in range(end + 1, end + 400) if q in cmap), default=None)
    hole = end - start + 1
    if left is None and right is None:
        return None
    if left is None:
        left = max(1, right - hole)
    if right is None:
        right = min(panel_len, left + hole)
    if right <= left:
        return None
    pa, pb = max(1, left - flank), min(panel_len, right + flank)
    return pa, pb, left - pa, pb - right


# ------------------------------------------------------------------ collecting evidence
def clipped_pool(bam, contig, start, end, reach):
    """Whole reads abutting a hole, from the bin's BAM: [(seq, count)]."""
    reads = {}
    for region in (f"{contig}:{max(1, start - reach)}-{max(1, start - 1)}", f"{contig}:{end + 1}-{end + reach}"):
        out = subprocess.run(["samtools", "view", bam, region], capture_output=True, text=True).stdout
        for line in out.splitlines():
            f = line.split("\t")
            if len(f) > 9 and f[9] != "*":
                reads[f[0] + "\t" + f[9]] = (f[9].upper(), pattern_count(f[0]))
    return list(reads.values())


def kmer_pool(nomatch, target, k, min_hits, stride):
    """Unrecruited reads carrying the window, by exact k-mer to the panel scaffold."""
    km = set()
    for i in range(len(target) - k + 1):
        s = target[i : i + k]
        if "N" not in s:
            km.add(s)
            km.add(rc(s))
    hits = []
    for name, s in read_fasta(nomatch):
        n = 0
        for i in range(0, len(s) - k + 1, stride):
            if s[i : i + k] in km:
                n += 1
                if n >= min_hits:
                    hits.append((s, pattern_count(name)))
                    break
    return hits


# ------------------------------------------------------------------ relaxed realignment
def align_fill(reads, scaffold, pid_floor, min_len, min_depth, threads, tmp):
    """blastn the pool onto the scaffold at a relaxed floor; count-weighted majority per column.

    Returns (called, reads_used, depth_per_column).
    """
    qfa, sfa = os.path.join(tmp, "q.fa"), os.path.join(tmp, "s.fa")
    with open(qfa, "w") as fh:
        for i, (r, _c) in enumerate(reads):
            fh.write(f">{i}\n{r}\n")
    with open(sfa, "w") as fh:
        fh.write(f">scaffold\n{scaffold}\n")
    db = os.path.join(tmp, "db")
    subprocess.run(["makeblastdb", "-in", sfa, "-dbtype", "nucl", "-out", db], stdout=subprocess.DEVNULL, check=True)
    out = subprocess.run(
        [
            "blastn",
            "-task",
            "blastn",
            "-word_size",
            "9",
            "-dust",
            "no",
            "-evalue",
            "1e-3",
            "-num_threads",
            str(threads),
            "-query",
            qfa,
            "-db",
            db,
            "-max_target_seqs",
            "1",
            "-max_hsps",
            "1",
            "-outfmt",
            "6 qseqid pident length sstart send qseq sseq",
        ],
        capture_output=True,
        text=True,
        check=True,
    ).stdout

    cols = [collections.Counter() for _ in scaffold]
    used = 0
    for line in out.splitlines():
        qid, pid, ln, ss, se, qseq, sseq = line.split("\t")
        if float(pid) < pid_floor or int(ln) < min_len:
            continue
        w = reads[int(qid)][1]
        used += w
        ss, se = int(ss), int(se)
        step = 1 if se >= ss else -1
        # blast reports the subject 5'->3'; on a minus hit walk the scaffold backwards and
        # complement the query, so every observation lands in scaffold orientation.
        pos = ss - 1
        for qb, sb in zip(qseq.upper(), sseq.upper()):
            if sb == "-":
                continue  # insertion vs the scaffold: not a column
            if qb != "-":
                cols[pos][qb if step == 1 else qb.translate(COMP)] += w
            pos += step
    called, depth = [], []
    for c in cols:
        tot = sum(c.values())
        depth.append(tot)
        if tot < min_depth:
            called.append("N")
            continue
        b, _n = c.most_common(1)[0]
        called.append(b if b in "ACGT" else "N")
    return "".join(called), used, depth


def pct_identity(a, b):
    """Column identity of two equal-length, co-ordinate-locked strings over ACGT-vs-ACGT."""
    ok = [(x, y) for x, y in zip(a, b) if x in "ACGT" and y in "ACGT"]
    return (100.0 * sum(1 for x, y in ok if x == y) / len(ok)) if ok else 0.0


# ------------------------------------------------------------------ driver
COLUMNS = [
    "sample",
    "target",
    "hole_start",
    "hole_end",
    "hole_len",
    "panel_start",
    "panel_end",
    "reads_clipped",
    "reads_unrecruited",
    "reads_used",
    "filled",
    "filled_pct",
    "median_depth",
    "pct_id_to_panel",
    "outcome",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--consensus", required=True, help="the bin consensus (N marks uncalled)")
    ap.add_argument("--bam", required=True, help="the bin BAM, indexed")
    ap.add_argument("--nomatch", required=True, help="the sample's unrecruited reads (FASTA)")
    ap.add_argument("--panel", required=True, help="the reference panel FASTA")
    ap.add_argument("--target", required=True, help="panel record name of this bin")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--min-run", type=int, default=60, help="shortest N run treated as a hole")
    ap.add_argument(
        "--pid", type=float, default=78.0, help="relaxed identity floor INSIDE the hole (78: measured knee vs Sanger)"
    )
    ap.add_argument("--min-hsp-len", type=int, default=40)
    ap.add_argument("--min-depth", type=int, default=3, help="depth to call a rescued column")
    ap.add_argument("--flank", type=int, default=150, help="scaffold flank around the hole")
    ap.add_argument("--reach", type=int, default=250, help="how far from a hole to pull BAM reads")
    ap.add_argument(
        "--kmer",
        type=int,
        default=13,
        help="k for pulling unrecruited reads; the binding constraint on fill. "
        "13 (stride 1) filled the synthetic RABV G-L pseudogene hole 100%% "
        "where 15 (stride 2) filled 48%%, at 100%% identity to truth either way",
    )
    ap.add_argument("--stride", type=int, default=1, help="k-mer scan stride over nomatch")
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()

    cons_recs = read_fasta(args.consensus)
    if not cons_recs:
        sys.exit(f"gap_rescue: {args.consensus} holds no sequence")
    cons_name, cons = cons_recs[0]
    panel = dict(read_fasta(args.panel))
    rows = []

    holes = n_runs(cons, args.min_run)
    pseq = panel.get(args.target)
    edits = []
    if holes and pseq is None:
        for s, e in holes:
            rows.append(
                dict(
                    sample=args.sample,
                    target=args.target,
                    hole_start=s,
                    hole_end=e,
                    hole_len=e - s + 1,
                    outcome="target not in panel",
                )
            )
        holes = []

    if holes:
        with tempfile.TemporaryDirectory() as tmp:
            cmap = map_to_panel(cons, pseq, args.threads, tmp)
            targets = {}
            for s, e in holes:
                w = panel_window(cmap, s, e, len(pseq), args.flank)
                if w is None:
                    rows.append(
                        dict(
                            sample=args.sample,
                            target=args.target,
                            hole_start=s,
                            hole_end=e,
                            hole_len=e - s + 1,
                            outcome="no panel anchor on either side",
                        )
                    )
                else:
                    targets[(s, e)] = w
            # One scan of nomatch for all holes: the file is large and the holes are few.
            union = "N".join(pseq[a - 1 : b] for a, b, _l, _r in targets.values())
            unrec = kmer_pool(args.nomatch, union, args.kmer, 2, args.stride) if targets else []

            for (s, e), (pa, pb, li, ri) in targets.items():
                scaffold = pseq[pa - 1 : pb]
                clipped = clipped_pool(args.bam, cons_name, s, e, args.reach)
                pool = clipped + unrec
                row = dict(
                    sample=args.sample,
                    target=args.target,
                    hole_start=s,
                    hole_end=e,
                    hole_len=e - s + 1,
                    panel_start=pa,
                    panel_end=pb,
                    reads_clipped=sum(c for _r, c in clipped),
                    reads_unrecruited=sum(c for _r, c in unrec),
                )
                if not pool:
                    row.update(reads_used=0, filled=0, filled_pct=0.0, median_depth=0, outcome="no reads")
                    rows.append(row)
                    continue
                with tempfile.TemporaryDirectory() as t:
                    filled, used, depth = align_fill(
                        pool, scaffold, args.pid, args.min_hsp_len, args.min_depth, args.threads, t
                    )
                core = filled[li : len(scaffold) - ri]
                cdep = sorted(depth[li : len(scaffold) - ri])
                got = sum(1 for c in core if c in "ACGT")
                row.update(
                    reads_used=used,
                    filled=got,
                    filled_pct=round(100.0 * got / max(1, len(core)), 1),
                    median_depth=cdep[len(cdep) // 2] if cdep else 0,
                    pct_id_to_panel=round(pct_identity(core, scaffold[li : len(scaffold) - ri]), 2),
                    outcome="filled" if got else "below depth floor",
                )
                rows.append(row)
                if got:
                    edits.append((s, e, core))

    # Right to left, so an earlier splice's length change cannot move a later hole.
    patched = cons
    for s, e, core in sorted(edits, reverse=True):
        patched = patched[: s - 1] + core + patched[e:]
    rescued = sum(len([c for c in core if c in "ACGT"]) for _s, _e, core in edits)

    with open(f"{args.prefix}.fa", "w") as fh:
        fh.write(f">{cons_name} rescued={rescued}\n")
        for i in range(0, len(patched), 80):
            fh.write(patched[i : i + 80] + "\n")
    with open(f"{args.prefix}.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", restval="NA")
        w.writeheader()
        w.writerows(rows)
    print(f"{args.sample} {args.target}: {len(holes)} hole(s), {rescued} bases rescued", file=sys.stderr)


if __name__ == "__main__":
    main()
