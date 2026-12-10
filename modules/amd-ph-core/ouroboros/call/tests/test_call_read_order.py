"""pytest: SMA-209, OUROBOROS_CALL does not depend on the order of reads in the SAM.

irma-core merge-sam writes its records in a different order on every run. var_call_stats.py must give a
byte-identical pileup, and call.py identical outputs, for any order of the same reads.

Run: python -m pytest modules/amd-ph-core/ouroboros/call/tests
"""

import random
import subprocess
import sys
from pathlib import Path

import pytest

msgpack = pytest.importorskip("msgpack")

HERE = Path(__file__).resolve().parent
BIN = HERE.parent / "resources" / "usr" / "bin"
REF_LEN = 400


def make_reads(rng, ref, n=3000):
    """Mixed-CIGAR reads (M, I, D, S) with random qualities; a few inserts are shared by many reads."""
    reads = []
    for i in range(n):
        start = rng.randrange(0, REF_LEN - 120)
        m1, m2 = rng.randrange(20, 50), rng.randrange(20, 50)
        seq1 = list(ref[start : start + m1])
        if rng.random() < 0.3:  # substitution, sometimes an N
            seq1[rng.randrange(m1)] = rng.choice("ACGTN")
        kind = rng.random()
        if kind < 0.2:  # insertion, from a small set so counts and quality sums accumulate
            ins = rng.choice(["a", "ct", "gga"]).upper()
            body = "".join(seq1) + ins + ref[start + m1 : start + m1 + m2]
            cigar = f"{m1}M{len(ins)}I{m2}M"
        elif kind < 0.3:  # deletion
            d = rng.randrange(1, 4)
            body = "".join(seq1) + ref[start + m1 + d : start + m1 + d + m2]
            cigar = f"{m1}M{d}D{m2}M"
        else:
            body = "".join(seq1) + ref[start + m1 : start + m1 + m2]
            cigar = f"{m1 + m2}M"
        if rng.random() < 0.2:  # leading soft clip
            body = "NN" + body
            cigar = "2S" + cigar
        qual = "".join(chr(33 + rng.randrange(2, 41)) for _ in body)
        flag = 16 if rng.random() < 0.5 else 0
        reads.append("\t".join([f"r{i}", str(flag), "ref", str(start + 1), "60", cigar, "*", "0", "0", body, qual]))
    return reads


def pileup(tmp_path, name, ref_fa, reads):
    sam = tmp_path / f"{name}.sam"
    sam.write_text(f"@HD\tVN:1.6\n@SQ\tSN:ref\tLN:{REF_LEN}\n" + "\n".join(reads) + "\n")
    subprocess.run(
        [sys.executable, str(BIN / "var_call_stats.py"), ref_fa, sam, tmp_path / name], check=True, capture_output=True
    )
    return (tmp_path / f"{name}.pileup.msgpack").read_bytes()


@pytest.fixture
def data(tmp_path):
    rng = random.Random(209)
    ref = "".join(rng.choice("ACGT") for _ in range(REF_LEN))
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">ref\n" + ref + "\n")
    return rng, ref_fa, make_reads(rng, ref)


def test_pileup_and_calls_independent_of_read_order(tmp_path, data):
    rng, ref_fa, reads = data
    outs = []
    for k in range(3):
        order = reads[:]
        rng.shuffle(order)
        pb = pileup(tmp_path, f"p{k}", ref_fa, order)
        subprocess.run(
            [
                sys.executable,
                str(BIN / "call.py"),
                "--print-all-sites",
                "--no-gap-allele",
                "--min-count",
                "2",
                ref_fa,
                tmp_path / f"c{k}",
                tmp_path / f"p{k}.pileup.msgpack",
            ],
            check=True,
            capture_output=True,
            cwd=tmp_path,
        )
        called = {p.name.replace(f"c{k}", "c"): p.read_bytes() for p in tmp_path.glob(f"c{k}*") if p.is_file()}
        outs.append((pb, called))
    assert outs[0][1], "call.py wrote nothing"
    assert "c-insertions.txt" in outs[0][1]
    for pb, called in outs[1:]:
        assert pb == outs[0][0]
        assert called == outs[0][1]


def test_keys_sorted_and_insert_quality_matches_per_read_mean(tmp_path, data):
    _, ref_fa, reads = data
    t = msgpack.unpackb(pileup(tmp_path, "p", ref_fa, reads), raw=False, strict_map_key=False)
    for cell in t["counts"]:
        assert list(cell) == sorted(cell, key=lambda b: (b == "N", b))  # ties: A, C, G, T, then N
    for k in ("ins_c", "ins_q", "del_c"):
        assert list(t[k]) == sorted(t[k])
        for inner in t[k].values():
            assert list(inner) == sorted(inner)
    assert list(t["aln"]) == sorted(t["aln"])

    # The old per-read float sum: for each read, mean(Phred+33 bytes of the insert) - 33.
    want = {}
    for r in reads:
        f = r.split("\t")
        pos, qpos = int(f[3]) - 1, 0
        for n, op in ((int(n), op) for n, op in __import__("re").findall(r"(\d+)([MIDS])", f[5])):
            if op == "I":
                ins = f[9][qpos : qpos + n].lower()
                d = want.setdefault(pos - 1, {})
                d[ins] = d.get(ins, 0.0) + sum(ord(c) for c in f[10][qpos : qpos + n]) / n - 33
            if op in "MIS":
                qpos += n
            if op in "MD":
                pos += n
    assert want and set(want) == set(t["ins_q"])
    for p, d in want.items():
        assert set(d) == set(t["ins_q"][p])
        for ins, q in d.items():
            assert t["ins_q"][p][ins] == pytest.approx(q, rel=1e-12)


def test_plurality_tie_prefers_a_base_over_n(tmp_path):
    """Two reads say T and two say N at position 3: the consensus is T, whatever the read order."""
    ref = "ACGTACGTAC"
    (tmp_path / "ref.fa").write_text(">ref\n" + ref + "\n")
    for k, order in enumerate([["T", "N", "T", "N"], ["N", "N", "T", "T"]]):
        reads = [f"r{i}\t0\tref\t1\t60\t10M\t*\t0\t0\tACG{b}ACGTAC\tIIIIIIIIII" for i, b in enumerate(order)]
        pileup(tmp_path, f"t{k}", tmp_path / "ref.fa", reads)
        subprocess.run(
            [
                sys.executable,
                str(BIN / "call.py"),
                "--print-all-sites",
                "--no-gap-allele",
                tmp_path / "ref.fa",
                tmp_path / f"c{k}",
                tmp_path / f"t{k}.pileup.msgpack",
            ],
            check=True,
            capture_output=True,
            cwd=tmp_path,
        )
        cons = "".join(
            line.strip() for line in (tmp_path / f"c{k}.fasta").read_text().splitlines() if not line.startswith(">")
        )
        assert cons[3] == "T"
