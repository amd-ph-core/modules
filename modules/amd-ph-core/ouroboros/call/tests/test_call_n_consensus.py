"""pytest: call.py makes no minority variant call where the consensus is N (SMA-276, IRMA 1.4.0 parity).

A column's consensus is N either because N is the plurality allele, or because --min-consensus-depth
masked it while its counts stayed real. Neither may yield a variants.txt row or a VCF record; the alleles
stay in allAlleles with Frequency/Confidence/UBs 'NA'. A normal column is unchanged.

Run: python -m pytest modules/amd-ph-core/ouroboros/call/tests
"""

import subprocess
import sys
from pathlib import Path

import msgpack
import pytest

HERE = Path(__file__).resolve().parent
BIN = HERE.parent / "resources" / "usr" / "bin"
Q = 40  # per-base Phred; the pileup stores summed Phred+33

REF = "ACGTACGTACGTACGTACGT"
NORMAL, MASKED, PLURAL_N = 4, 9, 14  # 0-based columns (ref base A at each)
CALL_OPTS = [
    "--min-count",
    "2",
    "--min-freq",
    "0.005",
    "--min-quality",
    "20",
    "--min-total-col-coverage",
    "10",
    "--conf-not-mac-err",
    "0.5",
    "--sig-level",
    "0.999",
    "--auto-min-freq",
]


def pileup(path):
    counts = [{b: 80} for b in REF]
    counts[NORMAL] = {"A": 60, "G": 20}  # depth 80 >= 50: consensus A, G is a minority variant
    counts[MASKED] = {"A": 30, "G": 12}  # depth 42 < 50: masked N; >= min_total 10, G passes every gate
    counts[PLURAL_N] = {"N": 60, "A": 30, "G": 25}  # N is plurality; non-N depth 55
    quals = [{b: c * (Q + 33) for b, c in col.items()} for col in counts]
    data = {"aln": {}, "counts": counts, "quals": quals, "ins_c": {}, "ins_q": {}, "del_c": {}}
    path.write_bytes(msgpack.packb(data, use_bin_type=True))


def rows(path):
    lines = path.read_text().splitlines()
    return [line.split("\t") for line in lines[1:] if line]


@pytest.mark.parametrize("caller", ["fixed", "binomial"])
def test_no_minority_call_at_n_consensus(tmp_path, caller):
    (tmp_path / "ref.fa").write_text(">seg\n" + REF + "\n")
    pileup(tmp_path / "p.msgpack")
    subprocess.run(
        [
            sys.executable,
            str(BIN / "call.py"),
            "--print-all-sites",
            "--no-gap-allele",
            *CALL_OPTS,
            "--min-consensus-depth",
            "50",
            "--caller",
            caller,
            "ref.fa",
            "seg",
            "p.msgpack",
        ],
        cwd=tmp_path,
        check=True,
        capture_output=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(BIN / "generate_vcf.py"),
            *CALL_OPTS,
            "seg.fasta",
            "seg-allAlleles.txt",
            "seg-insertions.txt",
            "seg-deletions.txt",
            "--out",
            "seg.vcf",
        ],
        cwd=tmp_path,
        check=True,
        capture_output=True,
    )

    cons = "".join((tmp_path / "seg.fasta").read_text().splitlines()[1:])
    assert cons[NORMAL] == "A" and cons[MASKED] == "N" and cons[PLURAL_N] == "N"

    # variants.txt: only the normal column's G, called against consensus A
    var = rows(tmp_path / "seg-variants.txt")
    assert [(int(r[1]), r[3], r[4]) for r in var] == [(NORMAL + 1, "A", "G")]

    # VCF: one record, at the normal column
    vcf = [line.split("\t") for line in (tmp_path / "seg.vcf").read_text().splitlines() if not line.startswith("#")]
    assert [(int(r[1]), r[3], r[4], r[6]) for r in vcf] == [(NORMAL + 1, "A", "G", "PASS")]

    # allAlleles: N-consensus columns keep their rows, with counts and quality but no statistics
    alla = {(int(r[0 + 1]), r[2]): r for r in rows(tmp_path / "seg-allAlleles.txt")}
    for pos, base, count, total, btype in [
        (MASKED, "A", 30, 42, "Minority"),
        (MASKED, "G", 12, 42, "Minority"),
        (PLURAL_N, "N", 60, 55, "Consensus"),
        (PLURAL_N, "A", 30, 55, "Minority"),
        (PLURAL_N, "G", 25, 55, "Minority"),
    ]:
        r = alla[(pos + 1, base)]
        assert (int(r[3]), int(r[4]), float(r[6]), r[10]) == (count, total, Q, btype)
        assert r[5] == r[7] == r[8] == r[9] == "NA"

    # the normal column is reported with full statistics
    g = alla[(NORMAL + 1, "G")]
    assert (int(g[3]), int(g[4]), float(g[5]), g[10]) == (20, 80, 0.25, "Minority")
    assert "NA" not in g[5:10]
