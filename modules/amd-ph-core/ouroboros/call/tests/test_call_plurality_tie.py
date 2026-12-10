"""pytest: SMA-275, call.py breaks plurality consensus ties as IRMA >= 1.4.0 does.

Most reads wins; on a count tie a base beats N (a deliberate deviation from IRMA), then the higher summed base
quality wins; on a count and quality tie IRMA's fixed base order (A, C, G, T, ...) wins. '-' never wins over a
base, whatever its count.

Run: python -m pytest modules/amd-ph-core/ouroboros/call/tests
"""

import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("msgpack")

HERE = Path(__file__).resolve().parent
BIN = HERE.parent / "resources" / "usr" / "bin"
REF = "ACGTACGTAC"
HI, LO = "I", "5"  # Phred 40, Phred 20


def read(i, base, q=HI):
    """A 10M read over REF with `base` at position 4 (1-based) and quality `q` there."""
    return f"r{i}\t0\tref\t1\t60\t10M\t*\t0\t0\tACG{base}ACGTAC\t{HI * 3}{q}{HI * 6}"


def deletion(i):
    """A read with position 4 (1-based) deleted."""
    return f"d{i}\t0\tref\t1\t60\t3M1D6M\t*\t0\t0\tACGACGTAC\t{HI * 9}"


def pileup(tmp_path, name, reads):
    sam = tmp_path / f"{name}.sam"
    sam.write_text(f"@HD\tVN:1.6\n@SQ\tSN:ref\tLN:{len(REF)}\n" + "\n".join(reads) + "\n")
    subprocess.run(
        [sys.executable, str(BIN / "var_call_stats.py"), tmp_path / "ref.fa", sam, tmp_path / name],
        check=True,
        capture_output=True,
    )
    return tmp_path / f"{name}.pileup.msgpack"


def call(tmp_path, name, pileups):
    """Consensus base at position 4 (1-based) from call.py over these pileups, in this order."""
    subprocess.run(
        [
            sys.executable,
            str(BIN / "call.py"),
            "--print-all-sites",
            "--no-gap-allele",
            tmp_path / "ref.fa",
            tmp_path / name,
            *pileups,
        ],
        check=True,
        capture_output=True,
        cwd=tmp_path,
    )
    fasta = (tmp_path / f"{name}.fasta").read_text().splitlines()
    return "".join(line.strip() for line in fasta if not line.startswith(">"))[3]


@pytest.fixture(autouse=True)
def ref(tmp_path):
    (tmp_path / "ref.fa").write_text(">ref\n" + REF + "\n")


def test_count_tie_broken_by_summed_quality(tmp_path):
    """2 A at Q20 vs 2 G at Q40: G wins, though A comes first in every key order."""
    p = pileup(tmp_path, "q", [read(0, "A", LO), read(1, "G"), read(2, "A", LO), read(3, "G")])
    assert call(tmp_path, "q", [p]) == "G"
    # More reads still beats more quality: 3 A at Q20 (sum 60) vs 2 G at Q40 (sum 80).
    p = pileup(tmp_path, "c", [read(0, "A", LO), read(1, "G"), read(2, "A", LO), read(3, "G"), read(4, "A", LO)])
    assert call(tmp_path, "c", [p]) == "A"


def test_count_and_quality_tie_broken_by_base_order(tmp_path):
    """1 G and 1 A at equal quality, from two pileups given in either order: A wins both times.

    Combining pileups G-first puts G first in the column dict; the old strict-'>' loop called G then.
    """
    pg = pileup(tmp_path, "g", [read(0, "G")])
    pa = pileup(tmp_path, "a", [read(1, "A")])
    assert call(tmp_path, "ga", [pg, pa]) == "A"
    assert call(tmp_path, "ag", [pa, pg]) == "A"
    # T before N in IRMA's order, so an equal T/N tie calls T.
    pt = pileup(tmp_path, "t", [read(2, "T")])
    pn = pileup(tmp_path, "n", [read(3, "N")])
    assert call(tmp_path, "nt", [pn, pt]) == "T"


def test_gap_never_wins_over_a_base(tmp_path):
    """3 deletions and 1 C: C is the consensus; '-' wins only an all-deletion column."""
    p = pileup(tmp_path, "d", [deletion(0), deletion(1), deletion(2), read(3, "C", LO)])
    assert call(tmp_path, "d", [p]) == "C"
    p = pileup(tmp_path, "dd", [deletion(0), deletion(1)])
    assert call(tmp_path, "dd", [p]) == "-"


def test_base_beats_n_on_a_count_tie_but_n_with_more_reads_wins(tmp_path):
    """2 T at Q20 vs 2 N at Q40: T wins (IRMA would call N). 2 T vs 3 N: N wins."""
    p = pileup(tmp_path, "tn", [read(0, "T", LO), read(1, "N"), read(2, "T", LO), read(3, "N")])
    assert call(tmp_path, "tn", [p]) == "T"
    p = pileup(tmp_path, "nn", [read(0, "T"), read(1, "N", LO), read(2, "T"), read(3, "N", LO), read(4, "N", LO)])
    assert call(tmp_path, "nn", [p]) == "N"
