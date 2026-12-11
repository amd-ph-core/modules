# qqq's bin/fastq_presence.py, backslashes doubled for the template, run from stdin.
# Bash, not a .py template: env and eval outputs need a Bash script.
PRESENCE=\$(python3 - ${task.ext.args ?: ''} --reads ${reads} <<'END_PYTHON'
#!/usr/bin/env python3
"""fastq_presence.py -- whether a sample's final FASTQ files hold any reads.

Prints one word for all the files given with --reads (one, or both mates of a pair):

  empty     every file is a valid gzip stream with no records
  nonempty  every file starts with a well-formed FASTQ record
  mixed     some files have reads and some are empty (paired mates that disagree)
  unknown   any file could not be read, is not gzip (a 0-byte file included), or starts
            with a malformed or truncated record: never taken as proof of zero reads

Only the first record of each file is read, never the whole file. A valid empty gzip
stream has a header and trailer, so its size cannot tell whether it holds reads.
Concatenated gzip members are read in turn, so an empty member followed by records is
nonempty. Why a file is unknown goes to stderr.

Standard library only.
"""
import argparse
import gzip
import sys


def file_presence(path):
    try:
        # gzip.open reads a 0-byte file as a valid, empty stream, which would make it
        # "empty" and drop the sample's reads. Anything without the gzip magic bytes,
        # a 0-byte file included, is unknown.
        with open(path, "rb") as raw:
            if raw.read(2) != b"\\x1f\\x8b":
                print(f"{path}: not a gzip stream (no gzip header)", file=sys.stderr)
                return "unknown"
        with gzip.open(path, "rt", encoding="ascii", errors="replace", newline="") as fh:
            def line():
                text = fh.readline()
                if text == "":
                    return None
                return text[:-1] if text.endswith("\\n") else text

            header = line()
            if header is None:
                return "empty"
            sequence, plus, quality = line(), line(), line()
            if (header.startswith("@") and sequence is not None and plus is not None
                    and plus.startswith("+") and quality is not None
                    and len(sequence.rstrip("\\r")) == len(quality.rstrip("\\r"))):
                return "nonempty"
            print(f"{path}: first FASTQ record is malformed or truncated", file=sys.stderr)
            return "unknown"
    except Exception as e:  # unreadable, not gzip, corrupt stream
        print(f"{path}: could not establish FASTQ presence: {e}", file=sys.stderr)
        return "unknown"


def presence(paths):
    states = [file_presence(p) for p in paths]
    if not states or "unknown" in states:
        return "unknown"
    if all(s == "empty" for s in states):
        return "empty"
    if all(s == "nonempty" for s in states):
        return "nonempty"
    # At least one mate has reads: keep both files, but flag the mismatch.
    return "mixed"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Whether a sample's final FASTQ files hold any reads.")
    ap.add_argument("--reads", nargs="+", required=True,
                    help="the sample's final FASTQ.gz files: one, or both mates of a pair")
    print(presence(ap.parse_args().reads))
END_PYTHON
)
