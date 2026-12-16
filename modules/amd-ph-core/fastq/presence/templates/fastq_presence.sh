# FASTQ_PRESENCE: sets PRESENCE to empty, nonempty, mixed or unknown for the files
# in ${reads}, from the first FASTQ record of each. Why a file is unknown goes to
# stderr. A Bash template so that PRESENCE and the version can be env and eval outputs.

PRESENCE=\$(python3 - ${reads} <<'END_PYTHON'
import gzip
import io
import sys
import zlib
from itertools import islice

GZIP_MAGIC = bytes([0x1F, 0x8B])
# Decompressed past the first record, so damage near the start of the stream (such
# as a bad CRC in a small file) makes the file unknown rather than nonempty.
READ_AHEAD = 1 << 16


def unknown(path, why):
    print(f"{path}: {why}", file=sys.stderr)
    return "unknown"


def file_presence(path):
    """empty, nonempty or unknown for one gzipped FASTQ."""
    try:
        with open(path, "rb") as raw:
            # gzip reads a 0-byte file as an empty stream, so the magic bytes come first.
            if raw.read(2) != GZIP_MAGIC:
                return unknown(path, "not a gzip stream (no gzip header)")
            raw.seek(0)
            # newline=None: lines end at CRLF, CR or LF. latin-1 keeps one character
            # per byte, so lengths are byte lengths and no byte fails to decode.
            text = io.TextIOWrapper(gzip.GzipFile(fileobj=raw), encoding="latin-1", newline=None)
            record = [line.rstrip("\\n") for line in islice(text, 4)]
            text.read(READ_AHEAD)
    except (OSError, EOFError, zlib.error) as err:
        return unknown(path, f"could not establish FASTQ presence: {err}")
    if not record:
        return "empty"
    header, sequence, separator, quality = (record + [""] * 4)[:4]
    if len(record) == 4 and header.startswith("@") and separator.startswith("+") and len(sequence) == len(quality):
        return "nonempty"
    return unknown(path, "first FASTQ record is malformed or truncated")


states = {file_presence(path) for path in sys.argv[1:]}
if not states or "unknown" in states:
    print("unknown")
elif states == {"empty"}:
    print("empty")
elif states == {"nonempty"}:
    print("nonempty")
else:
    print("mixed")
END_PYTHON
)
