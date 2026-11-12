"""Stream a (possibly gzipped) file to stdout. Used because zlib headers are
not available for C/C++ in the benchmark toolchain."""

import gzip
import sys


def main() -> int:
    path = sys.argv[1]
    out = sys.stdout.buffer
    with open(path, "rb") as raw:
        magic = raw.read(2)
        raw.seek(0)
        handle = gzip.GzipFile(fileobj=raw) if magic == b"\x1f\x8b" else raw
        while True:
            block = handle.read(1 << 22)
            if not block:
                break
            out.write(block)
    out.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
