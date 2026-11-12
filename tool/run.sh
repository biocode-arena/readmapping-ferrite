#!/bin/sh
# Ferrite: mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
set -e
here=$(cd "$(dirname "$0")" && pwd)
if [ ! -x "$here/ferrite" ]; then
  sh "$here/build.sh" >&2
fi
# the reader uses a Python helper to inflate gzip (no zlib headers for C/C++)
if [ -z "$FERRITE_PYTHON" ]; then
  for p in python3 python3.12 python3.11 python; do
    if command -v "$p" >/dev/null 2>&1; then FERRITE_PYTHON=$p; break; fi
  done
fi
export FERRITE_PYTHON
exec "$here/ferrite" "$1" "$2" "$3" "${4:-1}" "$here/src"
