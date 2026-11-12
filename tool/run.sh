#!/bin/sh
# usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
DIR="$(cd "$(dirname "$0")" && pwd)"
BIN="$DIR/bin/tamarin"
if [ ! -x "$BIN" ]; then
    sh "$DIR/build.sh" || exit 1
fi
THREADS="${4:-8}"
"$BIN" "$1" "$2" "$3" "$THREADS" && exit 0
# Safety net: should the fast path ever fail, retry once with the plain DP-only aligner.
echo "tamarin: first attempt failed, retrying with --nosplit" >&2
exec "$BIN" "$1" "$2" "$3" "$THREADS" --nosplit
