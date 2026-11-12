#!/bin/sh
# usage: run.sh <in.fasta> <out.afa> <threads>
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/msa" ]; then
  "$DIR/build.sh"
fi
exec "$DIR/msa" "$1" "$2" "${3:-8}"
