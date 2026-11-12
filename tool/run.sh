#!/bin/bash
# usage: run.sh <manifest.tsv> <out.fa> <threads>
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/bin/asm" ]; then
  "$DIR/build.sh"
fi
exec "$DIR/bin/asm" "$1" "$2" "$3"
