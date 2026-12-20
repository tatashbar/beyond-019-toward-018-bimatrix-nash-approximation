#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d ./replay.XXXXXX)
trap 'rm -rf "$tmp"' EXIT
src=low30.lst
if [ "${1:-}" = --fit ]; then
  export TMPDIR=$PWD OPENBLAS_NUM_THREADS=1 R=.18630 SEED=low35.lst
  g++ -Ofast -march=native -shared -fPIC new.cpp -o "$tmp/l.so"
  g++ -Ofast -march=native -shared -fPIC discount.cpp -o "$tmp/d.so" -DHC=.38 -DCO=.32 -DLAM=.17 -DTOP=.00165 -DEPS=.005 -DON=.015
  src="$tmp/fitted"
  LIB="$tmp/l.so" SAV=26 P=.11045 python3 -B try.py $(seq 1 18) > "$src"
  LIB="$tmp/d.so" SAV=22 REF=.515 KC=.55 python3 -B try.py $(seq 19 39) >> "$src"
fi
python3 -B convert.py "$src" > "$tmp/proposal"
cmp low30 "$tmp/proposal"
echo 'PASS. The first 39 bands match exactly.'
