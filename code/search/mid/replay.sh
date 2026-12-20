#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d ./new.XXXXXX)
trap 'rm -rf "$tmp"' EXIT
first=c30
last=dd30
if [ "${1:-}" = --fit ];then
 first="$tmp/c30"
 last="$tmp/dd30"
 export TMPDIR=$PWD
 g++ -O3 -march=native -fPIC -shared price.cpp -o "$tmp/px.so"
 export OPENBLAS_NUM_THREADS=1 COMMON=1 PRICE="$tmp/px.so"
 python3 -B fit.py .18630 1 2 11 10 >"$first"
 python3 -B build.py .18630 "$first" >"$tmp/seed"
 export TERMS='.045 .66 .201 .00361 .73 .356 .009 .023' SEED="$tmp/seed"
 python3 -B fit.py .18630 11 10 >"$last"
fi
python3 -B build.py .18630 "$first" "$last" >"$tmp/test"
cmp rows30 "$tmp/test"
echo 'MATCH. Reconstructed 11 rows for .18630.'
