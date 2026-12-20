#!/bin/sh
cd "$(dirname "$0")"
set -eu
tmp=$(mktemp -d ./check.XXXXXX)
trap 'rm -rf "$tmp"' EXIT
export R=.18630 GAM=.2617 BOOST=1 OPENBLAS_NUM_THREADS=1
if [ "${1:-}" = --fit ]; then
 cp *.py go speed.cpp points "$tmp/"
 (
 cd "$tmp"
 g++ -Ofast -march=native -shared -fPIC speed.cpp -o up.so
 python3 -B lp.py t .18630 .2617 .789 .02 .075 .065 .023 .013 > lplog
 A0=1 PMIN=.09970 PMAX=.10000 STEPS=7 ITERS=17 SLACK=.000023 sh go 47,46 > front30 
 AS=1 ALOW=.015 AHIGH=.0224 PMIN=.09970 PMAX=.09976 STEPS=6 ITERS=16 SLACK=.00002 sh go 47 > front31
 AS=1 ALOW=.093 AHIGH=.1119 CONST=.09938 STEPS=6 ITERS=16 SLACK=.00002 sh go 66,67,65,64 > back31
 AS=1 ALOW=.110163 AHIGH=.1156 CONST=.09938 FRAC=.5 SHIFT2=-.5 STEPS=7 ITERS=16 SLACK=.000022 sh go 67 > left67
 AS=1 ALOW=.1156 AHIGH=.121235 CONST=.09938 FRAC=.5 SHIFT2=.5 STEPS=7 ITERS=16 SLACK=.000022 sh go 67 > right67
 python3 -B make30.py > range30 
 )
else
 python3 -B make30.py >"$tmp/range30"
fi
cmp "$tmp/range30" range30
echo "MATCH. 23 high-label records."
