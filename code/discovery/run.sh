#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
g++ -O3 -shared -fPIC temp.cpp -o temp.so
python3 -B early/joint.py I .18825 .2617 .835 .032 .069 .065 .023 .013
python3 -B joint.py U.18825.2617 .18825 .2617 .835 .032 .069 .065 .023 .013
python3 -B polish.py W .18825 .2617 .835 .032 .069 .065 .023 .013
cmp final.txt ../proof/bands.txt
cmp testI.txt ../proof/failed_018825.txt
python3 -B joint.py Z .1882 .2617 .835 .032 .069 .065 .023 .013
cmp testZ.txt ../proof/failed_01882.txt
