#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d ./checks.XXXXXXXX)
export TMPDIR="$PWD/$work"
trap 'rm -rf "$work"' EXIT
python3 -c "import sympy, mpmath; print('SymPy',sympy.__version__,'mpmath',mpmath.__version__)"
python3 google/kite_certificate.py > "$work/kite"
diff -u google/log.txt "$work/kite"
tail -1 "$work/kite"
python3 wu/upstream_verify.py > "$work/upstream"
diff -u wu/upstream.log "$work/upstream"
tail -1 "$work/upstream"
python3 wu/certify.py --original > "$work/orig"
diff -u wu/original_log.txt "$work/orig"
tail -1 "$work/orig"
python3 wu/certify.py > "$work/other"
diff -u wu/log.txt "$work/other"
tail -1 "$work/other"
python3 gondauri/tail.py > "$work/tail"
diff -u gondauri/tail.log "$work/tail"
tail -1 "$work/tail"
python3 gondauri/kadlec.py > "$work/kad"
diff -u gondauri/kadlec.log "$work/kad"
tail -1 "$work/kad"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all gondauri/enclose.cpp -o "$work/enclose"
"$work/enclose" < gondauri/constants.txt > "$work/cover" 2>&1
diff -u gondauri/independent.log "$work/cover"
tail -1 "$work/cover"
echo 'PASS. Archived public benchmark checks.'
