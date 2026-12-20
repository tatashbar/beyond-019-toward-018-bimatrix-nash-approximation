#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d ./trial.XXXXXX)
trap 'rm -rf "$tmp"' EXIT
for d in low mid high; do sh "$d/replay.sh"; done
(cd detail && python3 -B assemble.py) > "$tmp/detail"
cmp detail/records "$tmp/detail"
python3 -B assemble.py ab33:33,34,37 ab38:38,40,41 ab43:44,75,76,77 up30:36,42,45,74,79 f30:35,39 > "$tmp/data"
cmp ../proof/bands.txt "$tmp/data"
echo 'MATCH. All 128 proposals regenerated.'
