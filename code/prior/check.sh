#!/bin/sh
set -eu
cd "$(dirname "$0")"
test "$(sha256sum regret-018875-replication.zip|cut -d ' ' -f1)" = 68a4e9f18cea8dfc890527aa4780f9fb2caf50ee90533326f2cc2dcada2e943d
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -m zipfile -e regret-018875-replication.zip "$tmp"
orig="$tmp/regret-018875"
(cd "$orig" && sha256sum -c SHA256SUMS && sh check.sh > "$tmp/orig.log")
cmp "$tmp/orig.log" replayed.log
python3 -B audit_scalar.py "$orig/bands.txt" .18875 .261 .001 .03 .069 .85 .44999 .82999 .00001 .117 .041 .45 .68 .026 >"$tmp/third.log"
cmp "$tmp/third.log" audit_scalar.log
echo PASS
