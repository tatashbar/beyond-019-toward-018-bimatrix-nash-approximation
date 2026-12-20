#!/bin/sh
set -eu
cd "$(dirname "$0")"
set -- bands.txt .18825 .2617 .001 .032 .069 .835 .44999 .82999 .00001 .065 .023 .45 .68 .013
python3 -B data_check.py
python3 -B regrets.py
python3 -B delay.py
python3 -B startup.py
python3 -B optimal.py
python3 -B shift_tests.py
python3 -B extra_checks.py
python3 -B obstruction.py
python3 -B certify.py "$@"
python3 -B -O independent_sec.py "$@"
python3 -B audit_scalar.py "$@"
