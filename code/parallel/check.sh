#!/bin/sh
set -eu
cd "$(dirname "$0")"
set -- bands.txt .1889 .25845 .017 .073 .875 .77999 .00001
python3 -B check_table.py
python3 -B shift_check.py
python3 -B regrets.py
python3 -B delay.py
python3 -B obstruction.py
python3 -B certify_adaptive.py "$@"
python3 -B -O independent_adaptive.py "$@"
python3 -B audit_new.py bands.txt .1889 .25845 .875
