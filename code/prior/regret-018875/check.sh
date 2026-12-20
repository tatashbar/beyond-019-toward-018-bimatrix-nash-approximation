#!/bin/sh
set -eu
cd "$(dirname "$0")"
set -- bands.txt .18875 .261 .001 .03 .069 .85 .44999 .82999 .00001 .117 .041 .45 .68 .026
python3 -B data_check.py
python3 -B regrets.py
python3 -B delay.py
python3 -B startup.py
python3 -B certify.py "$@"
python3 -B -O independent_sec.py "$@"
