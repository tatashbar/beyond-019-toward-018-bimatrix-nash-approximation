#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh prelim
sh runfast
