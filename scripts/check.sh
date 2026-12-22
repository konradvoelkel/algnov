#!/bin/bash
# Every comparison of a table with published data: check.sh OUT.csv ZENODO_6987227 EXT_OVER_C STEM MAX_S R
# ZENODO_6987227 is the unpacked data set of Isaksen, Wang and Xu, EXT_OVER_C the atlas's motivic-c-large.csv.gz.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
run() { local name=$1; shift; echo "== $name"; python3 -I "$here/$name.py" "$@"; }
run check_ext "$1" "$3" "$4" "$5"
run check_curated "$1" "$2" "$4" "$5"
run check_pages "$1" "$2" "$(($4 < 110 ? $4 : 110))" "$5"
run check_h1 "$1" "$4" "$5"
run check_line1 "$1" "$4"
run check_long "$1" "$6"
