#!/bin/bash
# Every check of named classes: check_names.sh FOLDER TABLE.csv ZENODO_6987227 EXT_OVER_C STEM
# FOLDER is what algnov wrote for TABLE.csv; the others are as in check.sh.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
run() { local name=$1; shift; echo "== $name"; python3 "$here/$name.py" "$@"; }
run check_named "$1" "$2"
run check_ext_products "$1" "$4" "$5"
run check_products "$1" "$3"
run check_machine_names "$1" "$3/algNovikov-machine.csv"
run match_names "$1" "$3" "$1/published-names.csv"
