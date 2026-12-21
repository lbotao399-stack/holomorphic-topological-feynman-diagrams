#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for name in colour first unrestricted primitive independent insertion index waves
do
    log="$name.log"
    if [[ "$name" = colour ]]; then log=colour-counts.log; fi
    python3 -IB "$name.py" | cmp - "$log"
    printf 'octic/%s PASS\n' "$name"
done
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cxx="${CXX:-c++}"
"$cxx" -std=c++17 -O3 colour.cpp -o "$scratch/colour"
"$scratch/colour" | cmp - colour.log
printf 'octic/colour.cpp PASS\n'
