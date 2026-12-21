#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for name in characters eight pfaffian signed columns audit integrated three review/chars review/minors review/gl5 review/maps mixed fourth current4 review/transposed review/variation
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
"${CXX:-c++}" -std=c++17 -O3 ward4.cpp -o "$scratch/ward4"
"$scratch/ward4" | cmp - ward4.log
printf 'ward4 PASS\n'
