#!/usr/bin/env bash
# Run in this directory. The only Python dependency is NumPy.
set -euo pipefail
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
tempdir="$(mktemp -d)"
trap 'rm -rf "$tempdir"' EXIT
g++ -std=c++17 -O3 -Wall -Wextra spin.cpp -o "$tempdir/spin"
for count in 1 2 3 4
do
    "$tempdir/spin" "$count" 8192 > "$tempdir/rows"
    python3 -IB rank.py < "$tempdir/rows"
done
