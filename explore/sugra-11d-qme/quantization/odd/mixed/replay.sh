#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dir="$(mktemp -d)"
trap 'rm -rf "$dir"' EXIT
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
blas=(-lblas)
if [[ "$(uname)" == Darwin ]]; then blas=(-framework Accelerate); fi
"${CXX:-c++}" -O3 -std=c++20 -Wall -Wextra solve.cpp "${blas[@]}" -o "$dir/solve"
python3 -IB letters.py 0 > "$dir/diagonal"
for k in 8 12; do "$dir/solve" "$k" < "$dir/diagonal"; done
python3 -IB letters.py 5 > "$dir/full"
"$dir/solve" 4 < "$dir/full"
