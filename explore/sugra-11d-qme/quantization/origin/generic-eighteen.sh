#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$(uname -s)" in
    Darwin) libs=(-framework Accelerate) ;;
    *) libs=(-lblas) ;;
esac
python3 -IB generic-eighteen.py
"${CXX:-c++}" -std=c++20 -O3 -ffp-contract=off generic-eighteen.cpp "${libs[@]}" -o "$temp/vertical"
"$temp/vertical"
