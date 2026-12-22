#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
root=${WALL_ROOT:-..}
"${PYTHON:-python3}" -IB check.py
"${PYTHON:-python3}" -IB coeff.py
"${CXX:-c++}" -std=c++17 -O3 "$root/cyclic19/cyclic.cpp" -o "$tmp/diag"
"$tmp/diag" < diag.txt
"${CXX:-c++}" -std=c++17 -O3 spin.cpp -o "$tmp/spin"
"$tmp/spin" < spin.txt
