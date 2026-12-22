#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB bounds.py
"${PYTHON:-python3}" -IB init.py
for prog in diag spin three grid; do
    "${CXX:-c++}" -std=c++17 -O3 -I"${WALL_ROOT:-..}" "$prog.cpp" -o "$tmp/$prog"
    "$tmp/$prog" < "$prog.txt"
done
