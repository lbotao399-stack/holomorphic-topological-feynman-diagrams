#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
root=${WALL_ROOT:-..}
"${PYTHON:-python3}" -IB check.py
"${CXX:-c++}" -std=c++17 -O3 -I"$root" "$root/two18/grid.cpp" -o "$tmp/pair"
"$tmp/pair" < short.txt
"${CXX:-c++}" -std=c++17 -O3 replay.cpp -o "$tmp/blocks"
"$tmp/blocks" < columns.txt
