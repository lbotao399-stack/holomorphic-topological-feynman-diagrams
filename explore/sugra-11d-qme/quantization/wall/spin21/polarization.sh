#!/bin/sh
set -eu
cd "$(dirname "$0")"
wall=${WALL_ROOT:-..}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -std=c++17 -O2 entries.cpp -o "$tmp/entries"
"$tmp/entries" "$wall/cartan18/high.txt" "$wall/cartan18/fourteen.txt" > "$tmp/output"
"${PYTHON:-python3}" -IB polarization.py "$wall/cartan18" < "$tmp/output"
