#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
wall=${WALL_ROOT:-..}
"${PYTHON:-python3}" -IB check.py
"${PYTHON:-python3}" -IB exact14.py
"${CXX:-c++}" -std=c++17 -O3 prior.cpp -o "$tmp/prior"
"$tmp/prior" < prior.txt
"${CXX:-c++}" -std=c++17 -O3 replay.cpp -o "$tmp/replay"
"$tmp/replay" "$wall/cartan18/high.txt" "$wall/cartan18/fourteen.txt" < columns.txt
