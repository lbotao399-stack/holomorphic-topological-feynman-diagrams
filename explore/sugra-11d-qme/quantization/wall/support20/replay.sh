#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB verify20.py
"${CXX:-c++}" -std=c++17 -O3 -I"${WALL_ROOT:-..}/support" rank.cpp -o "$tmp/rank"
"$tmp/rank" < columns.txt
