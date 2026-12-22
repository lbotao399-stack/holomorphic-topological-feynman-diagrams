#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB counts.py
"${PYTHON:-python3}" -IB first.py
"${CXX:-c++}" -std=c++17 -O3 spin.cpp -o "$tmp/spin"
"$tmp/spin" < spin.txt
"${CXX:-c++}" -std=c++17 -O3 -I"${WALL_ROOT:-..}/support" \
  "${WALL_ROOT:-..}/support20/rank.cpp" -o "$tmp/rank"
"$tmp/rank" < e41.txt
