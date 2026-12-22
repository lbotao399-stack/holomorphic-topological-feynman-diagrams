#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
wall=${WALL_ROOT:-..}
"${PYTHON:-python3}" -IB dimension.py
"${PYTHON:-python3}" -IB bounds.py
"${PYTHON:-python3}" -IB first.py
"${CXX:-c++}" -std=c++17 -O3 spin.cpp -o "$tmp/spin"
"$tmp/spin" < spin.txt
"${CXX:-c++}" -std=c++17 -O3 -I.. -I"$wall" cyclic.cpp -o "$tmp/cyclic"
"$tmp/cyclic" < columns.txt
"${CXX:-c++}" -std=c++17 -O3 -I"$wall/support" \
  "$wall/support20/rank.cpp" -o "$tmp/direct"
"$tmp/direct" < direct.txt
