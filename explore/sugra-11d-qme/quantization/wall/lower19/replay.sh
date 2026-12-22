#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB check.py
"${CXX:-c++}" -std=c++17 -O3 cyclic.cpp -o "$tmp/cyclic"
"$tmp/cyclic" < pairs.txt
"$tmp/cyclic" < sixes.txt
"${CXX:-c++}" -std=c++17 -O3 three.cpp -o "$tmp/three"
"$tmp/three" < three.txt
