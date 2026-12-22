#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB check.py
"${CXX:-c++}" -std=c++17 -O3 ../lower21/cyclic.cpp -o "$tmp/cyclic"
"$tmp/cyclic" --external < pairs.txt
"$tmp/cyclic" --external < sixes.txt
