#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB verify19.py
"${CXX:-c++}" -std=c++17 -O3 rank.cpp -o "$tmp/rank"
"$tmp/rank" < columns.txt
