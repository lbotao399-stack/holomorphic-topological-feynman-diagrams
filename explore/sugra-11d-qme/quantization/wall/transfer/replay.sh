#!/bin/sh
set -eu
cd "$(dirname "$0")"
tempdir=$(mktemp -d)
trap 'rm -rf "$tempdir"' EXIT
"${CXX:-c++}" -std=c++17 -O3 rank.cpp -o "$tempdir/rank"
python3 -IB check.py "$tempdir/rank"
