#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB check.py
"${PYTHON:-python3}" -IB tetra.py
"${CXX:-c++}" -std=c++17 -O3 first.cpp -o "$tmp/first"
"$tmp/first" <columns.txt
