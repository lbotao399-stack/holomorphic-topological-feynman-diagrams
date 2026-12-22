#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${PYTHON:-python3}" -IB check.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${CXX:-c++}" -std=c++17 -O3 check.cpp -o "$tmp/check"
"$tmp/check" < columns.txt
