#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB check.py
for name in corners actor
do
    "${CXX:-c++}" -std=c++17 -O3 "$name.cpp" -o "$tmp/$name"
    "$tmp/$name" < "$name.txt"
done
