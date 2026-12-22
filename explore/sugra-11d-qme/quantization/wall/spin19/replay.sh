#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${PYTHON:-python3}" -IB check.py
"${CXX:-c++}" -std=c++17 -O3 replay.cpp -o "$tmp/spin"
"$tmp/spin" < columns.txt
