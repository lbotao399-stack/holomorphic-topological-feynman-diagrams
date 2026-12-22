#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB check.py
"${CXX:-c++}" -std=c++17 -O3 replay.cpp -o "$work/check"
"$work/check" < columns.txt
