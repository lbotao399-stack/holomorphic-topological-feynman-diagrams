#!/bin/bash
set -eu
cd "$(dirname "$0")"
python3 -IB check.py
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
c++ -std=c++17 -O3 check.cpp -o "$work/check"
"$work/check" < columns.txt
