#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -IB support.py
"${CXX:-c++}" -std=c++17 -O3 support.cpp -o "$out/test"
"$out/test" < support.txt
