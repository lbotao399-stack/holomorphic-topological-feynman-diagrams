#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -IB pairs.py > "$tmp/pairs"
for p in 1009 1013; do
    "${CXX:-c++}" -O3 -std=c++17 "-DPRIME=$p" check.cpp -o "$tmp/check"
    "$tmp/check" < "$tmp/pairs"
done
