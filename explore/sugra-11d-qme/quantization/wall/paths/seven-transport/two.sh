#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB triples.py > "$work/relations"
for p in 1009 1013; do
  "${CXX:-c++}" -std=c++17 -O3 -DPRIME="$p" two.cpp -o "$work/check"
  "$work/check" < "$work/relations"
done
