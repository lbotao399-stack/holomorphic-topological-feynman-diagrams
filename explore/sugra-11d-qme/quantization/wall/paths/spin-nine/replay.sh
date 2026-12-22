#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IB first.py | cmp - first.log
python3 -IB high.py | cmp - high.log
python3 -IB contact.py | cmp - contact.log
if [[ ${1:-} == --current ]]; then
    work=$(mktemp -d)
    trap 'rm -rf "$work"' EXIT
    for p in 1009 1013; do
        "${CXX:-c++}" -O3 -std=c++17 -DPRIME="$p" -DTYPE=6 ../eleven-cycle/check.cpp -o "$work/test"
        "$work/test"
    done | cmp - current.log
fi
