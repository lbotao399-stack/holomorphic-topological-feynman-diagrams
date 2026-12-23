#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
for prime in 1009 1013; do
    c++ -std=c++20 -Wall -Wextra -O3 -DTEST_PRIME="$prime" cusp.cpp -o "$tmp/rank"
    "$tmp/rank" > "$tmp/run"
    cmp "cusp$prime.log" "$tmp/run"
done
python3 -IB cusp.py | cmp - cusp.log
