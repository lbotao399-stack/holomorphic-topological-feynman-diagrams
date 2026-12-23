#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
c++ -O3 -std=c++20 -Wall -Wextra mixed-regular.cpp -o "$tmp/rank"
for h in 5 9; do
    for ((p=h+2; p>=1; --p)); do
        echo "$h $p"
        python3 -IB mixed-exterior.py 11 8 "$p" "$h" > "$tmp/input"
        "$tmp/rank" < "$tmp/input"
    done
done
