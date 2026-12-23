#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -f "$tmp/rank"; rmdir "$tmp"' EXIT
c++ -O3 -std=c++20 -Wall -Wextra mixed-regular.cpp -o "$tmp/rank"
echo 'T n source middle target linear-in linear-out remaining extra-in extra-out final'
for T in 3 5 7 9; do
    for n in 2 6; do
        floor=0
        if [[ $T == 9 && $n == 6 ]]; then floor=7; fi
        python3 -IB mixed-regular.py "$T" "$n" "$floor" | "$tmp/rank"
    done
done
python3 -IB mixed-regular.py 9 10 | "$tmp/rank"
