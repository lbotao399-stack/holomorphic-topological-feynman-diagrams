#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/test" "$work/in" "$work/status"; rmdir "$work"' EXIT
python3 -IB triple.py
python3 -IB ../pure-nine/relations.py 3 2 > "$work/in" 2>"$work/status"
cat "$work/status"
for prime in 1009 1013; do
    c++ -std=c++17 -O3 -DPRIME=$prime double.cpp -o "$work/test"
    for d in 2 3 4; do
        p=0
        while [ "$((p+d))" -le 12 ]; do
            "$work/test" "$d" "$p" <"$work/in"
            p=$((p+1))
        done
    done
done
