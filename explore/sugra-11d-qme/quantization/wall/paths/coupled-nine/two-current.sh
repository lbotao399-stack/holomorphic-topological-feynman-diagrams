#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/test" "$work/in" "$work/status"; rmdir "$work"' EXIT
python3 -IB shapes.py
python3 -IB vertical.py
python3 -IB ../pure-nine/relations.py 4 2 > "$work/in" 2>"$work/status"
cat "$work/status"
for prime in 1009 1013; do
    c++ -std=c++17 -O3 -DPRIME=$prime -DTWO_VERTICAL ../eight-transport/extend.cpp -o "$work/test"
    "$work/test"
    c++ -std=c++17 -O3 -DPRIME=$prime -DK=3 double.cpp -o "$work/test"
    for d in 2 3 4 5 6; do
        p=0
        while [ "$((p+d))" -le 12 ]; do
            if [ "$((2*d+p))" -ge 6 ]; then
                "$work/test" "$d" "$p" <"$work/in"
            fi
            p=$((p+1))
        done
    done
done
