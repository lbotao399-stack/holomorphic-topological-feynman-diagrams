#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
clean() {
    for name in 2.in 3.in status integer result test; do
        if [ -f "$work/$name" ]; then rm "$work/$name"; fi
    done
    rmdir "$work"
}
trap clean EXIT
python3 -IB exchange.py
for k in 2 3; do
    python3 -IB relations.py $((k+1)) >"$work/$k.in" 2>"$work/status"
    cat "$work/status"
done
for prime in 1009 1013; do
    for k in 2 3; do
        for type in 0 1 2; do
            c++ -std=c++17 -O3 -DPRIME=$prime -DK=$k -DTYPE=$type orbits.cpp -o "$work/test"
            "$work/test" "$work/integer" <"$work/$k.in" >"$work/result"
            cat "$work/result"
            rank=$(awk '{print $16}' "$work/result")
            python3 -IB rational.py "$work/integer" "$rank"
        done
    done
    c++ -std=c++17 -O3 -DPRIME=$prime graded.cpp -o "$work/test"
    for d in 5 6 7 8; do
        p=0
        while [ "$((p+d))" -le 11 ]; do
            "$work/test" "$d" "$p"
            p=$((p+1))
        done
    done
done
