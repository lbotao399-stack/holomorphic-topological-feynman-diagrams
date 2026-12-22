#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
clean() {
    for name in four status integer result test; do
        if [ -f "$work/$name" ]; then rm "$work/$name"; fi
    done
    rmdir "$work"
}
trap clean EXIT
python3 -IB relations.py 4 >"$work/four" 2>"$work/status"
cat "$work/status"
for prime in 1009 1013; do
    c++ -std=c++17 -O3 -DPRIME=$prime -DK=3 -DTYPE=1 -DTWO_PASSIVE_CURRENTS orbits.cpp -o "$work/test"
    "$work/test" "$work/integer" <"$work/four" >"$work/result"
    cat "$work/result"
    rank=$(awk '{print $16}' "$work/result")
    python3 -IB rational.py "$work/integer" "$rank"
done
