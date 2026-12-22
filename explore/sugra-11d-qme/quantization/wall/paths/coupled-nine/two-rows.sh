#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'if [ -f "$work/test" ]; then rm "$work/test"; fi; rmdir "$work"' EXIT
for prime in 1009 1013; do
    echo "prime $prime"
    for k in 2 3; do
        c++ -std=c++17 -O3 -DPRIME=$prime -DNFIELD=$k dual.cpp -o "$work/test"
        for p in 3 4; do "$work/test" 3 "$p"; done
        for p in 1 2 3; do "$work/test" 4 "$p"; done
        if [ "$k" = 3 ]; then
            for p in 0 1 2; do "$work/test" 5 "$p"; done
            for p in 0 1; do "$work/test" 6 "$p"; done
        fi
    done
    c++ -std=c++17 -O3 -DPRIME=$prime active.cpp -o "$work/test"
    "$work/test"
done
