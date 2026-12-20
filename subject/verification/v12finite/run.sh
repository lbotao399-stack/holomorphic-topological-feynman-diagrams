#!/bin/sh
# Serial regeneration. Each bidegree gets a fresh process.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d "./check.XXXXXXXX")
cleanup() {
    for f in sweep witness ranks.txt checks.log; do
        if [ -f "$tmp/$f" ]; then rm "$tmp/$f"; fi
    done
    rmdir "$tmp"
}
trap cleanup EXIT
trap 'exit 1' INT TERM HUP
build() {
    if [ -n "$GMP_PREFIX" ]; then
        set -- "$@" "-I$GMP_PREFIX/include" "-L$GMP_PREFIX/lib"
    fi
    "$CXX" -std=c++20 -Wall -Wextra -pedantic -O3 "$@" -lgmpxx -lgmp
}
: "${CXX:=c++}" "${GMP_PREFIX:=}" "${PYTHON:=python3}"
if [ -z "$GMP_PREFIX" ] && command -v brew >/dev/null 2>&1; then
    GMP_PREFIX=$(brew --prefix gmp)
fi
build finite.cpp -o "$tmp/sweep"
for N in 2 3; do
    if [ "$N" = 2 ]; then w=14; else w=8; fi
    while [ "$w" -ge 0 ]; do
        x=$((w/2))
        while [ "$x" -ge 0 ]; do
            "$tmp/sweep" "$N" "$x" "$((w-x))"
            x=$((x-1))
        done
        w=$((w-1))
    done
done > "$tmp/ranks.txt"
cmp ranks.txt "$tmp/ranks.txt"
build witness.cpp -o "$tmp/witness"
"$PYTHON" -B review.py > "$tmp/checks.log"
"$tmp/witness" >> "$tmp/checks.log"
cmp checks.log "$tmp/checks.log"
cat "$tmp/checks.log"
