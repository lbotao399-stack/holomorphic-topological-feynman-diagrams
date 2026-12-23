#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 -Wall -Wextra mixed-normal.cpp -o "$tmp/rank"
run() {
    local width="$1" side="$2"
    shift 2
    "$tmp/rank" 9 5 8 "$@" 3 > "$tmp/calls"
    python3 -IB mixed-normal.py < "$tmp/calls" > "$tmp/terms"
    "$tmp/rank" 9 5 8 "$@" 3 "$width" 8 "$side" < "$tmp/terms"
}
{
    for degree in -6 -5 -4 -3 -2 -1; do
        run 160 0 "$degree" "$degree" 19
    done
    for degree in 0 1 2 3; do
        run 192 -1 "$degree" "$degree" 12
    done
    run 128 -1 4 9 15
    run 224 1 -1 5 15
} | tee "$tmp/bounds"
python3 -IB mixed-six.py "$tmp/bounds"
