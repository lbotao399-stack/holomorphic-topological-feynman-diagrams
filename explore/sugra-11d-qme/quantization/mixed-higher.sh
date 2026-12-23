#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 -Wall -Wextra mixed-normal.cpp -o "$tmp/rank"
python3 -IB mixed-closed.py --check
run() {
    local T="$1" width="$2"
    shift 2
    echo "T $T frame 0 minimum pole 5"
    "$tmp/rank" --from-pole 5 "$T" 1 0 "$@" 1 > "$tmp/calls"
    python3 -IB mixed-closed.py < "$tmp/calls" > "$tmp/terms"
    "$tmp/rank" --from-pole 5 "$T" 1 0 "$@" 1 "$width" 8 -1 < "$tmp/terms"
}
run 15 176 -6 -1 21
for degree in 0 1; do
    run 15 176 "$degree" "$degree" 21
done
run 17 208 -7 -2 24
for degree in -1 0 1; do
    run 17 176 "$degree" "$degree" 24
done
