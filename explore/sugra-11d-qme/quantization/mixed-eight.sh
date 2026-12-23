#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 -Wall -Wextra mixed-normal.cpp -o "$tmp/rank"
python3 -IB mixed-closed.py --check
run() {
    local cutoff="$1" frame="$2"
    shift 2
    echo "T 13 frame $frame minimum pole $cutoff"
    "$tmp/rank" --from-pole "$cutoff" 13 1 "$frame" "$@" 1 > "$tmp/calls"
    python3 -IB mixed-closed.py < "$tmp/calls" > "$tmp/terms"
    "$tmp/rank" --from-pole "$cutoff" 13 1 "$frame" "$@" 1 176 8 -1 < "$tmp/terms"
}
run 4 0 -5 1 18
run 12 12 -14 -9 30
for degree in -8 -7 -6; do
    run 12 12 "$degree" "$degree" 30
done
