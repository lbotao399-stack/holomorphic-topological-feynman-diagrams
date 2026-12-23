#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 -Wall -Wextra mixed-normal.cpp -o "$tmp/rank"
run() {
    local n="$1" h="$2" p="$3" lo="$4" hi="$5" mode="${6:-linear}"
    echo "run $n $h $p $lo $hi $mode"
    set -- "--$mode-pole" "$p" 13 "$((n-1))" "$h" "$((lo-p))" "$((hi-p))" "$p" 2
    "$tmp/rank" "$@" > "$tmp/calls"
    python3 -IB mixed-normal.py < "$tmp/calls" > "$tmp/terms"
    "$tmp/rank" "$@" 128 8 < "$tmp/terms"
}
{
    for pair in '9 9' '10 12'; do
        read -r n h <<< "$pair"
        run "$n" "$h" 1 9 12 leading
        for l in 8 7 6 5 4; do
            run "$n" "$h" 1 "$l" "$l"
        done
        run "$n" "$h" 1 1 3
    done
    run 9 5 1 1 6
    run 9 5 1 7 12
    run 10 0 1 1 12
    run 11 7 1 1 12
    for pair in '9 9 14' '10 12 13' '9 5 10' '11 7 3'; do
        read -r n h end <<< "$pair"
        for ((p=2; p<=end; ++p)); do
            run "$n" "$h" "$p" 1 12
        done
    done
} | tee "$tmp/bounds"
python3 -IB mixed-tail.py "$tmp/bounds"
