#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build() {
    local source="$1" target="$2"
    set -- -std=c++20 -O3 -Wall -Wextra -DMIXED_PANEL "$source" -o "$target"
    if [[ "$(uname -s)" == Darwin ]]; then
        set -- "$@" -framework Accelerate
    elif command -v pkg-config >/dev/null && pkg-config --exists openblas; then
        set -- "$@" -DMIXED_PANEL_CBLAS $(pkg-config --cflags --libs openblas)
    fi
    c++ "$@"
}
build mixed-panel.cpp "$tmp/check"
"$tmp/check"
build mixed-normal.cpp "$tmp/rank"
run() {
    local p="$1" lo="$2" hi="$3" mode="$4" side="$5"
    echo "run $p $lo $hi $mode $side"
    set -- "--$mode-pole" "$p" 13 5 0 "$((lo-p))" "$((hi-p))" "$p" 3
    "$tmp/rank" "$@" > "$tmp/calls"
    python3 -IB mixed-normal.py < "$tmp/calls" > "$tmp/terms"
    "$tmp/rank" "$@" 192 8 "$side" < "$tmp/terms"
}
{
    run 1 6 12 leading 1
    run 1 8 8 linear -1
    run 1 9 13 leading -1
    run 1 1 5 linear 0
    for p in 2 3; do
        run "$p" 1 4 linear 0
        run "$p" 5 "$((p+7))" leading 0
        run "$p" "$((p+8))" 12 linear 0
    done
    for ((p=4; p<=14; ++p)); do
        run "$p" 1 12 linear 0
    done
} | tee "$tmp/bounds"
python3 -IB mixed-zero.py "$tmp/bounds"
