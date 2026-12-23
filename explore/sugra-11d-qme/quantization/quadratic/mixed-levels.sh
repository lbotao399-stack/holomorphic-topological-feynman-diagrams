#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dir="$(mktemp -d)"
trap 'rm -rf "$dir"' EXIT
flags=()
case "$(uname)" in
    Darwin) flags=(-framework Accelerate);;
    *) if [ -n "${CBLAS_LIBS:-}" ]; then flags=(-DMIXED_PANEL_CBLAS $CBLAS_LIBS); fi;;
esac
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra regular/seventh.cpp "${flags[@]}" -o "$dir/seventh"
for T in 7 9; do
    for n in 4 8 12; do
        for ((m=0; 4*m<=2*T-2+n; m++)); do
            h=$((3-4*m))
            echo "T=$T n=$n m=$m h=$h"
            "$dir/seventh" "$T" "$n" "$h" -20 20 > "$dir/raw"
            awk '/^dims /{d=$3} /^(diagonal|nested|extra) /{x+=$2;y+=$3} END {if(d=="" || x+y!=d)exit 1;print d, x+0, y+0}' "$dir/raw" || { cat "$dir/raw" >&2; exit 1; }
        done
    done
done
