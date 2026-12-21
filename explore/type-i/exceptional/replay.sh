#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for name in characters eight pfaffian signed columns audit integrated three review/chars review/minors review/gl5 review/maps mixed fourth current4 review/transposed review/variation pair104 fifth current5 review/degree5/counts review/degree5/check measure review/degree5/all_waves descent review/degree5/sign review/degree5/ten higher/check higher/equivariant higher/trace higher/series
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
python3 -IB review/degree5/pieri.py fifth.txt | cmp - review/degree5/pieri.log
printf 'review/degree5/pieri PASS\n'
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
"${CXX:-c++}" -std=c++17 -O3 ward4.cpp -o "$scratch/ward4"
"$scratch/ward4" | cmp - ward4.log
printf 'ward4 PASS\n'
./octic/replay.sh
