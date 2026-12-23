#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
for script in residual scales hessian hessian-transgression fifth sixth uniform filtered; do
    python3 -B "$script.py" > "$out/$script.log"
    cmp "$script.log" "$out/$script.log"
    printf '%s verified\n' "$script"
done
python3 -IB origin/puncture.py > "$out/puncture.log"
cmp origin/puncture.log "$out/puncture.log"
printf 'punctured comparison verified\n'
(cd triangular && sh replay.sh > "$out/triangular.log" && cmp verify.log "$out/triangular.log")
for part in pair both; do
    (cd "triangular/$part" && sh replay.sh > "$out/$part.log" && cmp verify.log "$out/$part.log")
done
printf 'triangular current including mixed pairs verified\n'
bash wall/replay.sh
cd transverse
clang++ -std=c++17 -O3 normal.cpp -o "$out/normal"
"$out/normal" > "$out/normal.log"
cmp normal.log "$out/normal.log"
python3 -B characters.py > "$out/characters.log"
cmp characters.log "$out/characters.log"
python3 -IB low.py > "$out/low.log"
cmp low.log "$out/low.log"
printf 'transverse tests, low polarizations and characters verified\n'
