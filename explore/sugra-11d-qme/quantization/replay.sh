#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
for script in residual scales hessian; do
    python3 -B "$script.py" > "$out/$script.log"
    cmp "$script.log" "$out/$script.log"
    printf '%s verified\n' "$script"
done
(cd triangular && sh replay.sh > "$out/triangular.log" && cmp verify.log "$out/triangular.log")
printf 'triangular current verified\n'
cd transverse
clang++ -std=c++17 -O3 normal.cpp -o "$out/normal"
"$out/normal" > "$out/normal.log"
cmp normal.log "$out/normal.log"
python3 -B characters.py > "$out/characters.log"
cmp characters.log "$out/characters.log"
printf 'transverse tests and characters verified\n'
