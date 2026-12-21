#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for name in characters eight pfaffian signed columns audit integrated
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s PASS\n' "$name"
done
