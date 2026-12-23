#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for test in free-sections passive fifth active-current multi-five source-types source-colours six-residue next-projection next-projection-review; do
    python3 -IB "$test.py" | cmp - "$test.log"
    printf '%s verified\n' "$test"
done
