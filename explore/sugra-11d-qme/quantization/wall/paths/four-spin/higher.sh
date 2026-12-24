#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for test in free-sections passive fifth active-current multi-five source-types source-colours six-residue lattice-sign mixed-mark six-free ten-pure ten-spin nine-spin last-level seven-check next-projection next-projection-review; do
    python3 -IB "$test.py" | cmp - "$test.log"
    printf '%s verified\n' "$test"
done
if [[ ${1:-} == --full ]]; then
    for prime in 1009 1013; do
        python3 -IB seven-low.py "$prime" | cmp - seven-low.log
        printf 'seven-low verified at %s\n' "$prime"
    done
    python3 -IB seven-three.py | cmp - seven-three.log
    printf '%s verified\n' seven-three
fi
python3 -IB labelled/check.py
for prime in 1009 1013; do
    python3 -IB labelled/exchange.py "$prime" | cmp - labelled/exchange.log
done
