#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -IB bundle.py | cmp - bundle.log
python3 -IB vector.py | cmp - vector.log
python3 -IB derivative.py | cmp - derivative.log
for prime in 1009 1013; do
    python3 -IB tail.py "$prime" | cmp - tail.log
    python3 -IB currents.py "$prime" | cmp - currents.log
    echo "Four-spinor higher terms verified over $prime"
done
