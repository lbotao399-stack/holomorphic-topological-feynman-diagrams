#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -IB bundle.py | cmp - bundle.log
python3 -IB descent.py | cmp - descent.log
python3 -IB saturation.py | cmp - saturation.log
python3 -IB pairs.py | cmp - pairs.log
python3 -IB lattice.py | cmp - lattice.log
python3 -IB sections.py | cmp - sections.log
python3 -IB lattice-odd.py | cmp - lattice-odd.log
python3 -IB lattice-triples.py | cmp - lattice-triples.log
python3 -IB lattice-pair.py | cmp - lattice-pair.log
python3 -IB transport.py | cmp - transport.log
python3 -IB seven.py | cmp - seven.log
python3 -IB vector.py | cmp - vector.log
python3 -IB derivative.py | cmp - derivative.log
for prime in 1009 1013; do
    python3 -IB quadratic.py "$prime" | cmp - quadratic.log
    python3 -IB tail.py "$prime" | cmp - tail.log
    python3 -IB currents.py "$prime" | cmp - currents.log
    echo "Four-spinor higher terms verified over $prime"
done
