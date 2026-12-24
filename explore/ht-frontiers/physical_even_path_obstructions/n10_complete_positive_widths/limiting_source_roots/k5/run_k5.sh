#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_THREADPOOL_SIZE=1
node --v8-pool-size=1 k5_lattice.cjs check
for i in 0 1 2 3 4 5 6 7; do
    if [[ ! -f slab_$i.json ]]; then
       node --v8-pool-size=1 k5_lattice.cjs slice "$i" "slab_$i.json"
    fi
done
node --v8-pool-size=1 k5_merge.cjs .
node --v8-pool-size=1 k5_envelope.cjs .
python k5_period.py . "$1"

