#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_THREADPOOL_SIZE=1
node --v8-pool-size=1 k14_lattice.cjs check
node --v8-pool-size=1 -e "global.PRIME=1000033;require('./k14_lattice.cjs')"
for i in 0 1 2 3 4 5 6 7; do
 if [[ ! -f slab_$i.json ]]; then node --v8-pool-size=1 k14_lattice.cjs slice "$i" "slab_$i.json"; fi
done
node --v8-pool-size=1 k14_merge.cjs . "$2" "$3" "$4" "$5"
node --v8-pool-size=1 k14_envelope.cjs .
python k14_period.py . "$1"
