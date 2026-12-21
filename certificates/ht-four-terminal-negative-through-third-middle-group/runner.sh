#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
printf '%s\n' 'dd3bb62daa05c95ebebbd476332cd58cfbcb649df570dde4b6f1a8142c234207  density.py' '682e372db51e9ab06e8f1c54be063017bdfa6d60f0e224b6d3292d3f64cca8ef  source.py' | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
log="${1:?fresh output log path required}"
(set -o noclobber; : >"$log")
t0=$SECONDS
set +e
timeout --kill-after=2s 110s taskset -c 7 nice -n 17 prlimit --as=805306368:805306368 bash -c '
set -euo pipefail
python -u source.py
echo SOURCE_STAGE_OK
python -u density.py
echo DENSITY_STAGE_OK
' 2>&1 | tee -a -- "$log"
ss=("${PIPESTATUS[@]}")
set -e
echo "EXIT ${ss[0]} TEE ${ss[1]} WALL_S $((SECONDS-t0))" | tee -a -- "$log"
[[ "${ss[0]}" == 0 && "${ss[1]}" == 0 ]]
