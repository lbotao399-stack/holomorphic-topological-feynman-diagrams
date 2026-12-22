#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
printf '%s\n' 'df50edfdd0332cc4573e28c5bd8b6d1712094bfd6449804567098e8a4e54f4ee  verify.py' | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
log="${1:?fresh output log path required}"
(set -o noclobber; : >"$log")
t0=$SECONDS
set +e
timeout --kill-after=2s 75s taskset -c 7 nice -n 17 prlimit --as=805306368:805306368 python -u verify.py 2>&1 | tee -a -- "$log"
ss=("${PIPESTATUS[@]}")
set -e
echo "EXIT ${ss[0]} TEE ${ss[1]} WALL_S $((SECONDS-t0))" | tee -a -- "$log"
[[ "${ss[0]}" == 0 && "${ss[1]}" == 0 ]]
