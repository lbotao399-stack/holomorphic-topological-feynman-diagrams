#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
printf '%s\n' '6f28beb9b097da567c8d72ed4bea835629a5885d24a95387eb21d5547ed74a19  density.py' '3b54688df817503a117c1d77ab3075b4a2607a9d65e1223332a53870be384d8b  source.py' | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
log="${1:?fresh output log path required}"
(set -o noclobber; : >"$log")
t0=$SECONDS
set +e
timeout --kill-after=2s 95s taskset -c 7 nice -n 17 prlimit --as=805306368:805306368 bash -c '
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
