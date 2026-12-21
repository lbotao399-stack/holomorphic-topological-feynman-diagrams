#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
printf '%s\n' 'c6c6f2c3bdb2353090f7d1ca17f768863fd0c5dbd4267ecd4a13ea3197612bab  density.py' 'afd3e3c4736bfd322b15d368e158638c4b62612220cefee5a8679fd9f4c1edbf  source.py' | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
log="${1:?fresh output log path required}"
(set -o noclobber; : >"$log")
t0=$SECONDS
set +e
timeout --kill-after=2s 65s taskset -c 7 nice -n 17 prlimit --as=805306368:805306368 bash -c '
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
