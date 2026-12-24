#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
printf '%s\n' 'c44d322e5b5262372ba88035aaccd479ffc00811939566284e3e27d216d6db14  density.py' '5699544c175001e116d74231b5591a964b6e782cc2a86029a3b94773e24da865  source.py' | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
log="${1:?fresh output log path required}"
(set -o noclobber; : >"$log")
t0=$SECONDS
set +e
timeout --kill-after=2s 65s taskset -c 7 nice -n 17 prlimit --as=805306368:805306368 bash -c '
set -euo pipefail
python -u density.py
echo DENSITY_STAGE_OK
python -u source.py
echo SOURCE_STAGE_OK
' 2>&1 | tee -a -- "$log"
ss=("${PIPESTATUS[@]}")
set -e
echo "EXIT ${ss[0]} TEE ${ss[1]} WALL_S $((SECONDS-t0))" | tee -a -- "$log"
[[ "${ss[0]}" == 0 && "${ss[1]}" == 0 ]]
