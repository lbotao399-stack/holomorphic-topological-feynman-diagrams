#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
printf '%s\n' '17ad29b749291cbb49b50925b8edc99d3a6220782bdbb63848d52b4cf7f5eb9e  remaining_scaled_cached_unlaunched.py' '24e3fff56e0821c3dd3456df4656ea545d4a2cfe2d20e45986b43fce05183d84  remaining_scaled_source_unlaunched.py' | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
log="${1:?fresh output log path required}"
(set -o noclobber; : >"$log")
t0=$SECONDS
set +e
timeout --kill-after=2s 150s taskset -c 7 nice -n 17 prlimit --as=805306368:805306368 bash -c '
set -euo pipefail
python -u remaining_scaled_source_unlaunched.py
echo SOURCE_STAGE_OK
python -u remaining_scaled_cached_unlaunched.py
echo DENSITY_STAGE_OK
' 2>&1 | tee -a -- "$log"
ss=("${PIPESTATUS[@]}")
set -e
echo "EXIT ${ss[0]} TEE ${ss[1]} WALL_S $((SECONDS-t0))" | tee -a -- "$log"
[[ "${ss[0]}" == 0 && "${ss[1]}" == 0 ]]
