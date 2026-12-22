#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
mkdir fresh-replay
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
gzip -dc inputs/phase12.json.gz > fresh-replay/phase12.json
gzip -dc inputs/phase18.json.gz > fresh-replay/phase18.json
run() {
  local cap=$1 name=$2
  shift 2
  timeout --kill-after=2s "${cap}s" prlimit --as=805306368:805306368 python3 -u "workers/$name.py" "$@" > "fresh-replay/$name.log" 2>&1
}
run 8 beta inputs/scaled_u.json
run 8 source_early inputs/scaled_raw.json
run 8 source_late inputs/scaled_raw.json
run 12 source12 fresh-replay/phase12.json
run 12 source18 fresh-replay/phase18.json
run 40 scaled_early 
run 30 scaled_middle 
run 40 scaled_outer_first 
run 40 scaled_outer_tail 
run 30 finite_first 
run 50 finite_low 
run 30 finite_middlefirst 
run 55 finite_middleprefix 
run 105 finite_lastmiddle 
run 225 finite_high 
(cd fresh-replay; sha256sum -c ../REPLAY_SHA256SUMS; python3 ../audit.py)
