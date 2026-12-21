#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
candidate=$(realpath "${1:?candidate JS}")
out=$(realpath "${2:?completed grid directory}")
baseline=$(realpath "${3:?baseline compact JSON}")
t1=$(realpath "${4:?T1 directory with moment/node cache}")
directed=$(realpath "${5:?R2-compatible moments_eval.py}")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_THREADPOOL_SIZE=1
exec 9>"$out/run.lock"
flock -n 9 || { echo 'production grid worker still active' >&2; exit 73; }
sha=$(sha256sum "$candidate" | awk '{print $1}')
for k in 0 1 2 3 4; do
  node --v8-pool-size=1 --max-old-space-size=384 "$here/merge_r2.cjs" merge "$out" "$baseline" "$k" "$sha"
done
(
 cd "$out"
 sha256sum -c tiles.sha256 >/dev/null
 python3 "$here/full_anchor_closure.py" --shared "$(dirname "$t1")" --grid "$out" | tee full_anchor_closure_receipt.log
 for prime in 1000003 1000033; do
  EVEN_PROBE_PRIME=$prime node --v8-pool-size=1 --max-old-space-size=384 "$here/heldout_r2.cjs" "$candidate" "$out"
 done
 for f in "$t1"/moments-90-95-95-110.{npy,receipt.json}; do ln -sfn "$f" .; done
 for k in 0 1 2 3 4; do
  node --v8-pool-size=1 --max-old-space-size=384 "$t1/envelope.cjs" "newtonR2C$k.json" > "envelope_R2C$k.log"
  python3 "$directed" eval "$t1/nodes.json" 90,95,95,110 "R2C$k"
 done
 sha256sum newtonR2C*.json > directed_sha256.txt
)
python3 "$here/check_r2_topology.py" "$out"
