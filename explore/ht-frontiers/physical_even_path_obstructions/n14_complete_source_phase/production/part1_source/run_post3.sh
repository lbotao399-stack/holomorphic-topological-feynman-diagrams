#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
candidate=$(realpath "${1:?candidate JS}")
out=$(realpath "${2:?completed grid directory}")
shared=$(realpath "${3:?shared staging root}")
directed=$(realpath "${4:?arbitrary integer scale moments evaluator}")
baseline="$shared/ht_n10_signed_compact_controls_20261221.json"
t1="$shared/ht_even_definite_newton_20261221"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_THREADPOOL_SIZE=1
(cd "$here"; sha256sum -c SHA256SUMS)
exec 9>"$out/run.lock"
flock -n 9 || { echo 'raw or post worker still active' >&2; exit 73; }
# Invalidate prior post completion only after acquiring the exclusive lock.
rm -f "$out/directed.sha256"
sha=$(sha256sum "$candidate" | awk '{print $1}')
python3 "$here/verify_high_inputs.py" "$shared"
python3 - "$out" "$sha" <<'PY'
import sys,json,hashlib
from pathlib import Path
d=Path(sys.argv[1]); expect=sys.argv[2]
paths=sorted(d.glob('tile_*.jsonl'))
assert [p.name for p in paths]==[f'tile_{i:04d}.jsonl' for i in range(0,10000,16)], f'incomplete or noncanonical grid: {len(paths)} closed tiles, expected 625'
assert not list(d.glob('tile_*.stage'))
checks=[]
for i,p in enumerate(paths):
 b=p.read_bytes(); assert b.endswith(b'\n')
 h,*r=map(json.loads,b.splitlines())
 assert (h['producerSHA'],h['firstIndex'],h['count'],h['side'],h['sourcePowers'])==(expect,16*i,16,10,[0,1,2,3])
 assert [v['index'] for v in r]==list(range(16*i,16*(i+1)))
 checks.append(hashlib.sha256(b).hexdigest()+'  '+p.name)
f=d/'tiles.sha256'; raw='\n'.join(checks)+'\n'
if f.exists():assert f.read_text()==raw
else:
 g=d/'tiles.preflight.stage';g.write_text(raw);g.replace(f)
PY
# Every rerun re-verifies raw bytes and regenerates atomically; no stale completion marker bypasses a gate.
for k in 0 1 2 3; do
 node --v8-pool-size=1 --max-old-space-size=384 "$here/merge_r3.cjs" merge "$out" "$baseline" "$k" "$sha"
done
(
 cd "$out"
 sha256sum -c tiles.sha256 >/dev/null
 for prime in 1000003 1000033; do
  EVEN_PROBE_PRIME=$prime node --v8-pool-size=1 --max-old-space-size=384 "$here/heldout_r3.cjs" "$candidate" "$out"
 done
 python3 "$here/full_anchor_closure_r3.py" --shared "$shared" --grid "$out" > anchor_closure.stage
 mv anchor_closure.stage anchor_closure.log
 for f in "$t1"/moments-90-95-95-110.{npy,receipt.json}; do ln -sfn "$f" .; done
 for k in 0 1 2 3; do
  node --v8-pool-size=1 --max-old-space-size=384 "$t1/envelope.cjs" "newtonR3C$k.json" > "envelope_R3C$k.log"
  python3 "$directed" eval "$t1/nodes.json" 90,95,95,110 "R3C$k"
 done
 sha256sum newtonR3C*.json > directed.sha256.stage
 mv directed.sha256.stage directed.sha256
)
