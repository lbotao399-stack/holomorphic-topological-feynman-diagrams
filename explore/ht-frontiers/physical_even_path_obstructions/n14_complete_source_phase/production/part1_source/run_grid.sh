#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_THREADPOOL_SIZE=1 EVEN_PROBE_PRIME=1000003
producer=$(realpath "${1:?candidate JS}")
out=$(realpath -m "${2:?isolated grid directory}")
mkdir -p "$out"
# A second process must never enter the same grid, even during a resumed run.
exec 9>"$out/run.lock"
flock -n 9 || { echo 'another worker owns this grid' >&2; exit 73; }
trap 'exit 130' INT
trap 'exit 143' TERM
for ((i=0;i<10000;i+=16)); do
    c=16; ((i+c<=10000)) || c=$((10000-i))
    printf -v name 'tile_%04d.jsonl' "$i"
    if [ -f "$out/$name" ]; then
      # Closed tiles are immutable; validate every row/hash in the completion merger.
      continue
    fi
    node --v8-pool-size=1 --max-old-space-size=128 --max-semi-space-size=8 "$producer" tile5 "$i" "$c" "$out/$name"
    [ "$(du -sk "$out" | cut -f1)" -lt 140000 ] || { echo staging-cap >&2; exit 74; }
done
count=$(find "$out" -maxdepth 1 -name 'tile_*.jsonl' -type f | wc -l)
[ "$count" -eq 625 ]
echo "All 625 closed tiles present; merge_r3.cjs must validate all 10000 rows before any directed evaluation."
