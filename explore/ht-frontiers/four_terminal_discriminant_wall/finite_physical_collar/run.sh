#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec 9>run.lock; flock -n 9 || exit 41
bash -c 'if [[ ! -f receipts/source.ok ]]; then python -u verify_full_source.py > receipts/source.tmp; mv receipts/source.tmp receipts/source.ok; fi'
for j in upper lower; do
 if [[ "$j" == upper ]]; then n=6; else n=8; fi
 for ((i=0; i<n; i++)); do
  f=receipts/$j.$i-of-$n
  if [[ -f "$f.ok" ]]; then continue; fi
  HT_COLD_GROUP=$i/$n timeout 240s python -u "partitioned_verify_${j}_density.py" > "$f.tmp" 2>&1
  mv "$f.tmp" "$f.ok"
  tail -1 "$f.ok"
 done
done
