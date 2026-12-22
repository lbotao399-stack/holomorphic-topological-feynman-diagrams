#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c PACKET.sha256
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
eps=1/1000000000
stage() (
 local secs="$1" grace="$2" mem="$3" script="$4" log="$5"
 shift 5
 ulimit -Sv "$mem"; ulimit -Hv "$mem"
 timeout -k "$grace" "$secs" python3 -B "$script" "$eps" "$@" > "$TMP/run.log" 2>&1
 cmp "$log" "$TMP/run.log"
 printf 'PASS %s/%s\n' "${PWD##*/}" "$log"
)
case "${1:-both}" in
  67|78) pairs=("$1");;
  both) pairs=(67 78);;
  *) exit 2;;
esac
for pair in "${pairs[@]}"; do (
 cd "ht_even_direct_same_source_low_pair_r${pair}_s64_z32_tail_candidate_20261222"
 sha256sum -c COMPLETE.sha256
 stage 15s 1s 524288 CENTRAL_CHECK.py CENTRAL.log
 stage 20s 1s 786432 check.py EDGES.log edges
 for i in 1 2 3 4 5; do stage 35s 2s 786432 check.py "BLOCK$i.log" "block$i"; done
); done
