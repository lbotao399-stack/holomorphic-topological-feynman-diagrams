#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
stage() (
 local dir=$1 cap=$2 grace=$3 mem=$4 code=$5 log=$6
 shift 6
 cd "$dir"
 ulimit -Sv "$mem"; ulimit -Hv "$mem"
 timeout -k "$grace" "$cap" python3 -B "$code" 1/1000000000 "$@" > "$tmp/current.log" 2>&1
 cmp "$log" "$tmp/current.log"
 printf 'PASS %s/%s\n' "$dir" "$log"
)
stage high 15s 1s 524288 PILOT_CHECK.py PILOT0.log pilot0
stage high 15s 1s 524288 PILOT_CHECK.py PILOT31.log pilot31
for j in 1 2 3; do stage high 75s 2s 524288 check.py "BLOCK$j.log" "block$j"; done
stage early 15s 1s 524288 R8_CHECK.py R8.log
stage early 15s 1s 524288 check.py RESULTS.log
stage faces 15s 1s 524288 ORIGINAL_CHECK.py PILOT.log pilot
stage faces 20s 1s 786432 ORIGINAL_CHECK.py CELL0_REMAINING.log cell0remaining
stage faces 25s 1s 524288 CELL31_MARGIN_CHECK.py CELL31_MARGIN_CERT.log
stage faces 20s 1s 786432 check.py EDGE31_MARGIN.log edge31_margin
for j in 1 2 3; do stage faces 40s 2s 786432 check.py "BLOCK$j.log" "block$j"; done
echo 'PASS all 14 exact stages; scope is first-six order and all-eight existence only'
