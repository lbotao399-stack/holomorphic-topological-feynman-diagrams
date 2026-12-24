#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
ulimit -v 786432
data=axis_exterior_portable.json
timeout -k 1 30 python3 -EB r3_shifted_first_archived_gauge_slab_20261222.py "$data" >"$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
grep -Fx 'PASS exact r=3 y in (0,1]: 3K+2ty^2 J > 13/100' "$d/log"
cells=0
run() {
 local f=$1 N=$2
 for ((j=0;j<N;j++)); do
  timeout -k 1 30 python3 -EB "$f" "$data" "$j" guards >"$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
  grep -Fx "exact combined endpoints, U_x, G guards passed $j" "$d/log"
  timeout -k 1 30 python3 -EB "$f" "$data" "$j" cubic >"$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
  grep -Fx "strict sign of auxiliary shifted ratio: negative" "$d/log"
  cells=$((cells+1))
 done
}
run r3_shifted_endpoint_0_20261222.py 4
run r3_shifted_second_20261222.py 4
run r3_shifted_third_20261222.py 4
run r3_shifted_endpoint_7_20261222.py 8
[[ "$cells" == 20 ]]
echo 'PASS: one standalone high-gauge overlap and twenty paired shifted-sign cells'
