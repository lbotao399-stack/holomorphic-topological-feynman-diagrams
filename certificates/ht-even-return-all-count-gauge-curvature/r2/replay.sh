#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
ulimit -v 786432
data=axis_exterior_portable.json
for name in upper_branch_gauge_curvature_early.py early_upper_interior_gauge_curvature.py; do
 timeout -k 1 120 python3 -EB "$name" "$data" > "$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
done
timeout -k 1 30 python3 -EB r2_shifted_first_archived_gauge_slab_candidate.py "$data" >"$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
cells=0
run() {
 local f=$1 N=$2 phase=$3
 for ((j=0;j<N;j++)); do
  timeout -k 1 30 python3 -EB "$f" "$data" "$j" guards >"$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
  if [[ "$phase" == cubic ]]; then grep -Fx "exact combined endpoints, U_x, G guards passed $j" "$d/log"; fi
  timeout -k 1 30 python3 -EB "$f" "$data" "$j" "$phase" >"$d/log" 2>&1 || { tail -8 "$d/log"; exit 1; }
  if [[ "$phase" == cubic ]]; then grep -Fx "strict sign of C+1: negative" "$d/log"; fi
  cells=$((cells+1))
 done
}
run r2_shifted_second_archived_gauge_slab_candidate.py 2 shifted
run r2_shifted_remaining_archived_high_gauge_candidate.py 6 shifted
run r2_shifted_compact_y4_overlap_tightened_candidate.py 4 cubic
run r2_shifted_compact_middle_tightened_candidate.py 6 cubic
run r2_shifted_compact_inner_bridge_20261222.py 4 cubic
run r2_shifted_final_onset_20261222.py 6 cubic
[[ "$cells" == 28 ]]
echo 'PASS: two archived same-root checks, one standalone shifted bound, 28 stronger-sign paired cells'
