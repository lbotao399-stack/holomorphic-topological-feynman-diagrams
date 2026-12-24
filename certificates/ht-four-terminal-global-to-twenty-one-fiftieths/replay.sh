#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
sha256sum -c SHA256SUMS >/dev/null
d=./fresh-replay
mkdir "$d"  # No overwrite; use new checkout for another replay.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
gzip -dc inputs/phase12.json.gz > "$d/phase12.json"
gzip -dc inputs/phase18.json.gz > "$d/phase18.json"
run() {
  local cap=$1 exitfmt=$2 name=$3 script=$4
  shift 4
  local log="$d/$name.log"
  (set -o noclobber; : > "$log")
  set +e
  timeout --kill-after=1s "${cap}s" nice -n 17 prlimit --as=805306368:805306368     python3 -u "workers/$script.py" "$@" |& tee -a "$log"
  local statuses=("${PIPESTATUS[@]}")
  set -e
  if [[ $exitfmt == single ]]; then
    printf 'EXIT=%s\n' "${statuses[0]}" | tee -a "$log"
  else
    printf 'EXIT %s TEE %s\n' "${statuses[0]}" "${statuses[1]}" | tee -a "$log"
  fi
  [[ ${statuses[0]} == 0 && ${statuses[1]} == 0 ]]
  cmp "$log" "receipts/$name.log"
}
run 8 dual beta_guard beta inputs/scaled_u.json
run 8 single early_source early_source inputs/scaled_raw.json
run 8 single late_source late_source inputs/scaled_raw.json
run 8 dual phase12 source12 "$d/phase12.json"
run 8 dual phase18 source18 "$d/phase18.json"
run 25 dual early_density early_density
# This aggregate rectangle has one validated prefix followed by a known
# inconclusive directed height. Only this specified outcome is permitted.
run_known_outer_nonpass() {
  local log="$d/late_density.log" err="$d/late_density.stderr"
  set +e
  timeout --kill-after=1s 25s nice -n 17 prlimit --as=805306368:805306368 \
    python3 -u workers/late_density.py 2>"$err" | tee "$log"
  local statuses=("${PIPESTATUS[@]}")
  set -e
  printf 'EXIT %s TEE %s\n' "${statuses[0]}" "${statuses[1]}" | tee -a "$log"
  [[ ${statuses[0]} == 1 && ${statuses[1]} == 0 ]]
  grep -Fxq "AssertionError: ('right', 'height')" "$err"
  cmp "$log" receipts/late_density.log
}
run_known_outer_nonpass
run 25 dual outer_split_density outer_split_density
run 18 dual finite_first finite_first
run 25 dual finite_low3 finite_low3
run 25 dual finite_middle4 finite_middle4
run 25 dual finite_high4 finite_high4
(cd "$d"; for f in audit_scaled density_cover source_cover; do python3 "../receipts/$f.py"; done)
