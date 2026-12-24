#!/usr/bin/env bash
set -euo pipefail
test "${1:?explicit authorization flag}" = "--authorized-prep-only"
here=$(cd "$(dirname "$0")" && pwd)
raw=$(realpath "${2:?complete raw dir}")
out=$(realpath -m "${3:?distinct NEW post dir}")
shared=$(realpath "${4:?shared prereq root}")
[[ "$out" != "$raw" && "$out" != "$raw/"* ]] || exit 73
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 UV_THREADPOOL_SIZE=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset NODE_OPTIONS PYTHONOPTIMIZE
(cd "$here"; sha256sum -c POST_SHA256SUMS)
(cd "$shared"; sha256sum -c "$here/directed_deps.sha256")
# Read-only descriptor on the existing raw lock file; never creates raw state.
exec 9<"$raw/run.lock"
flock -n -x 9 || { echo "Raw lock still held" >&2; exit 73; }
test -s "$raw/tiles.sha256"
# Pin once for all children; reuse only the locked raw bytes.
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
node1() { taskset -c "$cpu" nice -n +10 node --v8-pool-size=1 --max-old-space-size=256 "$@"; }
py1() { taskset -c "$cpu" nice -n +10 python3 "$@"; }
base="$shared/ht_n10_signed_compact_controls_20261221.json"
t1="$shared/ht_even_definite_newton_20261221"
candidate="$shared/ht_r4_exact_roadmap_20261221/candidate_unlaunched.cjs"
moments="$shared/ht_all_even_subleading_sinf1_20261221/moments_eval.py"
mkdir "$out"
node1 "$here/merge_r4.cjs" plan "$raw" "$base" > "$out/raw_preflight.stage"
mv "$out/raw_preflight.stage" "$out/raw_preflight.json"
for k in 0 1 2; do node1 "$here/merge_r4.cjs" merge "$raw" "$base" "$k" "$out"; done
for p in 1000003 1000033; do
 EVEN_PROBE_PRIME=$p node1 "$here/check_offgrid.cjs" "$candidate" "$out" "$raw/tiles.sha256" > "$out/off_grid_${p}.stage"
 mv "$out/off_grid_${p}.stage" "$out/off_grid_${p}.json"
done
py1 "$here/assemble_input_pins.py" "$here/high_pins.json" "$out" > "$out/input_pins.stage"
mv "$out/input_pins.stage" "$out/input_pins.json"
py1 "$here/anchor_r4.py" --shared "$shared" --grid "$out" --pinned-inputs "$out/input_pins.json" --emit-high "$out" > "$out/anchor.stage"
mv "$out/anchor.stage" "$out/anchor.json"
# Directed-box preparation only; evaluator is not invoked.
cp "$t1/moments-90-95-95-110.npy" "$out/"
cp "$t1/moments-90-95-95-110.receipt.json" "$out/"
py1 "$here/stage_directed.py" "$moments" "$out/moments_eval_portable.py"
(
 cd "$out"
 sha256sum newtonR4C?.json raw_preflight.json off_grid_*.json input_pins.json anchor.json moments_eval_portable.py > post_prepared.stage
 mv post_prepared.stage post_prepared.sha256
)
