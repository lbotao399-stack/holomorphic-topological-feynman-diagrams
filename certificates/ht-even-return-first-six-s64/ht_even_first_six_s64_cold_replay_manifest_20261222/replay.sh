#!/usr/bin/env bash
set -euo pipefail
# Run on a clean copy of the four frozen sibling directories. No network.
cd "${1:-$(cd "$(dirname "$0")/.." && pwd)}"
eps=1/1000000000
for pair in \
 "ht_even_s64_first_six_actual_outer_faces_candidate_20261222 COMPLETE.sha256" \
 "ht_even_high_fixed_z_offset_s64_onequarter_staged_candidate_20261222 COMPLETE.sha256" \
 "ht_even_fixed_entry_low_offsets_onequarter_s64_staged_candidate_20261222 COMPLETE.sha256" \
 "ht_even_early_upper_continuation_s64_candidate_20261222 FIRST_SIX.sha256"; do
 read -r d m <<< "$pair"
 (cd "$d"; sha256sum -c "$m")
done
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
stage() (
 local path="$1" mem="$2" duration="$3" grace="$4" entry="$5" phase="$6" log="$7"
 cd "$path"
 ulimit -Sv "$mem"; ulimit -Hv "$mem"
 argv=("$eps")
 if [[ -n "$phase" ]]; then argv+=("$phase"); fi
 timeout -k "$grace" "$duration" python3 -B "$entry" "${argv[@]}" > "$TMP/replay.log" 2>&1
 cmp "$log" "$TMP/replay.log"
 printf 'PASS %s %s\n' "$path" "$log"
)
outer=ht_even_s64_first_six_actual_outer_faces_candidate_20261222
high=ht_even_high_fixed_z_offset_s64_onequarter_staged_candidate_20261222
low=ht_even_fixed_entry_low_offsets_onequarter_s64_staged_candidate_20261222
early=ht_even_early_upper_continuation_s64_candidate_20261222
stage "$outer" 524288 15s 1s check.py pilot PILOT.log
stage "$outer" 786432 20s 1s check.py cell0remaining CELL0_REMAINING.log
stage "$outer" 786432 20s 1s check.py edge EDGE.log
for i in 1 2 3; do stage "$outer" 786432 40s 2s check.py "block$i" "BLOCK$i.log"; done
stage "$high" 524288 20s 1s check.py pilot PILOT.log
stage "$high" 524288 20s 1s check.py edge EDGE.log
for i in 1 2 3; do stage "$high" 524288 20s 1s check.py "block$i" "BLOCK$i.log"; done
stage "$low" 524288 15s 1s PREFLIGHT_CHECK.py "" PREFLIGHT.log
stage "$low" 524288 15s 1s check.py edge EDGE.log
for i in 1 2 3; do stage "$low" 524288 15s 1s check.py "block$i" "BLOCK$i.log"; done
stage "$early" 524288 15s 1s check.py "" RESULTS.log
printf 'PASS all 17 new exact stages, first-six s64 scope only\n'
