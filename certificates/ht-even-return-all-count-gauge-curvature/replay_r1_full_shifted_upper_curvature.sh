#!/bin/sh
set -eu
base=$(CDPATH= cd -P "$(dirname "$0")" && pwd)
cd "$base"
py=${PYTHON:-python3}
data=axis_exterior_portable.json
cells=0
run() {
    file=$1
    j=$2
    end=$3
    stage=$4
    while [ "$j" -lt "$end" ]; do
        "$py" -E -B "$file" "$data" "$j" guards
        "$py" -E -B "$file" "$data" "$j" "$stage"
        j=$((j + 1))
        cells=$((cells + 1))
    done
}
"$py" -E -B upper_branch_gauge_curvature_early.py "$data"
"$py" -E -B early_upper_interior_gauge_curvature.py "$data"
run r1_shifted_high_gauge_tightened_candidate.py 0 10 shifted
run r1_shifted_compact_first_eight_tightened_candidate.py 0 8 cubic
run r1_shifted_compact_middle_seam_tightened_candidate.py 0 5 cubic
run r1_shifted_compact_to_j4_tightened_candidate.py 0 8 cubic
"$py" -E -B r1_shifted_curvature_old_j4_candidate.py "$data" 4 guards
run r1_shifted_j4_root_bracket_rescue_candidate.py 0 2 cubic
run r1_shifted_compact_final_sixteen_tightened_candidate.py 0 16 cubic
[ "$cells" -eq 49 ]
printf 'PASS: two archived same-root replays, one seam guard, %s stronger-sign cells\n' "$cells"
