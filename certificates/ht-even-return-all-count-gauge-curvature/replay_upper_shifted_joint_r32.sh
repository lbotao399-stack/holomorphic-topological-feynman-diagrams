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
    while [ "$j" -lt "$end" ]; do
        "$py" -E -B "$file" "$data" "$j" guards
        "$py" -E -B "$file" "$data" "$j" shifted
        j=$((j + 1))
        cells=$((cells + 1))
    done
}
run r32_40_upper_shifted_early_y_joint_candidate.py 0 8
run r32_40_upper_shifted_last_y_joint_pilot_candidate.py 0 4
run r40_64_upper_shifted_early_y_joint_candidate.py 0 8
run r40_64_upper_shifted_last_y_remainder_candidate.py 0 3
run r40_64_upper_shifted_highest_y_joint_pilot_candidate.py 3 4
[ "$cells" -eq 24 ]
printf 'PASS: %s moderate-count joint shifted curvature cells\n' "$cells"
