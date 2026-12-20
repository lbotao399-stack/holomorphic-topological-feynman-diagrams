#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dir=$PWD
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
python3 -B -c 'import sys; sys.exit(not __debug__)'
cp -R ward "$tmp/"
c++ -O3 -std=c++17 -Wall -Wextra -ftrapv ward.cpp -o "$tmp/coeff"
"$tmp/coeff" < currents.txt | cmp - ward.log
c++ -O3 -std=c++17 -Wall -Wextra -ftrapv ward/all.cpp -o "$tmp/independent"
(
    cd "$tmp/ward"
    python3 -B character.py
    python3 -B frame.py
    python3 -B jacobi.py
    "$tmp/independent" < frame.in
    python3 -B compare.py "$dir/currents.txt"
) | cmp - ward/check.log
cmp ward/frame.in "$tmp/ward/frame.in"
printf '%s\n' "Ward identities and independent frame passed"
for check in words heat inflow branch cycles restriction m5_heat m5_gs transfer radial m2_charge screening spin3 fractional resonance period chain integer radical rank zhu common segments simple twist adjoint descent growth fusion channels general valleys exchange braid recouple infinite scatter closure; do
    set --
    if [[ "$check" == cycles ]]; then
        set -- ward/frame.in currents.txt ../../../code
    fi
    python3 -B "$check.py" "$@" | cmp - "$check.log"
    printf '%s\n' "$check passed"
done
