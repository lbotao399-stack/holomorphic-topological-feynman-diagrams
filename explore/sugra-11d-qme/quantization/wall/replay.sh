#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for name in heat branch extension radial projection small straighten
do
    python3 -IB "$name.py" | cmp - "$name.log"
    printf '%s passed\n' "$name"
done
bash sixteen/replay.sh
out="$(mktemp -d)"
trap 'rm -f "$out/isotropy" "$out/isotropy7" "$out/data"; rmdir "$out"' EXIT
for file in isotropy isotropy7
do
    "${CXX:-clang++}" -O3 -std=c++17 "$file.cpp" -o "$out/$file"
    "$out/$file" > "$out/data"
    cmp "$out/data" "$file.log"
    printf '%s passed\n' "$file"
done
"$out/isotropy" eight > "$out/data"
cmp "$out/data" isotropy8.log
"$out/isotropy7" five > "$out/data"
cmp "$out/data" isotropy5.log
echo "additional scalar sectors passed"
python3 -IB ../fourth.py | cmp - ../fourth.log
echo "filtered comparison and contact coefficients passed"
if [[ "$#" == 0 ]]; then exit 0; fi
[[ "$1" == "--inputs" ]]
for target in ../../walls/physical ../../../type-i/gravity/{gauge,waves,closed} \
    ../../../type-i/exceptional/{fourth,pair104,fifth} \
    ../../curvature-coupling/third-order/uniqueness/ambiguity
do
    (cd "$(dirname "$target")" && python3 -B "$(basename "$target").py") | cmp - "$target.log"
    printf '%s passed\n' "$target"
done
(cd ../../curvature-coupling/fourth-order/affine && bash replay.sh)
(cd ../../curvature-coupling/weight-ten && python3 -B ten.py | cmp - ten.json)
(cd ../../collaboration/current_complex && for prime in 251 1009
do
    TWIST_COUNTERTERM_PRIME=$prime python3 -B one_loop_lift.py
done)
