#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -IB spin-rank.py | cmp - spin-rank.log
echo 'Kernels and both vector ranks verified'
python3 -IB spin-secondary.py | cmp - spin-secondary.log
python3 -IB spin-secondary.py 997 | sed '1s/997/1009/' | cmp - spin-secondary.log
echo 'Both secondary frame calculations verified'
python3 -IB spin-count.py | cmp - spin-count.log
echo 'Spinor filtration verified'
python3 -IB spin-eight.py | cmp - spin-eight.log
python3 -IB oriented.py | cmp - oriented.log
echo 'Eight-current and oriented simplex tests verified'
python3 -IB spin-seven.py | cmp - spin-seven.log
echo 'Seven-current test verified'
python3 -IB spin-six.py | cmp - spin-six.log
echo 'Six-current and joined triple tests verified'
python3 -IB spin-three.py | cmp - spin-three.log
echo 'Three exterior triples verified'
python3 -IB spin-lift.py | cmp - spin-lift.log
echo 'Remaining two-spinor grades verified'
python3 -IB marked-three/weights.py | cmp - marked-three/weights.log
python3 -IB theta-contact.py | cmp - theta-contact.log
python3 -IB four-spin/check.py | cmp - four-spin/check.log
python3 -IB four-spin/finite.py | cmp - four-spin/finite.log
python3 -IB four-spin/three.py | cmp - four-spin/three.log
python3 -IB four-spin/top.py | cmp - four-spin/top.log
python3 -IB four-spin/axis.py | cmp - four-spin/axis.log
python3 -IB four-spin/axis.py 997 | sed '1s/997/1009/' | cmp - four-spin/axis.log
python3 -IB four-spin/mixed.py | cmp - four-spin/mixed.log
python3 -IB four-spin/mixed.py 997 | cmp - four-spin/mixed.log
python3 -IB four-spin/cap.py | cmp - four-spin/cap.log
python3 -IB four-spin/plane.py | cmp - four-spin/plane.log
python3 -IB four-spin/plane.py 997 | sed '1s/997/1009/' | cmp - four-spin/plane.log
bash four-spin/bundle.sh
bash spin-nine/replay.sh
echo 'Marked point weights, ordered theta and four-spinor checks verified'
if [[ ${1:-} == --odd ]]; then
    bash odd-six/replay.sh | cmp - odd-six/replay.log
    echo 'Reflection-odd term at six vectors verified'
fi
