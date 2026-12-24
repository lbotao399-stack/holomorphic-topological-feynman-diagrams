#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for test in constrained fourth seven-images six-zero three-colour triple-test output-eight \
    eleven-paired eleven-spin cycle-quotient spin-deficit spin-two-marks spin-centered \
    two-fourths twelve-pure twelve-source flag-sources twelve-low twelve-joint; do
    python3 -IB "$test.py" | cmp - "$test.log"
    printf '%s verified\n' "$test"
done
python3 -IB ../../../odd/through-eleven.py | cmp - ../../../odd/through-eleven.log
if [[ ${1:-} == --full ]]; then
    python3 -IB six-tail.py | cmp - six-tail.log
    for prime in 65537 114689; do
        python3 -IB six-global.py "$prime" | cmp - six-global.log
        python3 -IB six-global.py "$prime" seven | cmp - six-seven.log
        printf 'Six-spinor global checks verified at %s\n' "$prime"
    done
    python3 -IB eleven-lattice.py | cmp - eleven-lattice.log
    for prime in 1009 1013; do
        for test in six-transport six-earliest eleven-active eleven-support ten-six ten-earliest ten-four-free; do
            python3 -IB "$test.py" "$prime" | cmp - "$test.log"
            printf '%s verified at %s\n' "$test" "$prime"
        done
    done
    python3 -IB seven-three.py --twelve | cmp - width.log
    echo 'Width twelve verified'
fi
