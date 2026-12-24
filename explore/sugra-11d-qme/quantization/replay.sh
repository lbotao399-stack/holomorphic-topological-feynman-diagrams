#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
for script in residual scales grounded-contact unrestricted-plane hessian hessian-transgression fifth sixth uniform filtered; do
    python3 -B "$script.py" > "$out/$script.log"
    cmp "$script.log" "$out/$script.log"
    printf '%s verified\n' "$script"
done
python3 -IB origin/puncture.py > "$out/puncture.log"
cmp origin/puncture.log "$out/puncture.log"
printf 'punctured comparison verified\n'
for script in projection apex deep vertical; do
    python3 -IB "zero-first/$script.py" > "$out/$script.log"
    cmp "zero-first/$script.log" "$out/$script.log"
done
printf 'first-jet supports, connecting operators and higher vanishing verified\n'
for script in mixed-kdv mixed-kdv-lift mixed-vector-order odd/retained odd/through-seven odd/quartic odd/slab/transfer odd/slab/four odd/slab/current odd/normal odd/pencil odd/rank-three odd/zero-regular odd/zero-transverse odd/one-cubic odd/one-points odd/one-overlap odd/one-image odd/one-traces odd/one-cusp odd/one-tangent odd/one-{depth,fourth,marker,block,sixth,three,repeat,more,five-slots,sextic,current} odd/regular odd/regular-check origin/planar-low mixed-three mixed-moment mixed-curvature mixed-rotation mixed-tower mixed-low mixed-three-square mixed-positive-witt mixed-fourth-count mixed-triple mixed-top-frame mixed-strata; do
    python3 -IB "$script.py" > "$out/extra.log"
    cmp "$script.log" "$out/extra.log"
done
bash mixed-unary.sh | cmp - mixed-unary.log
python3 -IB mixed-six-bound.py | cmp - mixed-six-bound.log
sh mixed-six-split.sh | cmp - mixed-six-split.log
python3 -IB mixed-six-shear.py | cmp - mixed-six-shear.log
for script in triangle triangle-nonlinear; do
    "${CXX:-c++}" -std=c++20 -O3 "odd/$script.cpp" -o "$out/$script"
    "$out/$script" | cmp - "odd/$script.log"
done
for name in one-penta one-first one-leading; do
    for p in 1009 1013; do
        "${CXX:-c++}" -std=c++20 -O3 -ftrapv -DPENTA_PRIME="$p" "odd/$name.cpp" -o "$out/$name"
        "$out/$name"
    done | cmp - "odd/$name.log"
done
for name in one-last one-fifth one-double one-single one-pair one-many; do
    {
        python3 -IB "odd/$name.py"
        for p in 1009 1013; do
            "${CXX:-c++}" -std=c++20 -O3 -ftrapv -DPENTA_PRIME="$p" "odd/$name.cpp" -o "$out/$name"
            "$out/$name"
        done
    } | cmp - "odd/$name.log"
done
printf 'rank-one auxiliary triangle and overlap tests verified\n'

python3 -IB odd/quartic/flow.py | cmp - odd/quartic/flow.log
python3 -IB odd/quartic/replay.py
python3 -IB odd/sextic/replay.py
python3 -IB odd/sextic/replay.py --prime 1013
python3 -IB wall/paths/spin-ten/upper/replay.py
python3 -IB wall/paths/twelve/replay.py
python3 -IB wall/paths/four-spin/all-source.py | cmp - wall/paths/four-spin/all-source.log
python3 -IB wall/eleven-nine.py | cmp - wall/eleven-nine.log
python3 -IB odd/type-i/replay.py
python3 -IB odd/type-i/high/replay.py > "$out/linked.log"
cmp odd/type-i/high/verify.log "$out/linked.log"
python3 -IB odd/type-i/noncurrent/replay.py > "$out/noncurrent.log"
cmp odd/type-i/noncurrent/verify.log "$out/noncurrent.log"
python3 -IB odd/type-i/current/replay.py > "$out/current.log"
cmp odd/type-i/current/verify.log "$out/current.log"
python3 -IB odd/slab/relative/replay.py > "$out/relative.log"
cmp odd/slab/relative/verify.log "$out/relative.log"
python3 -IB odd/slab/relative/seven/replay.py > "$out/seven-relative.log"
cmp odd/slab/relative/seven/verify.log "$out/seven-relative.log"
python3 -IB odd/slab/relative/six/replay.py > "$out/six-relative.log"
cmp odd/slab/relative/six/verify.log "$out/six-relative.log"
python3 -IB odd/slab/relative/four/secondary.py | cmp - odd/slab/relative/four/secondary
python3 -IB odd/slab/relative/five/primary.py | cmp - odd/slab/relative/five/primary.log
python3 -IB odd/slab/relative/five/high/replay.py | cmp - odd/slab/relative/five/high/verify.log
python3 -IB odd/slab/relative/five/low/replay.py > "$out/five-low.log"
cmp odd/slab/relative/five/low/verify.log "$out/five-low.log"
python3 -IB odd/slab/relative/four/lift.py
python3 -IB odd/slab/relative/four/bracket/replay.py
python3 -IB odd/slab/relative/four/tail/replay.py
python3 -IB odd/slab/relative/three/primary.py | cmp - odd/slab/relative/three/primary.log
python3 -IB odd/slab/relative/three/tail/replay.py
python3 -IB odd/slab/relative/three/branch/replay.py
python3 -IB odd/slab/relative/three/low/replay.py
(
    cd odd/slab/relative/two
    "${CXX:-c++}" -std=c++20 -O3 -ftrapv threechar.cpp -o "$out/threechar"
    "$out/threechar" | cmp - threechar.log
    python3 -IB planes/replay.py
    python3 -IB normal/replay.py
    for test in three-plane checkplanes checkthree; do
        python3 -IB "$test.py" | cmp - "$test.log"
    done
)
printf 'relative transport and the complete degree-three and degree-two differentials verified\n'
(cd odd/slab/relative/marked && python3 -IB dimensions.py && python3 -IB resonance.py) > "$out/marked.log"
cmp odd/slab/relative/marked/verify.log "$out/marked.log"
(
    cd odd/slab/relative/marked
    (python3 -IB top.py 1009 && python3 -IB top.py 1013 && python3 -IB derivative.py) | cmp - top.log
)
python3 -IB odd/slab/relative/marked/bracket/replay.py
for script in replay transverse pair; do
    python3 -IB "odd/slab/relative/marked/gradient/$script.py"
done
printf 'marked vector dimensions, resonance bounds and joint bracket verified\n'
printf 'two-end transfer and order-two gauge comparison verified\n'
printf 'odd relative support, low planar degrees, mixed scalar action and curvature verified\n'
for script in frame-insertion eight-frame mixed-trace mixed-jacobian mixed-symbol mixed-cubic-slots mixed-cubic-next mixed-seven-input planar-chains planar-six planar-soft origin/{scalar-normal,physical-pencil,eight-pencil,vertical,nine-pencil,ten-pencil,paired-pencil,physical-higher,plane-transfer} mixed-poles mixed-period mixed-frame-image origin/{companion,toric,generic,resonances,doubles,two-cycles} quadratic/{quadratic,image,common,eight,transverse,adjacent,three-chart,distinguished,mixed-two,mixed-simple,singular-transition,passive-products,mixed-relative}; do
    python3 -IB "$script.py" > "$out/extra.log"
    cmp "$script.log" "$out/extra.log"
    printf '%s verified\n' "$script"
done
for option in higher large later eighteen; do
    python3 -IB planar-chains.py "--$option" > "$out/extra.log"
    cmp "planar-$option.log" "$out/extra.log"
    printf 'planar-%s verified\n' "$option"
done
for script in plane-seven plane-eight plane-pair scalar-multiplicity scalar-residue cyclic-leading eleven-pencil physical-eleven prefix-eleven scalar-thirty plane-thirty-two twelve-pencil physical-twelve generic-fourteen generic-seventeen scalar-axis normal-eighteen plane-witt plane-witt-blocks plane-witt-mark plane-witt-pair plane-witt-incoming plane-witt-six/replay plane-witt-64-68/check plane-witt-72-76/check plane-nine/rational plane-nine/finite plane-nine/weight34 plane-ten/pbw plane-ten/fixed plane-ten/variable plane-ten/cap plane-ten-middle/middle plane-ten-middle/weight48 plane-eleven/check plane-eleven/variable plane-eleven/cone plane-eleven/direct cyclic-cutoff cyclic-line cyclic-unique spectral-size planar-ceiling polynomial-plane; do
    python3 -IB "origin/$script.py" > "$out/extra.log"
    cmp "origin/$script.log" "$out/extra.log"
    printf 'origin/%s verified\n' "$script"
done
for test in 74/{layers,moments} four/four five/{singletons,split} six/{support,maps,low} jet/check tail/{one,later,comparison} bound/{split,five,bracket,check}; do
    (cd "origin/plane-thirteen-${test%/*}" && python3 -IB "${test#*/}.py") > "$out/extra.log"
    cmp "origin/plane-thirteen-$test.log" "$out/extra.log"
    printf 'plane degree thirteen %s verified\n' "$test"
done
bash origin/generic-eighteen.sh > "$out/eighteen.log"
cmp origin/generic-eighteen.log "$out/eighteen.log"
bash origin/generic-nineteen.sh > "$out/nineteen.log"
cmp origin/generic-nineteen.log "$out/nineteen.log"
bash quadratic/mixed-levels.sh > "$out/mixed-levels.log"
cmp quadratic/mixed-levels.log "$out/mixed-levels.log"
"${CXX:-c++}" -std=c++20 -Wall -Wextra -O3 quadratic/mixed-96.cpp -o "$out/mixed-96"
for order in '' reverse; do "$out/mixed-96" $order < quadratic/mixed-96.in; done > "$out/mixed-96.log"
cmp quadratic/mixed-96.log "$out/mixed-96.log"
printf 'relative fifth insertion and higher-rank comparison verified\n'
for script in mixed-translations mixed-anchor mixed-length mixed-one mixed-zero mixed-lift mixed-top mixed-shear cube-curvature; do
    python3 -IB "quadratic/$script.py" > "$out/extra.log"
    cmp "quadratic/$script.log" "$out/extra.log"
    printf 'quadratic/%s verified\n' "$script"
done
(
    cd quadratic
    python3 -IB mixed-rotation.py | cmp - mixed-rotation.log
    python3 -IB mixed-rotation-source.py | cmp - mixed-rotation-source.log
    python3 -IB mixed-rotation-five.py | cmp - mixed-rotation-five.log
    for script in mixed-rotation-joint mixed-rotation-translation mixed-rotation-edge mixed-rotation-doubles; do
        python3 -IB "$script.py" | cmp - "$script.log"
    done
    "${CXX:-c++}" -std=c++20 -O3 mixed-trace.cpp -o "$out/trace"
    python3 -IB mixed-trace.py > "$out/rows"
    python3 -IB mixed-trace-next.py > "$out/variation"
    "$out/trace" < "$out/rows" | cmp - mixed-trace.log
    "$out/trace" "$out/variation" < "$out/rows" | cmp - mixed-trace-next.log
    python3 -IB mixed-trace.py --pairs > "$out/paired"
    python3 -IB mixed-trace-pair.py > "$out/passive"
    "$out/trace" --pairs "$out/passive" < "$out/paired" | cmp - mixed-trace-pair.log
    "${CXX:-c++}" -std=c++20 -O3 -DMIXED_TRACE_THREE mixed-trace.cpp -o "$out/trace3"
    python3 -IB mixed-trace.py --three > "$out/rows3"
    python3 -IB mixed-trace-pair.py --three > "$out/passive3"
    "$out/trace3" "$out/passive3" < "$out/rows3" | cmp - mixed-trace-three.log
)
printf 'first five signed degrees on the noncubes verified\n'
bash quadratic/cube-support.sh > "$out/cube-support.log"
cmp quadratic/cube-support.log "$out/cube-support.log"
bash odd/mixed/replay.sh > "$out/odd-mixed.log"
cmp odd/mixed/verify.log "$out/odd-mixed.log"
printf 'mixed auxiliary group and supported cube ranks verified\n'
bash quadratic/cone.sh > "$out/cone.log"
cmp quadratic/cone.log "$out/cone.log"
bash quadratic/cusp.sh
printf 'seventh-order repeated root and both Laurent eliminations verified\n'
(
    cd quadratic/regular
    for script in cube multiplier variation second grounded-weight; do
        python3 -IB "$script.py" > "$out/regular.log"
        cmp "$script.log" "$out/regular.log"
    done
    bash seventh-test.sh > "$out/regular.log"
    cmp seventh-test.log "$out/regular.log"
    for script in seventh-nine seventh-eleven seventh-seven; do
        bash "$script.sh" > "$out/regular.log"
        cmp "$script.log" "$out/regular.log"
    done
    python3 -IB seventh-counts.py > "$out/regular.log"
    cmp seventh-counts.log "$out/regular.log"
    python3 -IB seventh-coefficients.py > "$out/regular.log"
    cmp seventh-coefficients.log "$out/regular.log"
    for script in zfifth axis overlap; do
        bash "$script.sh" > "$out/regular.log"
        cmp "$script.log" "$out/regular.log"
    done
    for test in stage physical all rotation insertion lower bianchi; do
        bash "test_$test.sh" > "$out/regular.log"
        cmp "test_$test.log" "$out/regular.log"
    done
)
printf 'two-parameter regular frame, group transgression and radial tests verified\n'
bash mixed-laurent.sh > "$out/mixed-laurent.log"
cmp mixed-laurent.log "$out/mixed-laurent.log"
printf 'absolute two-exterior Laurent comparison verified\n'
bash mixed-eight.sh > "$out/mixed-eight.log"
cmp mixed-eight.log "$out/mixed-eight.log"
printf 'eighth-order two-exterior tests verified\n'
bash mixed-higher.sh > "$out/mixed-higher.log"
cmp mixed-higher.log "$out/mixed-higher.log"
printf 'ninth- and tenth-order two-exterior tests in degree zero verified\n'
bash mixed-insertion.sh > "$out/mixed-insertion.log"
cmp mixed-insertion.log "$out/mixed-insertion.log"
printf 'degree-seven frame input verified at two and ten exterior letters\n'
bash mixed-four.sh > "$out/mixed-four.log"
cmp mixed-four.log "$out/mixed-four.log"
printf 'coupled lower interactions verified at four exterior letters\n'
bash mixed-six.sh > "$out/mixed-six.log"
cmp mixed-six.log "$out/mixed-six.log"
printf 'degree-seven frame input verified at six exterior letters\n'
bash mixed-exterior.sh > "$out/mixed-exterior.log"
cmp mixed-exterior.log "$out/mixed-exterior.log"
printf 'order seven exterior tests in frame degrees zero and seven verified\n'
bash mixed-nine.sh > "$out/mixed-nine.log"
cmp mixed-nine.log "$out/mixed-nine.log"
printf 'seventh-order scalar tail verified\n'
bash mixed-tail.sh > "$out/mixed-tail.log"
cmp mixed-tail.log "$out/mixed-tail.log"
printf 'eighth-order scalar tail verified\n'
bash mixed-zero.sh > "$out/mixed-zero.log"
cmp mixed-zero.log "$out/mixed-zero.log"
printf 'eighth-order mixed frame degree zero verified\n'
bash mixed-regular.sh > "$out/mixed-regular.log"
cmp mixed-regular.log "$out/mixed-regular.log"
printf 'regular scalar ranks through weight 45 verified\n'
python3 -IB origin/frame.py > "$out/frame.log"
cmp origin/frame.log "$out/frame.log"
python3 -IB odd/dimensions.py > "$out/odd.log"
cmp odd/dimensions.log "$out/odd.log"
clang++ -std=c++17 -O3 odd/seven.cpp -o "$out/odd-seven"
for arg in '' reverse 257; do "$out/odd-seven" $arg < odd/seven.in; done > "$out/odd-seven.log"
cmp odd/seven.log "$out/odd-seven.log"
printf 'planar frame, odd dimensions and seven-input differential verified\n'
(cd triangular && sh replay.sh > "$out/triangular.log" && cmp verify.log "$out/triangular.log")
for part in pair both; do
    (cd "triangular/$part" && sh replay.sh > "$out/$part.log" && cmp verify.log "$out/$part.log")
done
printf 'triangular current including mixed pairs verified\n'
bash wall/replay.sh
cd transverse
clang++ -std=c++17 -O3 normal.cpp -o "$out/normal"
"$out/normal" > "$out/normal.log"
cmp normal.log "$out/normal.log"
python3 -B characters.py > "$out/characters.log"
cmp characters.log "$out/characters.log"
python3 -IB low.py > "$out/low.log"
cmp low.log "$out/low.log"
printf 'transverse tests, low polarizations and characters verified\n'
