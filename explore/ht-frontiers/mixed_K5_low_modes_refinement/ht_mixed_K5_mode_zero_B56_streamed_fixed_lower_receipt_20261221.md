# Cold streamed B56 pure mode-zero lower raises the physical fixed endpoint

Corrected canonical actual real fixed mixed K5 2244343341,
ordinary xy/xu and half yu. No spare-cutoff deformation,
new spatial tail addend, or upper endpoint change.

Method proof ht_mixed_K5_mode_zero_B56_streamed_method_20261221.md
SHA ac158aa414be5f94c70e6b297201f2ef6304598e2c8fd6af31e7c2bcf9989f93.
Node source ht_mixed_K5_mode_zero_B56_streamed_20261221.cjs
SHA d4aac2044fd46dd07107e41e2437ea3afac1d8b5a67b258a4e4e36c64b81218e.
C++ helper ht_mixed_K5_positive_vectorized_rectangular_dot_B56_20261221.cpp
SHA d7b5227b8fa205f525f0f7ed66276903b26adb7abbf3021a162e599d775fb497.
Build g++ -O3 -std=c++17 -march=native -fno-fast-math.
Put its absolute binary path in K5_DOT_HELPER. Then run:
  node --max-old-space-size=128 --expose-gc \
     ht_mixed_K5_mode_zero_B56_streamed_20261221.cjs 56 12 1 0 2

Cold EXIT0, 168.360s from the executable, with 451,584 directed
microcells per site and 3136 leaves per site. Printed mode0
.0007191523961848919. Use .0007191523961848918 as positive
normalized lower. Program field lower=19.777240252651406
includes the analytic base and **only** mode0; it is not the
full accepted endpoint.

Node self resource receipt immediately before synchronous
helper: RSS 335,540,224 bytes, heapTotal 37,810,176,
heapUsed 19,404,544, arrayBuffers 236,178,875. The initial
process-tree monitor in this execution printed zeros because the
sandbox disallowed its proc task-children path. Those zeros
are not measurements of total or peak. The method note gives
static memory counts: during helper four dense child arrays
total 314,703,872 bytes plus a working row, and three Node
arrays are already present in the measured parent RSS.
The valid optional v2 monitor uses proc PPid scan, SHA
03f0a05c5a657b8eb2a97aacc7e8baa8b7cf93f668eb664ae11509ace478366f.
It was not used for the first large cold run. A second full cold run used the v2 monitor and reproduced the identical directed value: 182.159 seconds, sampled peak summed tree RSS 637,648 KiB, two visible processes, exit 0. This is sampled RSS, not a continuous high-water claim.

## Exact new real lower on same global scalar

Replace (do not add to) the entire earlier B52 mode0,
discarding all three sparse/Stieltjes mode-zero supplements
which belong to that old grid. Keep already certified
positive modes 1–11 as additively disjoint, and exactly
one analytic base. Use
  python3 ../mixed_K5_matched_spare_enclosure/ht_mixed_K5_modes_8plus_exact_recomposition_20261221.py \
       .0007191523961848918
SHA 8040d99252dabfc3f8c9c9db6c7ce2ac37638b193729ff2cc929590589f6712d.
Its one-argument mode replaces the entire previous mode0 and
only inserts modes 1–11 plus the base; it explicitly discards
B52-only bank improvements. The exact scaled 1e14 floor
printed on line "new scaled 1e14" is 1979105201787774.
The preceding output named "previous scaled" in this usage
is the B56+1–7 intermediate, not the old archived endpoint.
Thus the new lower is
\[
                    P+Q>19.79105201787774 .
\]
Relative to the previous certified 19.79026103403686
with mode0 B52 and modes1–11, the directed endpoint gain
is .00079098384088. This is a genuine whole positive
mode-zero recalculation; no gain is inferred from mesh
extrapolation and no upper annotation is changed.
