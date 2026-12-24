# Fixed mixed K5 B64 micro-cluster: exact same-support lower replacement

Canonical real 2244343341, ordinary xy/xu and half yu, true positive
modezero after its exact positive beta representation. Compare to
the protected B64 *lower* only, not the independent theta16 upper.
The method scales the exact one-triple parent/child experiment; it is
still deliberately bounded rather than a new global contraction.

On each signed rational t,v square the original parent leaves
are labelled by a,b in [0,64), boundaries ((a−32)/32,(a+1−32)/32)
and similarly for b. Chosen rectangular blocks of eight consecutive
indices on each axis are:
  x: a=30..37, b=39..46
  y: a=26..33, b=17..24
  u: a=52..59, b=28..35.
These define one Cartesian product of three actual chart rectangles,
with precisely 64 original leaves/site and 262144 old triples.
Every child is a half subdivision in both site variables:
256 children/site. Parent side args 64 12 1 0 2 and child args
128 6 1 0 2 keep the same N=768 microgrid and 9216 microcells/site.
This is exact support equality; boundary overlaps have measure zero.
The cluster contains the earlier one-triple test and replaces it,
never adds its gain twice.

The selector pins the genuine B64 cjs, changing only the three
finite site selection loops, instrumentation, and the safety check
to permit the 128 coordinate labels for fixed small selection with
refine=0. The source's analytical per-site, moment, elliptic and
positive variance inequalities and the native helper remain unchanged.
A run with native helper computes a subset of exact existing rows,
not a masked global integral. Use same verified native helper
ht_mixed_K5_positive_vectorized_rectangular_rows_B68_20261221.cpp,
SHA ec100dec26d2a1d647ac3b6bf5d5f88129817971fb36da3aaf2c3e601a4992ab
build g++ -O3 -std=c++17 -march=native -fno-fast-math.

    b=ht_mixed_K5_B64_owned_cluster8_select_20261221
    python3 "$b.py" "$b.cjs"
    export TMPDIR=/absolute/writable/disk
    export K5_DOT_HELPER=/absolute/path/to/built/helper
    python3 ht_mixed_K5_streamed_process_memory_v2_20261221.py 300000       timeout 30 nice -n 12 node "$b.cjs" 64 12 1 0 2       > "$b.parent.json" 2>"$b.parent.log"
    python3 ht_mixed_K5_streamed_process_memory_v2_20261221.py 300000       timeout 30 nice -n 12 node "$b.cjs" 128 6 1 0 2       > "$b.child.json" 2>"$b.child.log"
    python3 ht_mixed_K5_B64_owned_cluster8_exact_gain_20261221.py

Checker parses all three parent 64×64 positive pair matrices,
converts precise binary64 values to dyadic integers with denominator
2^120, accumulates the undiscounted old full cluster contraction
exactly, and divides by 32. That number caps the **old credited
lower**, not the exact physical cluster period. The full B64 lower
is at most the sum of its undiscounted exact lower charges (global
rounding only decreases). Removing the exact old cluster charge
therefore leaves a proved lower on the undiscounted remaining
charges. Add the new descendant directed lower, preserving same
normalization, entire unaffected B64 and all separately verified
higher mode indices. This proves gain without subtraction of two
rounded physical lower results or a required cold duplicate of B64.

Parent serial guarded EXIT0, 1.760s, 89664 KiB sampled aggregate.
Child serial guarded EXIT0, 3.036s, 167276 KiB sampled aggregate.
Old exact cluster upper credit about 3.55422851359152e−8 raw.
Child directed lower 3.5555335969552154e−8 raw. Exact positive
raw gain 1.3050833566789998e−11, scaled physical >1.86038e−8.
Recombine against old B64 raw floor, not previous sparse pilot:
new outward raw 0.0007199839394484807667899, independently rounded
strict P+Q >19.79223737612036. Upper and analytic base are unchanged.
No inferential estimate for any other cluster or new global rate.

Cold artifact SHA256:
  generator 3be21c751bf5b75ff16888ea67bd976c38db8363f25d67373505a2d8d18b6d3c
  exact generated CJS f149fc884e44f51d8a0a7b0708d91dfcd2d1a1524e5ad0e22ec7a64333441299
  parent JSON 842d36059342107c47533966e8631e21b189e3827a8e48d8b49a3def7a91fd6b
  child JSON 6c8e54a9d977881a95311e5e77cd3ed2f2578e0b03f446afc43ecec2c56ba586
  parent log 0dd2a5b8521cb3e0cbce45c9467709f0be08872a31ab62b15e187fcd9c40dc0d
  child log 965c4b1f109653ec864014e77a2e5a203c7ef125fb68b21ae0e9af94dc8af3fc
  exact checker be156acfbc59dd1dcf5058b1279de78f3518b70e7d29cbfe1c50ccca952e6347.

A fresh independent helper build reproduced the generated selector hash, both parent and child numerical runs, and the full Fraction gain and recomposition. The strict improvement is small and is not extrapolated to any untested support.
