# Memory-streamed B56 pure mode-zero lower contraction: same directed arithmetic

Canonical physical fixed mixed K5 2244343341. Half edge is y-u.
Patches preserve the original verified B52 normalized Lorentz,
elliptic, Beta, conditional convexity and arithmetic inequalities.

New Node source ht_mixed_K5_mode_zero_B56_streamed_20261221.cjs,
SHA d4aac2044fd46dd07107e41e2437ea3afac1d8b5a67b258a4e4e36c64b81218e.
New helper ht_mixed_K5_positive_vectorized_rectangular_dot_B56_20261221.cpp,
SHA d7b5227b8fa205f525f0f7ed66276903b26adb7abbf3021a162e599d775fb497.
The helper differs by the upper accepted length guard 2800→3200
only. Input sizes multiply as size_t; the same normal positive
binary64 guards and K-dependent contraction discount remain.
Build helper g++ -O3 -std=c++17 -march=native -fno-fast-math.

## Exact per-row streaming and alias lifetimes

The previously preallocated \(q_{\max},c_{\min},c_{\max}\) and
half-beta arrays are replaced by the *same original* directed
geometry producer evaluated in the consumer pair row, with the
same independently normalized box endpoints. The row index h
counts the same (outer i, inner j) lexicographic order; division
by row length obtains its original site-box index. All integer
indices are <10 million, each nonintegral binary64 ratio is
separated from an integer by at least one over row length, much
larger than the unit in last place, and exact multiples divide
exactly. Thus no floating-data-dependent index alternate path
appears. Local caps and Beta corrections are the same binary64
numbers as if stored in Float64Array, which effects no extra
rounding for a JS Number. A geometry row is not evaluated when
one of its two moments has zero certified mass, exactly the rows
which contributed a zero term in the earlier source.

The completed M0[1] and M0[0] arrays are overwritten pointwise
with fx and w after no other use of their source entries remains.
Each output reads only its own still unchanged entry, then
uses exactly the old ordered directed multiply. M0[2] remains
untouched as gy. Exact file layout, positive helper validation
and final normalized spectral sum are identical to the prior
proof. The bounds B<=56, B*J<=672 and number of leaves<=3200
only extend resource guards; no partition/contraction formula
uses an old cap as an analytic constant.

Cold B16/J8 test on both original and streamed sources,
args 16 8 1 0 2, gave the identical unrounded mode
.0006793890818252536 and raw directed total
.0006793890818252529, both EXIT0. This is a repeatability control,
not a substitute for proof of the geometry and alias identities.

## Resource model and reproducible execution

For B56 without selected-site refinement, L=3136 and each dense
binary64 matrix has \(8L^2=78,675,968\) bytes. There are only
three large Node arrays in flight; geometry is computed one
pair at a time, and w and fx do not allocate replacement buffers.
The helper reads three dense vectors and creates one transpose.
Its four large matrices total 314,703,872 bytes; the extra
working row is 25,088 bytes. During the synchronous helper call
the Node dense arrays plus the helper dense arrays total
550,731,776 bytes. Old-space cap 128 MiB can be used; site cells
stream individual moments with bounded jets and no retained
per-microcell arrays. The standard Node/allocator overhead is
separate and can be measured, not equated to the exact array
sizes.

Run, with the just-compiled helper's absolute path:
  K5_DOT_HELPER=/path/helper node --max-old-space-size=128 --expose-gc \
    ht_mixed_K5_mode_zero_B56_streamed_20261221.cjs 56 12 1 0 2
For optional actual aggregate memory measurements, use
  python3 ht_mixed_K5_streamed_process_memory_v2_20261221.py 900000 \
    node --max-old-space-size=128 --expose-gc \
    ht_mixed_K5_mode_zero_B56_streamed_20261221.cjs 56 12 1 0 2
with the same K5_DOT_HELPER environment. The monitor is Linux
standard-library PPid scan SHA
03f0a05c5a657b8eb2a97aacc7e8baa8b7cf93f668eb664ae11509ace478366f;
it samples summed tree RSS and stops if above 900000 KiB; it does
not claim exact continuous-time high water. A prior draft that
attempted task children instead of PPid scan is not reliable
on the restricted scratch environment, and sparse zero RSS
prints from that draft must not be reported as measurements.

Recomposition replacing old B52 mode0 must discard its sparse
and Stieltjes mode-zero supplements, which cover the same
physical scalar. Accepted positive modes 1–11 are separately
disjoint and can be retained. Do not add the full B56 mode0
to any previous full mode-zero lower.
