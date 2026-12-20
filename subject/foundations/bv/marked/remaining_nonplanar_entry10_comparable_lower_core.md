# Lower comparable core: both radial orientations

For max(R) in [2,5/2] and min(r) in [3/2,2], both angular spheres are full
and the tile is disjoint from every previous certificate apart from shared null boundaries. It is the missing lower half of the deterministic core
tile with maximum in [2,3] and minimum in [3/2,2].

Retain angular degree 22. The optimized rational ellipse proof and
tail-only checker give absolute angular tails below 8.484191335785708e−6
for larger physical u and 2.256209036814696e−6 for larger physical v.
On each fixed 8x8 radial cell, minimize the separate rational per-term
tail bound over the available ellipse parameters j/16. The proof is
the same operator-norm bound used for the upper comparable core; the
minimum now uses an admissible cell-local lower bound on |b| from the
real part of b² and a rational integer square root.

Using outward 64-significand-bit arithmetic and rational-bracketed,
28-node Gauss, the evaluated degree-22 prefixes are
[1.7414123273956502e−5,6.191130833186091e−5] for larger u and
[1.5791935985499143e−5,7.421053574148856e−5] for larger v.
The first run used rational numerator/denominator conversions enclosed
by four local spacings on each side; the independent cold guarded replay adds
direct exact-ratio assertions for every such conversion and requires
NumPy longdouble with at least 63 explicit mantissa bits.
The summation error for each local positive or signed quadrature vector
is enlarged by 2^-57 times the absolute sum (at most 28 entries in either tensor-axis sum; the tensor is not summed in one 784-entry dot); final
binary64 endpoints of each term are widened once before math.fsum and
the accumulated interval is widened again. Exact monomial Cauchy
remainder is carried separately.

Outward full rectangles:
larger u [0.00000892993193817079,0.0000703954996676467],
larger v [0.0000135357269486844,0.0000764667447783033].
Sum [0.0000224656588868551,0.0001468622444459501].
Adding these to the earlier disjoint aggregate gives reported conservative
subtotal [0.00019117844,0.00084415811]. This is not the global sign.

Companion replay:
[`remaining_nonplanar_entry10_comparable_lower_core.py`](remaining_nonplanar_entry10_comparable_lower_core.py)
with arguments `22 28 u` and `22 28 v`. A separate addition-theorem
recurrence prototype is independent of these direct expanded-prefix bounds
and is not needed to infer the intervals above.
