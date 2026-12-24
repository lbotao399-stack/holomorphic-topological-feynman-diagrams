# Noncancellation on a practical real shape interval

For the actual same-point split endpoint H_a and independently computed finite tangent trace B(a) on a=u+i, the coefficient F_end(a)+B(a) is nonzero at every real
−0.006 ≤ u ≤ +0.0041.
In fact its component parallel to B(a) is strictly positive. After multiplying by the nonzero exact outer L₀(a), its component parallel to L₀(a)B(a) is strictly positive. This is an explicit coefficient-level statement. Using a test across the entire interval in the ε-asymptotic still requires verifying that the earlier prescribed local matching theorem covers that test support. No equivalence with a different transverse prescription or full outer complex contour is asserted.

## Short order-five source proof

Use u=2v and compute only Taylor order ≤5 of the normalized lower source via sparse Horner in Gaussian integer jets. For a, 2b and the real-linear star coefficient f=ab−b, all jet coefficients are explicit: with c=1−i, the geometric series uses (−c v)^j. The star jet is f_j times the fixed real coefficient polynomial plus a_j times the fixed imaginary coefficient polynomial. No broad degree-15 four-variable polynomial compilation was run. The order 0,1,2 Gaussian integer artifacts are *byte-for-byte* checked against the previously independent lower center, first and second source files: SHAs 1a8231b5af8473a04f43aa63892391b33f9e6472bfae4d60571de35c8ebf7833, ecc5feb30778c9eb3f9c0389e60672e33e8d04039ae665035bff5d459814ba33, 16f7600eff9f6ec244fc9898191a43c370dfc179c544109d436e90bd5357e546. Each order has 903 sparse terms and exact normal degree≥10. The bundled plain TSV stores three complex components for v-orders 3,4,5, after multiplying each by 400^(5-k). Header is denominator 64·400^5, so those components are precisely the physical u-order coefficients weighted by h^k at h=1/200. The shared file ht-h2-endpoint-lower-truncated-345-20261221.tsv has SHA256 b65b0f134a90090e998ced2fa57cf86cf8c029cfb7ccfa04405bbd06e9a7d6b5.

Thus one may compile and bound the aggregate lower orders 3,4,5 without claiming their signs or cancellation. Transfer the three complex components simultaneously through the normalized lower-sector Bernstein split. On each cell, the nonnegative coefficient envelope is the sum, across the three components, of the rigorous norm (12 max+5 min)/12 applied to their real/imaginary pairs. This is valid by convexity and triangle inequality. The off-core physical weighted rim check requires each zero S^5 coefficient to match zero in all components. The inherited frozen star geometry, geometry weights and both complement halves remain unchanged. No omitted cells.
- Lower core depth 8: sum of four upward ceilings 105297036 in units 10^-12, no rims.
- Lower off-core depth 9: sum of four upward ceilings 17149143383 in units 10^-12, including 36 weighted-rim cells.
The total mid-order lower bound is 17254440419/10^12 at h=1/200. At radius t≤h it rescales by (t/h)^3; at t≥h it rescales by (t/h)^5, because it comprises exactly orders 3,4,5 in an absolute sum. The one-core source compilation plus both directed replays completed in one capped 23.96 s command.

## Full variation, including all infinite Taylor orders

Let G(t) bound the whole frozen numerator difference for |u|≤t. Combine the preceding mid-order lower term with independently verified whole first and second bounds (100582749236449/10^12)t and (1695772271728239/10^12)t²; add upper raw bound (60502888718/10^8)T_3(t) and aggregate lower raw bound (933127526016359/10^8)T_6(t). T_K is the exact positive Taylor tail of M(t)=(1−t)^−9[1+5t/3+(3/4)t²/(1−3t/4)]^8. The companion positive-raw packet proves both raw geometric and all-order coefficientwise majorants; it restores lower-core order ten by exact integrated second radial derivative before absolute bounds. At t=.005, G(t)<.733964. For larger/smaller t evaluate the same positive rational tails exactly, not a Cauchy estimate. Beyond five no signed source coefficient was compiled.

At negative u∈[−t,0], the true star transport has smallest singular value ≥1−t², so ∫|H_a|≤(9.506936726019+G(t))/(1−t²)^11, using the prior full center certificate. Moreover |B(a)|≥.999|B(i)| on the negative interval by the exact cubic g formula (Re g≤−36, Im g≥144.9, |C|≤sqrt2 and |a|≥1). Compare to |B(i)|/(2π/1287)>4737161/448000. At t=.006 the strict normalized gap is >.0126 by exact rational arithmetic.

At positive u∈[0,t], smallest singular value ≥1−t−2t² (sqrt(1−2u)≥1−u−u² for u≤.01, plus rank-one remainder ≤u²). In the B formula use Re g≤−(36−73t−99t³), Im g≥145, |C|²≤2+2t+t², |a|≥1. For t=.0041 the squared relative lower bound exceeds (.997)^2, so the normalized gap over (9.506936726019+G(t))/(1−t−2t²)^11 is >.0293. In both cases |F_end(a)|<|B(a)| suffices; this was proven with absolute value and requires no correspondence of the moving principal-cut sides.


## Reproduce from the checked-in compact source

Use the [canonical exact source TSV](../ht-h2-wheel-endpoint-stable-marginal/source_rows.tsv) and the [centered full-domain certificate](../ht-h2-unsubtracted-second-coefficient/README.md). The setup below regenerates all evaluated Taylor arrays. It does not require a high-degree symbolic parameter polynomial or any external raw lattice.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
K=../ht-h2-wheel-endpoint-stable-marginal/source_rows.tsv
for side in lower upper; do
  python3 compile2.py "$K" "$side" "$side-0.tsv" "$side-1.tsv" "$side-2.tsv"
done
python3 compile345.py "$K" low345.tsv lower-0.tsv lower-1.tsv lower-2.tsv
python3 linear_upper.py upper-1.tsv 12
python3 linear_core.py lower-1.tsv 11
python3 linear_off.py lower-1.tsv 9 700
python3 quadratic_upper.py upper-2.tsv 12
python3 quadratic_core.py lower-2.tsv 11
python3 quadratic_off.py lower-2.tsv 9 100
python3 mid_orders.py low345.tsv core 8
python3 mid_orders.py low345.tsv off 9
python3 raw_upper.py "$K" 16
python3 raw_lower.py "$K" core 6
python3 raw_lower.py "$K" off 6
python3 sided_arithmetic.py "$K"
~~~

The archived lower and upper arrays through order two and the packed lower 3–5 block were independently reproduced byte-for-byte. All six first/second-order bounds, both intermediate-order bounds, the positive raw norm bounds and the exact final sided inequalities independently passed. Complete chart weights and both rim contributions are retained. Use standard Python with NumPy or SymPy as imported by the scripts. The [positive raw resummation proof](RAW_REMAINDER.md) explains why every uncomputed higher source order is included.
