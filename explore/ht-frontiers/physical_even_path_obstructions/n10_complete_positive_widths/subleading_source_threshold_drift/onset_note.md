# Explicit sufficient count for complete physical phase and both boundary drifts

For every integer r ≥ 2^54, the physical all-positive-g source phase
with ξ=0 excluded holds and both boundary thresholds are strictly
monotone as functions of graph count r. The first boundary g_min
increases toward its limit; the second g_crit decreases. A comparison
failure in this particular certificate at 2^53 does not exclude any
smaller true onset. This is a conservative sufficient bound.

Use t=1/r, y=1/g and z in raw units. The positive overall scale 10^28
and normalization Q=-F are as in the compact coefficient majorants.
Let c_k(t)=A_k+t S_k+e_k(t) be the unheated normalized coefficients.
The directed leading intervals give A_k and the signed drift coefficients
B_k give S_k=B_k-k(k-1)A_k/12. S_7=0 exactly; no independent subtraction
error is charged at this coefficient. On 0≤t≤t0=1/512 the inherited
compact theorem establishes |e_k(t)|≤t² V_k.

The derivative estimate |e'_k(t)|≤7t V_k uses more than the sup
estimate alone: the compact proof controls the absolute power-series
coefficients after subtracting constant and linear terms. In detail
each old Beta sector is t^E times a product of linear factors with
constant one. Its coefficientwise absolute tail at t0 is bounded by
the product of absolute factors times the sum of pairwise absolute
shift products (E=0), the sum of absolute shifts (E=1), or t0^(E−2)
(E≥2). Thus sum_{j≥2}|[t^j]e_k| t0^(j−2)≤V_k in the inherited interval.
Every e_k is a polynomial of degree at most seven. For each j≥2,
j t^(j−1)≤7t·t0^(j−2). The signed sector cancellations are used to
give the exact polynomial degree/shape, not to shrink this inherited
absolute higher coefficient majorant.

At the physical boundary the exact cube moments are
M_k(t)=E(1+X_centered)^k for integral graph counts; the nonzero
centered moments through degree seven are
  μ_0=1, μ_2=t/6, μ_4=t²/12−t³/60, μ_6=5t³/72−t⁴/24+t⁵/126.
This defines a polynomial extension for real t, not a noninteger-count
probability space. Write M=1+βt+U, β=k(k−1)/12. The kth boundary
coefficient remainder after removing A_k+tB_k is exactly
  A_k U + t S_k(M−1) + e_k M.
Use nonnegative absolute coefficient bounds for M, (M−1)/t, M',
U/t², U'/t on [0,t0], directly from the displayed finite moments. If
their respective bounds are m0,m1,mp,u2,up, the coefficient remainder
is bounded by t² H_k and its derivative by t D_k, with
  H_k=|A_k|u2+|S_k|m1+V_k m0,
  D_k=|A_k|up+|S_k|(m1+mp)+V_k(7m0+t0 mp).
No numerical derivative is used.

For all 0≤t≤2^-54 exact rational tests give c_0<0,
c_1,…,c_6>0, c_7<0, and strict positive unheated source polynomial on
[1,1.02]. The high derivative inequality using k c_k evaluated
after dividing by y^6 at y=3.5 is strictly negative. The two disjoint
boundary boxes [19/5000,41/10000] and [18/5,39/10] have
strict alternating endpoint signs; these statements are checked by
t|B(endpoint)|+t² sum H_k endpoint^k and the directed A values.
Physical M_k>0 and Descartes give exactly two simple positive boundary
roots. The inherited positive-source phase argument then applies: below
the lower y-box root the unheated central positivity guarantees an
interior positive value (the center shift stays in [1,1.02]); between
the roots the boundary value is positive; at and above the high root
the inherited high derivative criterion excludes any positive ξ root.
The original moment-ratio unimodality proof applies for integers
r≥27, and all conditions here are stronger than its prerequisites.
In particular excluding ξ=0 fixes the count at transition values.

For monotonicity at both boundaries, the polynomial boundary derivative
in t is B(y)+O(t), with explicit error ≤t sum D_k y^k. Positive
Bernstein lower bounds for B on the two entire boxes and the upper
error tests give, respectively, >4.6677e−5 versus <1.2594e−5 and
>75019 versus <52080. Thus the actual t derivative is strictly
positive in both boxes. The signs of the y derivative at the two
simple boundary roots are respectively positive and negative, by
the endpoint crossing directions. The implicit g(t)=1/y(t) derivative
is ∂_t(boundary)/(y²∂_y(boundary)); its signs are respectively
positive and negative. Since t=1/r decreases, g_crit falls and
g_min rises. These derivative-sign statements apply throughout the
declared continuous polynomial extension, so they also imply strict
monotonicity on the physical integer subsequence.

Exact replay (no graph grids, cache, or library external to Python):
  python onset.py --drift-checker check_drift_roots.py \
    --leading LIMITING_PACKET/limiting_descartes.py \
    --receipts tensors --refined refined --majorants onset_majorants.json

The V vector and t0 are copied from the frozen compact phase majorant
receipt, not recomputed by this last checker. For an independent
closed verification, run that packet's compact geometric majorant
proof to recover V before using this replay.
