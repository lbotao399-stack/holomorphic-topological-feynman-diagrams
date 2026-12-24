# Explicit positive large-center region for both original physical DD tent labels

Keep exactly the two original fully uncut named DD labels and original physical tents. For each, in the same positive orientation its signed absolute-ratio density f_±(w), w=|x1/x0|, obeys a pointwise strict lower
   f_±(w)>1/(250 w³) for every w≥10
before multiplication by the exterior mass. Consequently an explicit, though conservative, sufficient large-displacement regime is
   |ξ| ≥ max(10 A, 20 L, L²/A).
With d=L/A and a=|ξ|/L, the physically normalized amplitude in this regime obeys
   K_±(L,ξ)> 1/[9600000 d²(a+1)³].
This quantifies the separate far positive region. The intermediate values not covered by this region or the small displacement certificate remain unresolved; no first crossover is inferred.

## Uniform physical-ratio comparison rather than endpoint extrapolation

Set r=1/w≤1/10. At a mixed native shape put d_g=√(Var x/Var y)≤1, q=d_g c, c=|1−2y|, with ell=l Var x. The reciprocal standardized angle is r d_g. The exact positive folded bare density, multiplied by w³, equals 4q√(1−q²)d_g²/[π D(r d_g)]; the corresponding Wick density carries 16ell q(1−q²)^(3/2)d_g²[1+(rd_g)²]/[π D(rd_g)²], where D(v)=(1+v²)^2−4q²v². Upper-bound the denominators using D(v)≥(1−r²)². For the two ear terms after positive precision interpolation, the smaller residual width uses a Gamma ear parameter ≥1 as in the previous inverse certificates, and the other uses parameter ≥[(1−r)/(1+r)]². For a≤1, F_m(a)≤a^(−1/2)F_m(1) by the defining positive Gamma expectation; monotonicity then bounds the sum of both ears by 2F_m(1)/(1−r), for shape 2 (bare) or 3 (Wick). Therefore adverse mixed bounds for w³ f(w) use exactly the previously directed moments K*c*d_g³ and K*ell*c*d_g³ with bare factor (8F_2(1)/π)/[(1−r)(1−r²)^2] and Wick factor (32F_3(1)/π)(1+r²)/[(1−r)(1−r²)^4]. Their covariance halves are opposite between the two labels. Replace r by 1/10 only in these increasing upper factors and use π>25/8.

For active, standardized d_g=1, paired h native law is (5/24)q dq and physical reciprocal precisions in x satisfy k≤(1+h)(1+r)^2. Thus both smaller and larger ear arguments have dimensionless Gamma parameter ≤[(1+r)/(1−r)]². For a≥1, F_2(a)≥a^(−1/2)F_2(1). Combine with D(r)≤(1+r²)^2 to get the uniform active lower
  w³ f_E(w) ≥ (40/693)(1−r)/[(1+r)(1+r²)^2].
Use r=1/10 for a lower. Exact arithmetic then gives the normalized active-minus-two-adverse bounds >.0055226 (minus) and >.0079889 (plus), both >1/250. No numerical far asymptotic approximation is used.

## Explicit center threshold

By previous physical reflection, use h_a(u)=[e^(−(u−a)^2)+e^(−(u+a)^2)]/2 at u=wx/d and the exterior density (24/5)p(x), x=|x0|/A∈[0,1/2]. On the positive ratio window x∈[1/8,1/4] and u∈[a,a+1], the assumption a≥10/d ensures w≥10. Use p(x)≥3/8, x²≥1/64, and h_a(u)>1/6 (since e<3). With w→u Jacobian, the positive normalized contribution is > c0 d^−2(a+1)^−3 with c0=1/500000. All other w≥10 contributions are nonnegative. For possible adverse ratios w<10, one has u≤5/d≤a/2, hence h_a(u)≤e^(−a²/4). Total variation of the normalized signed ratio measure is <1, so the adverse contribution is bounded by e^(−a²/4).

If additionally a≥20 and a≥d, use (a+1)^3 d²≤8 a⁵ and e^(−a²/4)≤12! 4^12/a^24. The exact integer inequality 20^19>2·500000·8·12!·4^12 gives that the adverse contribution is less than half the positive lower. The sufficient assumptions on a translate to |ξ|≥max(10A,20L,L²/A). Finally multiply the retained lower 1/[10^6 d²(a+1)^3] by the physical exterior mass 5/48.


[Exact directed replay](DD_ORIGINAL_TENTS_EXPLICIT_FAR_SHIFT_REGION_REPLAY.js).
