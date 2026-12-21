# Exact global uniform sign threshold equals the unique extreme-asymmetry root

For the fixed physical H2 wheel projection S_+⊗A_−, retain equal fused bare rates p=q=b, inner split-spoke total 2, short rim pinned 1, and otherwise arbitrary positive outer rates t,c. Write K for the fully middle- and split-integrated stripped kernel. Then
    K(b,t,c)<0 for every positive t,c if and only if 0<b<=b_infty,
where b_infty is the unique simple extreme-asymmetry limit root, exactly characterized by its two-radical equation and isolated by
    22461/8192 < b_infty < 89845/32768.
Positivity does occur at some finite rates for each b>b_infty, while some other shapes (e.g. t=c=1) remain negative. At b=b_infty itself the kernel is still strictly negative at every **finite positive** outer-rate pair; the normalized extreme-asymmetry boundary is the first zero. The result is a global statement in this fixed equal-fused three-parameter slice, not the full graph projective period, variable split total, or unequal fused rates.

## Exact finite cover of the previously open compact complement

Use I=[137/50,89845/32768]. The monomial-dominance certificate in ht-contact-H2-wheel-near-threshold-complement-monomial-dominance-2026-12-21.md proves K<0 for every b∈I whenever min(t,c)>=1/160 or max(t,c)<=1536. It reuses the last exact split integration-by-parts correction and pairs its only 16 positive mixed basis rows with distinct strictly negative adjacent-power donors. Exact rational maximum ratios are smaller than the thresholds used. This is a structural polynomial certificate, not a numerical compact sampling argument. Therefore only outer pairs with smaller rate <1/160 and larger rate >1536 could still require examination.

## Enlarged corner certificate closes the overlap

By reflection assume the smaller rate is t and write v=1/c. For the normalized kernel Q=c K, reuse the exact two derivative numerators W_t,W_v of Q after clearing their positive denominators. The earlier absolute-tail corner bound was conservative. A sharper certificate on the whole b interval I gives both derivatives strictly negative for
    0<=t<=1/16,    0<=v<=1/64.
In each polynomial W_s, for every low total power i+j<=5 of t^i v^j, convert the corresponding coefficient polynomial in u=y² and b to its exact tensor Bernstein basis on [0,1]×I. The constant coefficient is kept with its negative sign; for nonconstant low powers keep only the positive part of each Bernstein component, since dropping negative coefficients only enlarges the upper bound. Multiply each of those positive parts by (1/16)^i(1/64)^j. For the high total powers i+j>=6, use the exact ordinary coefficient l1 bound termwise evaluated at b<=89845/32768, u<=1 and the same nonnegative t,v bounds. Add this rational high-order remainder to each component. In both derivative polynomials **every resulting upper coefficient is strictly negative**. The replay uses the full four-variable derivative polynomials (275412 and 277009 terms); it does not extrapolate the limiting derivatives. Thus Q(b,t,v)<Q(b,0,0)=L(b) throughout the positive finite corner rectangle, strictly at all finite positive t and v.

Every shape left by the complement certificate satisfies t<1/160<1/16 and v<1/1536<1/64, after the reflected relabeling if needed. Consequently for b≤b_infty all these remaining shapes also have strictly negative K, since the exact boundary function has L(b)≤0. The prior b≤137/50 certificate covers all smaller b. This completes the global sign exclusion in the stated slice with an exact finite overlap, using no additive gap estimate or assumption that a compact remainder has one sign.

Finally for any fixed b>b_infty, the exact boundary proof shows L(b)>0, by its single simple root and strict positive endpoint-side sign. Analytic joint convergence of cK at t=0,v=0 gives finite positive outer-rate examples with K>0. Thus the equivalence and exact worst-case threshold follow, not only a lower bound close to the limit.

Exact supporting replays:
* ht-contact-H2-wheel-wide-anisotropic-corner-exclusion-exact-replay-2026-12-21.py
* ht-contact-H2-wheel-near-threshold-complement-monomial-dominance-replay-2026-12-21.py
* ht-contact-H2-wheel-uniform-negativity-through-137-over-50-exact-ibp-replay-2026-12-21.py
* ht-contact-H2-wheel-exact-asymptotic-common-fused-critical-value-replay-2026-12-21.py
The local exact residue obstruction to a *single* closed-corner rational IBP certificate is consistent with this proof: the corner uses the signed derivative comparison to the integrated L(b), while rational pointwise IBP is used only on the finite complement.
