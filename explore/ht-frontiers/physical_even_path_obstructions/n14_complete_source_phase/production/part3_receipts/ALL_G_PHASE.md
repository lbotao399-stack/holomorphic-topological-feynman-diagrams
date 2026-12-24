# Complete positive-source phase of the definite fourteen-loop HT graph

This is the actual signed graph in the same strict return family, now with six added paths (r=3). The seventeen retained Schwinger widths are integrated over their full positive axes, with the old held widths and the gauge width prescribed. With w=ξ/3, y=1/g₀, and X=(U₁+⋯+U₆)/3 for independent unit uniforms, the complete result after stripping its known nonzero common factors is A(w,y)=E[P(w+yX)], where P is the degree-seven pure source polynomial. This is a fixed external source direction, not a statement about all directions, arbitrary graph families, or the physical spectrum.

There are exactly two positive boundary roots of B(y)=A(0,y). Exact outward brackets are
```
0.0023046573 < y_low  < 0.0023278197
6.4861762203 < y_high < 7.0266909053
```
The number of strictly positive source zeros is **two** for 0<y<y_low, **one** for y_low≤y<y_high, and **zero** for y≥y_high. Every counted root is simple. Each present branch increases strictly as a function of g₀. At g₀=1 the unique positive raw root lies in (21.9322,23.1454). Both entries through source zero are transverse; there is no positive-source fold.

## Coefficients and exact checks

The 10,000 old-width raw nodes in 625 closed tiles yield four exact low-channel tensors. Both-prime independent off-grid checks pass for every low channel, and the original fixed-source identity closes coefficient by coefficient across all 83,521 aligned terms including the pinned high channels. Their four directed Schwinger contractions and Hermite interpolation for the four high channels give the frozen coefficient box in this directory. The original production naming includes `.json.envelope.json`; the acceptance checker was independently rerun with that exact filename, with no changes to a manifest or to any bound. The source-only audit packet does not store raw arrays. The exact gate replay uses the frozen box; it does not treat the sampled polynomial midpoint as evidence.

Let δ=0.0026071187, Y=6.2915909337. The gate replay verifies P'>0 on [0,3δ], P(0)<0<P(δ), positivity on [δ,8.2071941477], and a single simple sign reversal H on z≥δ: d[s⁷P(1/s)]/ds is positive for 0≤s≤1/8.2071941477 and P(8.8911269934)<0. Thus P>0 below H and P<0 above H on [δ,∞). The leading coefficient is strictly negative. B'>0 on [0,δ]; B crosses from negative to positive in the low bracket. A>0 uniformly on [0,δ]×[δ,Y]. For y≥Y and 0≤w≤δ, both A_w<0 and ∂_s[s⁷A(w,1/s)]>0 are verified after removal of positive powers; the latter gives the high boundary crossing and A_y<0 at any zero there. The independent unit-gauge replay uses only directed signs at exact rational endpoints.

## Cover the whole positive-source region

For each y, at a zero with w≥δ the support in z must straddle H. Use the previously certified strict translate-score monotonicity of the six-uniform density (linked from README). Differentiate the translated density in z and subtract from its score the score at H: multiplication by P gives a strictly negative integral. Thus each zero in w≥δ crosses strictly downward. Compact support and the density's endpoint vanishing justify the differentiation. The scale score is nondecreasing, strictly increasing beyond its first spline interval. A nonempty upper part of the support satisfies the strict score comparison to H, so A_y<0 as well at every such zero. These facts give at most one zero on [δ,∞), and one strictly above δ exactly when A(δ,y)>0, since A tends to −∞. If A(δ,y)=0, this is the sole zero in that region.

For y≤δ and w≤δ, the support z lies in [0,3δ], so A_w>0 and A_y>0. At w=δ, A>0 for these y. The low-w strip therefore contributes exactly one strictly positive crossing when B(y)<0, and none otherwise; the upper region always contributes one. From δ≤y≤Y, positivity of the entire low-w strip leaves just the upper root. For y≥Y, A strictly decreases on [0,δ]. If B≤0 there is no positive low-w root and A(δ,y)<0, hence no high-w root. If B>0, the sign at δ divides the possibilities: exactly one low root when negative, the connecting root at δ when zero, or exactly one high root when positive. This argument only needs the relaxed low-w bound and the translate score, not a high-y sign claim for each of the seven w coefficients. It also covers the equality cases without double counting and rules out an unobserved extra branch.

At the low root A_w,A_y>0, at each upper root A_w,A_y<0 (including the high-y strip by the reciprocal derivative). Implicit differentiation gives dw/dy<0 on both branches; since y=1/g₀, this is strict increase in g₀. The strict boundary derivative signs and nonzero A_w prove transversality at both entries.
