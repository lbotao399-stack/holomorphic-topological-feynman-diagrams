# A finite separated pin sector with exactly three simple real H zeros

For the original signed source H of the actual separated middle matched coefficient, set b=b_original/a and t=b_original/c_original. **Every** pin in
7/5 ≤ b ≤ 1400001/10^6,   0<t≤10^(-6)
has exactly three **simple** real zeros. The box is genuinely finite and can be closed away from t=0, for example by additionally requiring t≥10^(-7). This is distinct from the previously certified one-, two-, and zero-root sectors. It shows the three-root bound from a single pushed-density sign change is attainable. It does not assert a global real-root count elsewhere in the ordered-pin domain.

## Lower count from alternating actual phase signs

The global finite-part classification gives C>0 at every finite pin in this box since 7/5≤b<b_C. The actual negative-phase Watson tail is H(−s)∼C/s>0 in positive normalization, and the positive phase tail is negative by the exact nonzero j=3 top corner. The independent exact finite-rectangle replay at two fixed phases gives
H_scaled(−4)<−0.025,   H_scaled(6)>20,
uniformly over the full b,t box. Here the scale is a single positive pin-dependent scalar independent of phase. The exact interval outputs render approximately (−.02603558,−.02592553) and (20.229,20.23236), respectively. The bounds come from rational parameter enclosures of the true normalized rectangular weights, binomial expansion through degree 12 for tiny q, and exponential expansion through degree 80, with absolute weighted geometric tails (also at negative ξ). Exact arcsine and v moments complete the calculation. Therefore the two tails and the two finite phase signs force three distinct real zeros.

## Upper count from a single exact density sign change

At (b,t)=(7/5,0), Y0=√[x(1−x)] and A=a0/x, a0=49/75 (the second coefficient d in the previous cusp formula vanishes). The signed pushed density satisfies the exact weighted formula
ρ0(x)Y0(x)(1−x)²/x = (540x³−1460x²+1309x−392)/300.
Its largest Bernstein coefficient across 16 equal panels is −1279/153600. In particular on x≥1/10 there is a negative margin greater than 832×10^(-6) for ρ0(x)Y0(x)(1−x)².

Use the same stable endpoint-split perturbation as in the explicit two-root sector. On x≤1/10, an exact tensor Bernstein test over the b,t,x box gives strictly positive Z, hence the pushed density is strictly decreasing there. On x≥1/10 define Bbar=(1−x)²B, removing the right endpoint pole before comparison. Rationally subtract the cusp values A0,Bbar0 at (7/5,0), and multiply each difference by its positive denominator. Tensor Bernstein proves both |A−A0|<10^(-4) and |Bbar−Bbar0|<10^(-4) throughout. Since L−1≤2t, |1/√L−1|≤t, |A0|<7, and |Bbar0|<12 (its coefficient absolute sum is 2917/300), the perturbed density times Y0(x)(1−x)² differs from its cusp value by less than
(π/2)107×10^(-6)+112×10^(-6)<281×10^(-6).
This is strictly below the negative cusp margin. Consequently the whole region x≥1/10 retains strictly negative density, with no boundary extrapolation.

Since ρ(0)=C>0 while ρ decreases strictly before x=1/10 and is negative there and afterward, the pushed density has exactly one sign change. The established endpoint distribution identity makes G'' for G=e^(−ξ)H the reweighted Laplace transform of the ordinary integrable density (1−x)^2ρ. Its single sign change implies at most one real G'' zero counted with multiplicity (multiply the transform by the exponential at that sign point and differentiate strictly negatively). Rolle twice therefore gives at most three real H zeros counted with multiplicity. With the three distinct zero intervals from the alternating signs, all three zeros are necessarily simple. This is an original-H result, not only an inflection result or a claim about h-monodromy.
