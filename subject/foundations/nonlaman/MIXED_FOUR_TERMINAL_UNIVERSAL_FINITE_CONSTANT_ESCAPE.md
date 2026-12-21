# Uniform physical root escape along both finite constant-channel curves

For the actual separated four-terminal middle matched H and every finite separated pin with C=0, there is exactly one possible escaping real root near that pin. In a neighborhood of each such point and sufficiently far on the negative real phase axis there is exactly one simple real zero when C>0, and none when C≤0. No zero escapes on the positive side. The conclusion is uniform on any compact portion of either finite constant curve. It does not count finite-phase roots along a constant curve, which may have independent saddle events.

Write b=b_original/a, t=b_original/c_original, L0=b(1+t)/(b−t), and choose the previous normalized mathcalH=π^-1 times the source distribution Laplace transform. C denotes its actual negative phase finite-part constant, i.e. lim_(s→∞) s mathcalH(−s). Define
K=b²(1−t)/(3√π√L0)>0,
q=(b+1)t/[b(1+t)],
g1=(12b²t²−7b²t−6b²−21bt²+21b+6t²+7t−12)/(4b(b−1)(t−1)(t+1)).
On the C>0 side let ξ_esc denote the unique far-left zero. Then the subleading escape law is
|ξ_esc| = (K/C)² + g1 + O(C²).
Both K and g1 on the right are evaluated at the **actual moving pin**. This distinction matters for the bounded correction. The formula is invariant under multiplication of the source by a positive pin-dependent scalar.

## Local density, exact prefactor, and spectrum of escape scales

With u the pushed phase variable, the regular interior ρ derivative is Z/[96(b−1)(u−1)^3((b+1)tu−bt−b)^2Y]. The constant term Z(0)=32b⁴(b−1)(1−t)(1+t)^2 is strictly positive. Strip the denominator at u=0, including Y=√[u(1−u)L], to get
ρ'(u)=−d u^(-1/2)[1+g1 u+O(u²)],  d=b²(1−t)/(3√L0).
Indeed g1=Z_u(0)/Z(0)+7/2+5q/2, since the denominator's reduced u factors are (1−u)^(7/2)(1−qu)^(5/2). The exact rectangular symbolic replay gives the displayed polynomial ratio. This formula also checks the a=1,b=7/5,t=0 corner coefficient K=49/(75√π) and gives g1 there equal to −141/56. In this normalization K/(1−t)=b²/(3√π√L0) is the direct exact value. It agrees with the earlier bracket form containing `(b−t)/(2b(1+t))`, since `L0=b(1+t)/(b−t)`, and with the previously reported corner values.

Integrating from the left endpoint gives ρ(u)=ρ(0)−2d√u−(2/3)d g1 u^(3/2)+O(u^(5/2)), with C=ρ(0)/π. Put y=s^(-1/2), Φ(b,t,y)=s mathcalH(b,t,−s). A fixed smooth cutoff of the density near u=0 and the exact gamma integrals give
Φ = C − K y − (K g1/2)y³ + O(y⁵).
The complementary distribution primitives have uniformly bounded proper norms on the support away from zero for any compact separated pin set; applying their finitely many derivatives to the cutoff exponential costs a bounded power of s times exp(−δ s), hence is smaller than any power of y. Taylor remainders in the left analytic factor are uniform and can be differentiated in pins and any fixed number of y derivatives, by inserting the corresponding extra powers of u into the elementary Laplace integrals. In particular ∂yΦ=−K+O(y²) and ∂tΦ=C_t+O(y) there. The right positive-phase top term is strictly negative, nonzero and uniform on compact separated pin sets by the exact j=3 corner, so no far-right zeros can escape.

Thus choose y0 uniformly small with ∂yΦ<0 on [0,y0]. At C=0, Φ(y0)<0; it stays negative for pins sufficiently close, whereas Φ(0)=C exactly. This proves the unique simple crossing in the physical y>0 direction iff C>0. Inverting the expansion gives y=C/K−(g1/2)(C/K)^3+O(C^5), hence the displayed subleading correction in |ξ|. Only one-sided smoothness in y at the compactified boundary is needed; this is not a claim that the Watson series converges there.

## Both constant curves are transverse in the compactified physical phase

The established constant classification has a unique simple lower curve t_l(b) for 1<b<7/5 with C_t>0, and a unique simple upper curve t_u(b) for b>b_C with C_t<0. On them the exact Jacobian of the compactified source includes ∂yΦ=−K<0 and ∂tΦ=C_t≠0. At fixed b, with δ=t−t_l or δ=t−t_u respectively and taken from the C>0 side,
δ²|ξ_esc| → [K(b,t_cross)/C_t(b,t_cross)]²,
and ∂t ξ_esc ∼ 2 K² C_t/C³. Thus the root enters from negative infinity moving right on increasing t at the lower curve, and leaves toward negative infinity moving left on increasing t at the upper curve. This holds at **every finite separated point** of both curves, not just near b=7/5 or near collision. Joint scaling at b→1, t→1, or b→∞ requires separate estimates and is not implied by uniformity on compact points.
