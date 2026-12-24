# Strict shifted-marker neighborhoods for both actual opposite DD labels

Use both original opposite-DD cores, original DD ears and N,N,D exterior tents, all native conductances, with calibrated active orientation as in OPPOSITE_DD_BOTH_LABELS_ALL_CENTERED.md. Write d=L/A>0, a=ξ/L, and b=|ξ|/A=d|a|. Their actual shifted Gaussian amplitudes are strictly negative in each of these certified regions:
   (i) b+(3/5)d≤1/15;
   (ii) |a|≤1/90 at every d>0;
   (iii) d≥1/2 and |a|≤1/6.
In particular shifting inside these regions cannot produce any sign reversal. No sign change or absence of sign change outside their union is asserted.

## Narrow off-center limit is the physical signed pushforward density

Let f=−E±2H be the normalized signed folded ratio density. Its absolute inverse moment is finite (weak DD pin plus integrable far tail, or the explicit cofactors below). The physical even old1 density has unique bounded continuous extension
   ρ(u)=(1/(4A))∫₀∞ p_tent(|u|/(Aw)) f(w)dw/w,
where p_tent(x)=(1−2x)(1−x) on [0,1/2], zero beyond. This follows by substitution in the actual exterior profile mass and dominated convergence against the absolute inverse ratio measure; no pointwise small-ratio sign is substituted for physical density. For any fixed ξ,
   lim_{L↓0} K(L,ξ)/(√π L)=ρ(ξ)
by substituting u=ξ+Lz and using boundedness and continuity. Moreover ρ(ξ)<−1/(50000 A) for all |ξ|/A≤1/15: the previous exact active inverse integral with p_tent(1/(15w)) has floor .0211, while the two covariance-separated adverse inverse caps are .01051 and .00781 as certified in OPPOSITE_DD_NARROW_TO_ONE_NINTH.md. Since p_tent is decreasing, active with any fixed b≤1/15 is bounded below by that floor; mixed with nonnegative attenuation ≤1 obeys the same adverse caps, and dividing the resulting −.00008 margin by 4A proves the bound. This yields a strict density sign on a visibly nonzero physical displacement interval, with no inference about farther offsets from endpoint asymptotics.

For positive width, the exact inverse-normalized shifted Gaussian attenuation inside the signed inverse measure is E[p_tent(d|Z+a|/w)], Z~N(0,1/2). Since p_tent is convex on [0,∞) including continuation by zero, decreasing, and E|Z+a|≤3/5+|a|, it is bounded below by p_tent((b+(3/5)d)/w). Use this lower for the active positive piece and bound either adverse mixed with attenuation ≤1. The same .00008 margin proves region (i).

## A uniform offset-to-width wedge

For d≥1/9 the centered complete amplitude in the 5/48 scale is ≤−.00009. This is the smallest conservative strict table margin from all 11 central intervals, and the broad region has margin at least .02167−.02152=.00015. In the corresponding normalized signed ratio measure ∥f∥_{L¹}≤73/120: the active DD term is bounded by 2 times its native mass ∫₀¹(5/24) q dq=5/48. The bare and Wick absolute mixed terms together are conditionally ≤2(1+ell)≤4, and native time mass <1/20. Summing active plus twice that mixed TV gives 5/24+2/5=73/120. Since the physical mark is evenized, its Gaussian value is (e^{−(x−a)²}+e^{−(x+a)²})/2. Its difference from e^{−x²} has uniform absolute value ≤a² by the second derivative bound |(e^{−x²})″|≤2. The full centered-to-shifted normalized error is ≤(73/120)a²; at |a|≤1/90 this is <.00009.

For d≤1/9 use the centered inverse-normalized margin .00008, the bound ∫|f(w)|dw/w²≤1471/1440 from OPPOSITE_DD_NARROW_MARKER_NEGATIVE.md, and the smoothed taper function F(a)=E[p_tent(d|Z+a|/w)]. It is even, and its second derivative satisfies |F″(a)|≤(3d/w)∥(e^{−z²}/√π)'∥₁=(6/√π)d/w, by transferring only one derivative to the Lipschitz p_tent and the other to the Gaussian. Taylor's theorem gives |F(a)−F(0)|≤(3/√π)(d/w)a²<(9/5)(d/w)a². After signed inverse integration the error is ≤(9/5)(1/9)(1471/1440)a², <.00008 at |a|≤1/90. This proves (ii) uniformly at small width as well, without dividing a constant broad estimate by d.

## A larger broad-offset wedge

For d≥1/2, the centered active weighted mass is >.0222 in the original exterior mass normalization, and either adverse mixed is <.01076 under any attenuation between zero and one (OPPOSITE_DD_CENTRAL_TO_BROAD_MARKER_NEGATIVE.md). The evenized shifted Gaussian mark is e^{−a²}e^{−x²} cosh(2ax)≥e^{−a²}e^{−x²}, and is still bounded above by one. Hence active shifted >e^{−a²}·.0222 while the adverse mixed cap remains unchanged. At |a|≤1/6, exp(−a²)≥35/36 and (35/36)(.0222)>.02152, proving (iii). The same comparison also applies to any nonnegative even physical marker lying pointwise between (35/36) times the centered Gaussian of width d≥1/2 and one, without using a translation argument.

All margins only use already replayed centered and inverse certificates plus the elementary explicit comparisons above; no new floating-point sampling or public write occurred. Far displacement at fixed width, known negative from the independently calibrated cubic tails, is compatible with possible sign structure outside these certified bounds.