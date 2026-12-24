# Explicit all-center broad Gaussian onset for both original opposite DD labels

For the actual oriented opposite DD labels with original N,N,D exterior and calibrated negative constant-marker sign, every physical Gaussian with L/A ≥10^20 has strictly negative amplitude at every real center. This is intentionally a very conservative explicit sufficient threshold. The proof uses an explicit uniform reciprocal-tail remainder, not an asymptotic sign extrapolation without a remainder. It does not claim this numerical threshold for the NN labels, whose qualitative all-center broad statement remains in OPPOSITE_CHORD_ALL_CENTERS_EVENTUALLY_BROAD.md. It does not assume an intermediate pointwise density sign.

## Quantitative ratio tail, in signed-ratio normalization

Write f(w)=−E(w)±2H(w) for the signed folded ratio density before physical exterior scale. For both opposite DD labels, the exact calibrated coefficient C in f(w)∼Cw^−3 is either −4/99 or −52/693. Below prove for w≥10^12 that
   |w³f(w)−C| <.002,  |w³f(w)| ≤101.
In particular f(w)≤−.03 w^−3 throughout that range.

Use reciprocal angle v=1/w, so the corresponding v-density divided by v is w³ f(w). For the swapped mixed native DD chart let t=1−z², l=z², y=tR/(1+t²R), α=1+t²R, c=1−2y and β=P/α=1+4ly/t. Put G=β−c²=4ly/t+4y(1−y). The exact reciprocal bare prefactor divided by v, in magnitude, is
   4|c|√G/[π D],  D=(1+βv²)^2−4c²v² .
For v≤1/4, D≥3/4 and the prefactor is ≤2√G. The DD reciprocal ear is the sum on the positive radial branch (bounded by 2); its Γ(2) expectation after positive Gaussian precision interpolation is F₂(a/(1+v)^2)+F₂(a/(1−v)^2), with a between a_±=1+βv²±2|c|v and exact p~Γ(4,1) averaging. The relevant coarea pin limit is v=0, a=1, ear sum 2F₂(1). The bare prefactor at that limit is bounded by 2√G. The pure Wick angular prefactor relative to the bare one is
   (8lR/α)v² (1/a_-+1/a_+)
   ≤ 4(β−1)v²/(1/2+βv²) ≤4,
since a_±≥1−2v+βv²≥1/2+βv² and 8lR/α=2(β−1). Its ear is separately bounded by 2, and Wick vanishes at the coarea pin at fixed native shape. Thus the full mixed conditional coefficient has absolute bound 20√G at v≤1/4, and the coarea pin absolute bound is 4√G.

The positive native shape mass density is K(z,y)≤(5/6)(1−y) from the earlier exact native certificate. Because √G≤3/√t, integrate over z,y to get ∫K√G≤5/2 (use ∫₀¹ dz/√(1−z²)=π/2<2). On t<ε≤1/2 the bound improves to ∫_{t<ε}K√G≤(5/2)√ε (use ∫_{√(1−ε)}¹ dz/√(1−z²)=arcsin√ε≤2√ε). Therefore discarding this native corner in the comparison with the pin costs at most 60√ε per mixed contribution, uniformly in v≤1/4; it is not discarded without an explicit error bound.

On t≥ε=10^−10 we have β≤5/ε. For 0≤v≤10^−12, βv≤1, |a−1|≤3v and |a/(1±v)^2−1|≤10v for all interpolates. For a′ in these latter intervals, |F₂′(a′)|≤1: differentiate F₂(a′)=E[√(Z/(Z+a′p))] to bound its derivative by 1/(2a′). The reciprocal Γ(2) ear sum thus differs by at most 20v from the pin value, before or after any interpolation average. Also |D−1|≤4v so |D^−1−1|≤6v. Combining with the bare prefactor gives variation <80√G v. The Wick-to-bare ratio bound improves here to ≤32 v²/ε≤32v, using a_±≥1/2 and lR/α=ly/t≤1/ε, so the full Wick costs ≤128√G v. Thus the mixed interior variation is <220v∫K√G≤550v.

For the active reciprocal coefficient the same bare calculation applies with β=1, c=q and √G=√(1−q²)≤1, and q-law (5/24)q dq of total 5/48. Its pin variation is <10v and its absolute magnitude <1. Combining the active and the two mixed factors gives
   |w³f(w)−C|≤120√ε+1110v<.002,   |w³f(w)|≤1+2·20·(5/2)=101.
All coefficients are uniform in native parameters through either the corner bound or the interior bound. There was no sign sampling.

## Physical normalization and explicit onset

Use dimensionless physical coordinate u=old1/A and r(u)=Aρ(Au), so actual Gaussian amplitude is ∫ r(u) exp(−(u−q)^2/h²)du with q=ξ/A and h=L/A. The physical pushforward has
   r(u)=(1/4)∫₀^(1/2) p_tent(x) f(|u|/x) dx/x.
Since ∫₀^(1/2)x²p_tent(x)dx=7/960, the uniform bounds above give, for |u|≥R₀=10^12,
   r(u)≤−(1/20000)|u|⁻³,   |r(u)|≤|u|⁻³.
Indeed .03·7/3840>1/20000 and 101·7/3840<1, and |u|/x≥2·10^12 lies in the certified ratio range.

The separate exact physical constant-marker calculation gives ∫r<−1/40000 (OPPOSITE_DD_BROAD_MARKER_NEGATIVE.md). The physically normalized total variation is <1/10 by the ratio bound 73/120 from OPPOSITE_DD_SHIFTED_DENSITY_AND_NEGATIVE_NEIGHBORHOODS.md and the scale factor 5/48. Thus the compact signed mass on |u|≤R₀ is <−1/50000, using the absolute far mass bound 1/R₀².

Set γ=10^−17. For h≥10^20 and |q|≤γh², factor exp(−q²/h²) out of the Gaussian on the compact part. On |u|≤R₀, the residual exponent is 2qu/h²−u²/h² of magnitude ≤2γR₀+R₀²/h²<3·10^−5, so its exponential differs from one by <6·10^−5 (e.g. elementary power series). The compact integral before the common positive factor remains <−1/50000+(1/10)·6·10^−5<0. Outside the compact the density is negative.

For |q|≥γh² the possible positive compact part is ≤(1/10) exp(−q²/(4h²)), since |q|≥2R₀. The interval |u−q|≤h lies entirely in the negative tail and contributes at least 2e^−1 h/[20000(|q|+h)^3] in negative magnitude. As |q|≥h, the ratio of the compact upper to this negative lower is bounded by
   10^5 |q|³ h^−1 exp(−q²/(4h²)).
The function in |q| decreases above √6 h, so for these q it is at most 10^5 γ³ h⁵ exp(−γ²h²/4). This expression decreases for h≥10^20; at the endpoint it is 10^54 exp(−250000)<1, as exp(250000)≥250000^16/16!>10^66. Thus the retained negative tail wins uniformly for arbitrary centers in the second region. Both regions together give the stated explicit onset. These elementary comparisons are deliberately loose, are in physical normalization throughout this last section, and are not inferred from numerical extrapolation.