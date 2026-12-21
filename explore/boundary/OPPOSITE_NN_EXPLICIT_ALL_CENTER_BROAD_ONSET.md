# Explicit all-center broad onset for both original opposite NN labels

The two actual original opposite NN labels, including the cubic-cancellation branch, have strictly negative original Gaussian amplitude at every real center if L/A≥10^20. This deliberately conservative onset follows from an explicit signed reciprocal-region estimate and the separately certified negative constant-marker mass. The method does not quantify the full quartic asymptotic remainder; it proves the needed one-sided quartic bound by retaining an explicit positive-measure native layer, without any uncontrolled endpoint inference or numerical sampling.

## Reciprocal angular estimates with uniform error

Use the swapped canonical doublet described in NN_RANK5_OPPOSITE_CHORD_FAR_COEFFICIENT.md, with h=1/w, t,l,R, α=1+t²R, b=α−2tR, B=1+(2−t)²R and F_m as in the cancellation note. Write a=1+B h²/α, u=8l h² R/α and a_±=a±2(b/α)h. Since R≤1/(tl), |b|≤α, and u≤8(a−1). Put D_m(x)=−4x F'_m(x). The actual swapped mixed reciprocal quotient K*(h), i.e. the reciprocal density divided by h, integrates with prefactor (4/π)√R/α the symmetric average of
   G₁(a_±,h) − u G₂(a_±,h),
   G_j(x,h)=x^(1−j)∫_{−1}¹ E[r((1+s h)²+xr)^−3/2] ds
with r=p/Z for independent p~Γ(4,1), Z~Γ(j,1). This follows by differentiating F_j(x/(1±h)²) in the ear argument and using the established Γ(1)/Γ(2) radial normalization. Note G_j(a,0)=D_j(a)/a^j.

Here are explicit derivative bounds making the central expansion uniform. In this paragraph retain |h|≤1/4. Denote p₀=1−j∈{0,−1} and Q=(1+s h)²+xr≥1/2. Twice differentiating x^{p₀}rQ^−3/2 in x gives the three absolute coefficients |p₀(p₀−1)|, 3|p₀|, 15/4. Then r/Q≤1/x and Q^−1/2<2, with integration interval length 2, give |G_{j,xx}|≤35 x^−j−2. On x between a_± and a, x≥a/2, so the symmetric x difference is bounded by (1/2)(2h)²·560 a^−j−2. Twice differentiating in h gives |G_{j,hh}|≤300 x^−j using |Q_h|≤5/2, |Q_hh|≤2, Q≥1/2 and r/Q≤1/x: a direct upper for the constant is 2[(15/4)(5/2)²2^(5/2)+3·2^(3/2)]<300. Evenness in h gives another difference ≤150 h² a^−j at x=a. Thus replacing the symmetric average by G_j(a,0) costs at most 2000 h² a^−j. For the signed bare-minus-Wick combination use u≤8(a−1) to obtain at most 18000 h² per bracket. Integrate this against the exact coarea mass ∫K√R/α=(25π/3072) from the previous far coefficient proof. With prefactor 4/π, the overall replacement error is <1000 h².

Consequently the exact bracket relative to the mixed pin is, with integrated error <1000h²,
   H(a)−H(1)−u D₂(a)/a²,    H(a)=−4F₁′(a).
It is nonpositive at every native time: H decreases and D₂≥0. Crucially, this is an explicit bound accounting for the native boundary layer instead of asserting the sign from an unspecified o(h) remainder.

## A concrete negative layer for the cancellation branch

Retain only t=h²τ with 1≤τ≤2 and R=U/t with 1/4≤U≤1/2. For all h≤1/4, this lies in t≤1/2. The exact native formula from NN_RANK5_CONTRAST_ZERO_PIN_EXACT_POSITIVE_CUSP.md is
   K_t(U/t)/t = (5/(12π)) U/(1+tU)^4
       ∫_l^(1/U) Φ(t+l²/V) (tV+l²)^−3/2 (1−UV)^3/2 dV,
where Φ(s)=arcsin√s−√[s(1−s)]. Restrict the internal V integral to [1,3/2]. There, U/(1+tU)^4>1/16, (tV+l²)^−3/2>1/4, (1−UV)^3/2≥1/8, and Φ(t+l²/V)≥Φ(1/6)>1/30, since Φ′(s)=√[s/(1−s)]≥√s. Also 5/(12π)>1/8. The interval has length 1/2, so K_t(U/t)/t>1/250000. The coarea factor √R/α>1/(4h) on this layer, and a−1≥(2−t)^2 U/(τ α)>1/5. On a∈[1,6/5], the known F₁(1) Beta representation gives
   −H′(a)=3F₁(1) E[ω²(1+(a−1)ω)^−5/2]>3/10
because F₁(1)=128/315>2/5, Eω²≥(8/11)²>1/2, and (6/5)^(5/2)<2. Thus H(a)−H(1)<−1/20 throughout the retained layer. The measure conversion is K_t(R) dRdt=(K_t(U/t)/t)dUdt. Integrating a U interval of width 1/4 and t interval of width h², and discarding the nonpositive Wick term, gives a negative bracket contribution of magnitude greater than h/80000000 (4/π>1). Outside the layer the main bracket is nonpositive and the uniform error has already been charged. Hence
   K*(h)−K*(0) ≤ −h/80000000 +1000h².

The active reciprocal quotient E*(h) has the known Jensen lower E*(h)≥(80/2079)/(1+(11/13)h²)^(3/2), thus E*(0)−E*(h)<h². Exact cancellation at the pin gives
   −E*(h)+2K*(h) ≤ −h/40000000+2001h² ≤ −h/80000000
for 0<h≤10^−12. Therefore the actual cancellation branch f(w)≤−(1/80000000)w^−4 on w≥10^12. The independently known exact coefficient −1/24 is substantially stronger asymptotically, but is not needed for this quantitative negative bound.

## Partner cubic branch and physical normalization

The cubic partner is −E*(h)−2K*(h). To bound K from below, the same uniform replacement gives an error <1000h², a nonnegative H(a), and Wick loss uD₂(a)/a²≤4 because u≤8(a−1) and D₂(a)≤2. On t<ε=10^−10, exploit ∫ K√R/α≤(5/4)√ε over this corner using the estimate (5/2)√ε on ∫K√G and √R/α=√G/2 from OPPOSITE_DD_EXPLICIT_ALL_CENTER_BROAD_ONSET.md. Thus the corner Wick loss after the 4/π factor is <10√ε. On t≥ε, u≤8h²/ε and the Wick loss after averaging <16h²/ε by the exact full coarea mass. Hence K*(h)>−.001 for h≤10^−12, while the active Jensen bound gives E*(h)>.038. The partner therefore satisfies f(w)≤−.03w^−3 for w≥10^12. Also |K*(h)|<1 for both: the replaced bare is ≤2, Wick ≤4, and full prefactor-integral (4/π)∫K√R/α is <1/30, with the stated error <1000h². The actual active quotient is <1 by its positive covariance law and the established NN reciprocal ear/h bound ≤1. Thus |f(w)|≤3w^−3 for both tails.

Write r(x)=Aρ(Ax) in physical normalization. The exact exterior representation gives r(x)=(1/4)∫₀^(1/2) p_tent(s) f(|x|/s)ds/s. Since ∫s³p_tent=1/480 and ∫s²p_tent=7/960, both labels satisfy for |x|≥R₀=10^12
   r(x) ≤ −|x|^−4/(2·10^11),  |r(x)| ≤ |x|^−3.
The quartic coefficient uses (1/80000000)/1920>1/(2·10^11); the negative cubic partner is also bounded by this quartic envelope on |x|≥1.

## Uniform all-center onset, with concrete constants

The separate physical constant-marker proof OPPOSITE_NN_BROAD_MARKER_NEGATIVE.md gives total mass <−.0001875 for each label. Physical total variation <1/8 follows from the NN ratio TV <1 (OPPOSITE_NN_EXPLICIT_CENTER_WIDTH context: NN_RANK5_OPPOSITE_CHORD_EXPLICIT_CENTER_WIDTH_NEGATIVE.md) and the scale 5/48. The compact signed mass on [−R₀,R₀] is therefore <−1/10000, by the explicit outside bound |x|^−3.

Use d=L/A, q=ξ/A, γ=10^−17 and d≥10^20. For |q|≤γd², factor exp(−q²/d²) out of the compact Gaussian, where exponent change has magnitude ≤2γR₀+R₀²/d²<3·10^−5. The resulting Gaussian multiplier distortion is <6·10^−5 and compact error <(1/8)·6·10^−5, so the compact integral is strictly negative and the omitted tail is also negative. For |q|≥γd², positive compact is ≤(1/8)exp(−q²/(4d²)). The actual tail interval |x−q|≤d lies outside the compact and contributes negative magnitude at least 2e^−1 d/[2·10^11 (|q|+d)^4]. The positive to negative ratio is consequently bounded above by
   10^12 |q|^4 d^−1 exp(−q²/(4d²))
   ≤10^12 γ⁴ d⁷ exp(−γ² d²/4)
for all these q (the function in |q| decreases above √8 d). The right side decreases for d≥10^20 and there is 10^84 exp(−250000)<1 at the endpoint, using the 24th exponential-series term, 250000^24>10^120 and 24!<25^25<10^35. Thus the local negative tail dominates compact positive mass uniformly. This proves the explicit broad threshold, not any claim of global signed density negativity or of all centers at intermediate widths.