# Reduced explicit NN far-tail and all-center onset, including the quartic cancellation branch

For both actual original opposite-chord NN labels (NN ears and original exterior), the physical Gaussian amplitude is strictly negative at **every real center once L/A≥400,000**. The previous explicit threshold was 10^20. A uniform signed reciprocal-tail bound is now available already at absolute ratio w≥100,000, giving strict physical density negativity for |u|/A≥50,000. The threshold and density radius are conservative sufficient bounds, and do not close the intermediate displaced density gap or assert a positive witness. The proof is analytic, not a finite sample sign extrapolation.

## Sharper controlled symmetric remainder

Use the already audited swapped canonical reciprocal chart as in OPPOSITE_NN_EXPLICIT_ALL_CENTER_BROAD_ONSET.md, h=1/w, a=1+B h²/α, u=8l h²R/α, and a_±=a±2(b/α)h. Here α=1+t²R, B=1+(2−t)²R, |b|≤α and u≤8(a−1). For j=1,2, let
   G_j(x,h)=x^(1−j) ∫₋₁¹ E[r ((1+s h)²+xr)^−3/2]ds ,
with r=p/Z for independent p~Γ(4,1), Z~Γ(j,1). The reciprocal mixed quotient K*(h), ratio reciprocal density divided by h, integrates the symmetric average of G₁(a_±,h)−uG₂(a_±,h) against coarea prefactor (4/π)√R/α and the positive native time law. At h=0, G_j(a,0)=D_j(a)/a^j where D_j=−4a F'_j(a). In this section use h≤1/100.

Write Q=(1+s h)²+xr and L₀=(1+s h)². Elementary maxima in θ=xr/L₀ give
   r Q^(−3/2) ≤ (2/(3√3))(100/99)/x < (11/25)/x;
   r³ Q^(−7/2) ≤ [216/(343√7)](100/99)/x³ < (11/40)/x³.
The maxima occur at θ=2 and θ=6 respectively, and 216/(343√7)<1/4 by squaring. Thus |G₁,xx|≤(33/16)x⁻³ from two derivatives and interval length 2. For G₂ the additional x^−1 factors give absolute coefficients 2,3,15/4 after using r/Q≤1/x; hence |G₂,xx| ≤(77/10)x⁻⁴. At x between a_± and a, x≥(49/50)a; (50/49)^4<11/10. The two symmetric x Taylor remainders are bounded by 5h² a⁻³ and 17h² a⁻⁴. For h derivatives, |Q_h/Q|≤(21/10)|s| and |Q_hh/Q|≤(21/10)s². The second derivative of Q^−3/2 relative to itself is bounded by 20 s², so |G_j,hh|≤20·(11/25)·(2/3)x^−j<6 x^−j. Since the functions are even in h, their second Taylor remainders are ≤3h² a^−j. Therefore the bracket replacement by G₁(a,0)−u G₂(a,0) costs at most 48h², using u/a²≤2. The exact coarea integral (4/π)∫K_t(R)√R/α dRdt=100/3072 then gives total error <(8/5)h².

In particular the main signed change from the mixed pin is
   H(a)−H(1)−u D₂(a)/a²,  H(a)=−4F₁′(a).
It is nonpositive at every native shape. Its negative size can be bounded below without a small uncontrolled tail term.

## A larger explicit negative layer

Use the exact native formula and k₀ from NN_RANK5_CONTRAST_ZERO_PIN_EXACT_POSITIVE_CUSP.md, with U=tR and V internal:
   K_t(U/t)/t = (5/(12π))·U/(1+tU)^4
       ∫_l^(1/U) Φ(t+l²/V)(tV+l²)^−3/2(1−UV)^3/2 dV .
For t≤1/10, retain U∈(0,1) and V∈[1,min(2,1/U)]. Let k₀,₂(U) be the corresponding t=0 integrand. Then K_t(U/t)/t≥k₀,₂(U)/6. Indeed (1+tU)^−4>(2/3), (tV+l²)^−3/2≥(1+t²)^−3/2>9/10, and Φ(t+l²/V)/Φ(1/V)≥(4/(3π))l³> (14/33)(729/1000); their product exceeds 1/6. Here Φ(x)=∫₀ˣ√[r/(1−r)]dr, giving (2/3)x^(3/2)≤Φ(x)≤(π/2)x^(3/2) by monotonicity of Φ(x)/x^(3/2). The truncated positive moment obeys
   ∫₀¹ U k₀,₂(U)dU = (5/(12π)) B(3,5/2) ∫_(1/2)^1 x Φ(x)dx > 3/5120,
using 5/(12π)>1/8, B(3,5/2)=16/315>1/20, Φ(1/2)=π/4−1/2>1/4 and ∫_(1/2)^1 x dx=3/8.

On this native region √R/α ≥ (9/10)√(U/t) and a−1≥3 h² U/t. Moreover H(1)−H(a)≥(1/10)min(a−1,1), because 4F₁″(x)=3F₁(1)E[ω²(1+(x−1)ω)^−5/2]>1/10 for 1≤x≤2, using F₁(1)>2/5, Eω²≥(8/11)²>1/2 and 2^(5/2)<6. Retain t∈(0,3h² U], which lies in t≤1/10, so the main bracket loss is at least 1/10, even without Wick. The measure conversion is K_t(R)dRdt=(K_t(U/t)/t)dUdt. Integrating t^−1/2 over this region gives 2√3 h√U>(10/3)h√U. Including √R/α, native factors, moment and 4/π>5/4, the mixed pin defect magnitude is therefore greater than
   (5/4)(9/10)(1/6)(1/10)(10/3)(3/5120)h > h/30000.
Outside this selected layer the main bracket is nonpositive, and the replacement remainder is already uniform. Thus
   K*(h)−K*(0) ≤ −h/30000+(8/5)h².
The active Jensen lower gives E*(0)−E*(h)≤(80/2079)(3/2)(11/13)h²<h²/20. By exact cubic cancellation, the actual cancellation quotient −E*(h)+2K*(h) is ≤−h/15000+(13/4)h²≤−h/30000 for h≤10⁻⁵. Thus its signed ratio density is ≤−w⁻⁴/30000 for w≥100000.

For the partner, drop the nonnegative bare term in the replaced expression. With ζ=β h² where β=B/α, uD₂(a)/a²≤16 min(ζ,1), because u≤8ζ and D₂≤2. The uniform native integral bound from OPPOSITE_DD_REDUCED_ALL_CENTER_BROAD_ONSET.md applies to the same K and β: ∫K√G min(ζ,1)≤(45/8)h, with √R/α=√G/2. Therefore the averaged Wick loss is <60h. Combining the remainder gives K*(h)>−60h−(8/5)h². The active lower at h≤10⁻⁵ then gives −E*(h)−2K*(h)≤−.03. For both branches the ratio coefficient has absolute size <3: the mixed replacement is bounded in absolute by H(a)≤2 and u D₂/a²≤4, times coarea factor 100/3072, with the above error, while active is <1 by its normalized covariance measure and reciprocal scalar ear bound. This also bounds the physical absolute tail by an integrable cubic function.

## Explicit all-center onset in physical normalization

Write r(x)=Aρ(Ax), d=L/A, q=ξ/A. Using the exact exterior tent conversion and moments ∫s³p_tent(s)ds=1/480, ∫s²p_tent(s)ds=7/960, both signed physical tails for |x|≥R=50000 satisfy
   r(x)≤−|x|⁻⁴/(6·10^7),   |r(x)|≤|x|⁻³.
For the quartic branch the negative constant from the one-sided ratio inequality is 1/(30000·1920)>1/(6·10^7); the cubic branch is stronger. The negative total mass from OPPOSITE_NN_BROAD_MARKER_NEGATIVE.md is below −.0001875, so compact signed mass on [−R,R] is below −1/10000. Physical TV<1/8, and the earlier absolute first moment bound ∫|x||r(x)|dx<.392/64 from OPPOSITE_NN_CENTERED_MIDDLE_AND_BROAD.md gives compact ∫x²|r(x)|dx<307.

Set γ=5·10⁻⁵. If |q|≤γd² and d≥400000, evenness permits the compact Gaussian multiplier after factoring exp(−q²/d²) to be written exp(−x²/d²) cosh(2qx/d²). On |x|≤R we have |2qx/d²|≤5 and cosh(t)−1≤(7/2)t², so compact distortion is at most 307(d⁻²+14γ²)<.000011, below the negative compact mass margin. The omitted tail is nonpositive.

Otherwise |q|≥γd². Any compact positive contribution is at most (1/8) exp(−q²/(4d²)). On |x−q|≤d, all points are in the negative tail and contribute negative magnitude at least 2e⁻¹ d/[6·10^7(|q|+d)^4]. Since |q|≥d, the ratio of the compact upper to this lower is at most
   2·10^8 |q|^4 d⁻¹ exp(−q²/(4d²))
      ≤2·10^8 γ^4 d^7 exp(−γ² d²/4).
The first expression decreases for |q|≥√8 d and the last for γd≥20. At d=400000 it is <10^31 e^−100<1 (e^100>(5/2)^95>90^19>10^31). Thus the retained negative tail dominates uniformly over arbitrarily drifting centers. These are sufficient constants from exact inequalities, and there have been no GitHub writes.