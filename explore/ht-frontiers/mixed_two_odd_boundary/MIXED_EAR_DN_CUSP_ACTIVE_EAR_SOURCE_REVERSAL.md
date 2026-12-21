# Physical ear hol source tunes and reverses the competing DN cusp

Keep the same two actual competing equal-chord DN cores (D,D,N,D,D,N) and (D,N,D,D,D,D), NND exterior, two odd unfolded sites, no conductance gate, and the fixed exterior/root factor. Unlike the passive-cusp theorem, insert an **ordinary hol source γ at the ear vertex** and compensate the terminal sources by the standard sourced-ear rule. In the oriented current convention I_e=g_e(V_target−V_source), take I_f−I_b=γ. Concretely the two old active terminal loads are the source/sink pair after the usual exterior quotient compensation, and after eliminating s their effective sink load at old1 is
  Fγ(θ)=1+γ(θ−1/2),      θ=t_front/(t_front+t_back).
This is the same ordinary split convention as in SIMPLE_SOURCED_SINGLE_EAR_FINITE_WIDTH_SIGNED_PROJECTION.md, which takes γ=1 for the sourced test. We restrict |γ|<2 so Fγ>0 throughout the open split. Old kernel image flags and profile oddness are unchanged: this is a physical change to the hol current, not to a marker scale or a signed linear combination of labels.

Put x=|x0|>0, w=|x1/x0| and use the existing oriented folded normalization before exterior/old0 factors. Let h be the bounded smooth odd ear marker, H=h′ even nonnegative and bounded with bounded first two derivatives. Define independent θ uniform, U~Beta(1/2,11/2), T~unit exponential, Y density exp(−y²)/√π, and
  Z_x=x[1−θ+√(θ(1−θ)/(UT))Y].
Then the exact small-ratio coefficient in this hol source family is
  x F_DN,γ(w;x)/w → C_γ,h(x)
  = (1/40) E[ Fγ(θ)^4 H(Z_x) + (2γ/x) T Fγ(θ)^3 h(Z_x) ].
The primitive expectation is taken in the **conditional Gaussian Y first** sense. For bounded h this equals the ordinary total expectation, but the linear-marker comparison below is naturally conditional because the absolute unconditioned primitive tail is too large. The limit is uniform on fixed compact positive x bands. The hol source genuinely changes this coefficient and can reverse its sign or tune it to zero, without altering the exact pin cancellation.

## Source slots and exact reduction to the previous cusp sandwich

The signed two ear time slots after Gaussian elimination are the already derived
  exp(−q²)[γ q M/2−√t A_e M1/4],
where t is total ear time, q=(σx1−x0)/√t, M=E_Y h(m+bY), M1=E_Y H(m+bY), and t A_e is the ordinary terminal voltage V. Factoring the common 1/(2√t) of the effective real heat-row conversion leaves γ(σx1−x0)M−V M1/2. Its **relative** sign is fixed by the wedge (the optional common orientation of the raw hol row affects both terms equally). The ordinary effective load Fγ multiplies cubic core source factors by Fγ³. If s is the global old conductance scale, G the ordinary effective old active conductance at fixed shape, and r the ear conductance divided by sG, then V=Fγ/[sG(1+r)]. At the pin x1=0 the two signed residuals coincide at −x, so with the same active cusp orientation the ear factor is
  Fγ³[γ x M + Fγ M1/(2 sG(1+r))].
Using v=sGx² and T=(1+r)v as in the passive cusp normalization, this is exactly the previous passive voltage factor multiplied by Fγ⁴ M1 + (2γ/x)T Fγ³ M. The final positive Gamma/Beta measure and the marker variance are unchanged; the extra T comes from the voltage-versus-source time power, not from a change in the shape law.

The pin cancellation is still exact: when x1=0, switching the original image signs on 12,13 affects only the single dx1 column of the core determinant. All hol rows use the same ordinary currents, and the entire sourced ear scalar is common before that alternation. Thus Eγ(0)=2Pγ(0), independently of γ and h. At nonzero w, the active and remaining folded mixed ray sums stay even in w; both terms above are smooth in w locally, with at most the additional polynomial in (1+r)v and a linear residual factor. Their difference from pin is O(w²) after the same absolutely integrable Gaussian/time envelope (for the primitive term use bounded h and its derivatives at fixed B). The suppression factor from the mixed old1 Wick and excess precision remains exactly (1−2u)e^(−u). Hence the same matched upper-phase/Fatou-lower cusp argument applies to the two pinned components **separately**. For H≥0, the correction component is nonnegative; also M≥0 for the pin mean m=x(1−θ)≥0 by oddness and monotonicity of h. The sign of γ is kept outside its own positive suppression limit. This avoids an unjustified application of Fatou to a signed sum. Those two old native constants are unchanged because their different pinned marker factors depend only on (θ,r,v,x), not the blown-up native shape. This proves the probability master above. A reversal DDN of the exterior still reverses its overall physical sign.

## Explicit finite-B reversal and source tuning

For the linear comparison H=1, the conditional Gaussian mean of h is x(1−θ) and E T=1. Thus the normalized cusp coefficient is exactly
  C_γ,lin=(1/40)∫₀¹ [Fγ⁴+2γ(1−θ)Fγ³]dθ
         =(1+γ+γ³/4−γ⁴/80)/40 .
For the second equality integrate the second term as (1−θ)(Fγ⁴)′/2, or expand the polynomial. In particular +1 gives **179/3200** and −1 gives **−21/3200**. The negative case is not a negative test marker; the derivative marker remains nonnegative and the physical hol source changes.

For finite (h_B(s)=B tanh(s/B)), there is a direct uniform comparison on |γ|≤1. Let λ=x/B and write the conditional ear variance at the pin as (b²/2=x² θ(1−θ)/(2UT)). From (1−H_B(s)≤min(1,s²/B²)) and the Gaussian second moment,
  1−M1 ≤ λ^(1/2)[1+(UT)^(-1/4)] .
The same bound holds for |M−x(1−θ)|/x, since M(0,b)=0 by oddness, and (M(m,b)=∫_0^m E H_B(v+bY)dv). This conditional argument avoids assuming E|Z_x| finite; its heavy tail makes that absolute linear expectation inappropriate. The elementary Beta/Exponential bounds (E U^{-1/4}<8), (E T^{-1/4}<2), (E T^{3/4}<3/2), (Fγ^4<6), and (2|γ|Fγ^3<7) show
  |C_γ,B(x)−C_γ,lin| < 5 λ^(1/2).
Thus B=2^22 A already certifies opposite signs for γ=+1 and γ=−1 uniformly on the existing positive old0 support x<A. For γ≥0 with |γ|<2 the positive cusp holds for every such nontrivial monotone h, without requiring large B. The explicit reversal statement is a sufficiently-small-ratio sign via the nonzero cusp; it does not claim signs for all ratios or give a numerical ratio onset.

By continuity of this probability polynomial in γ, at the same finite B and fixed x there is at least one γ in (−1,0) for which the leading coefficient is zero. More physically, for any fixed nonnegative compact old0 band and original nonzero exterior factor, the **integrated** coefficient is zero at some γ in (−1,0), since the two signs at −1 and 0 are uniform over x. This tuning is for the chosen integrated observable; no common zero for all possible x or profiles is asserted. It removes the order-w cusp, giving o(w) in the tuned readout, but the subsequent leading term is not determined here.

### Unique tuner at the stated wide finite scale

For |γ|≤1, the γ derivatives of the two load prefactors have bounds |∂γ Fγ^4|<7 and |∂γ(2γ Fγ³)|<14. The same conditional finite-B estimate therefore gives
  |∂γ C_γ,B(x)−∂γ C_γ,lin| <8 (x/B)^(1/2).
The linear-source derivative is ([1+3γ²/4−γ³/20]/40≥1/40) on this interval, so at B≥2^22 A, x≤A, the finite-marker derivative is strictly positive. Thus there is exactly one cusp-zero tuner in (−1,0) at each fixed x, and exactly one for any selected positive old0 band and the common nonzero exterior factor (after orienting it positively). The zero for an integrated band need not be pointwise common. The broad-limit tuner is the unique root of (1+γ+γ³/4−γ⁴/80=0) in (−1,0), and it lies strictly between −17/20 and −21/25. Uniform comparison gives finite-B displacement ≤200√(x/B) at fixed x, or the analogous bound with the largest x in the integrated band. This is a coefficient zero and strict monotonicity in the source parameter, not an all-ratio statement.

Replay: `node MIXED_EAR_DN_CUSP_ACTIVE_EAR_SOURCE_REPLAY.js` checks the exact source polynomial, signs, broad-limit root bracket and rational finite-scale derivative margin.
