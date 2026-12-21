# First surviving far term of the opposite NN cancellation branch is negative

For the actual NN opposite-chord label (N,N,N,N,D,N), with DD/NN ordering and physical exterior as in NN_RANK5_OPPOSITE_CHORD_FAR_COEFFICIENT.md (NN ears, N,N,D exterior), its cubic far coefficient vanishes exactly. The first surviving term is
   f(w)=−(1/24) w^−4+o(w^−4) as w=|old1/old0|→∞.
The partner opposite NN label (N,D,D,D,N,N) already has strict negative cubic coefficient −160/2079. Both opposite NN labels therefore have negative far tails as well as the previously proved negative pin. This does not exclude an intermediate positive excursion or imply negativity for all Gaussian widths/centers.

## Scaled first variation of the exchanged canonical mixed branch

Use reciprocal physical h=|old0/old1|, unrelated to the old deletion edge parameter, and denote the swapped mixed reciprocal density divided by h by K^*(h). With the directed orientation of the previous note the cancellation core is −E_rec^*(h)+2K^*(h), transformed back by the factor w^−3. Its active E_rec^* is smooth even in h near zero by the active covariance bound and positive Gamma derivative representation.

Use the same canonical mixed variables t,l,R,α,b,B as in NN_RANK5_CONTRAST_ZERO_PIN_EXACT_POSITIVE_CUSP.md. In the small native x/y ratio h, each radial ear difference now is
   F_m(x/(1+h)^2)−F_m(x/(1−h)^2),
where x=k_σR/α=a−2σ b h/α, a=1+B h²/α. Divide the difference by h and set D_m(a)=−4a F_m′(a). The symmetric two-sign radial fold and actual Wick insertion yield the conditional difference
 K^*(h)−K^*(0) conditionally = (4/π)(sqrt(R)/α)
   [ D_1(a)/a −D_1(1) −(8l h² R/α)D_2(a)/a² +O(h²)].
For rigorous uniform errors use the exact positive derivative representation
  [F_m(x/(1+h)^2)−F_m(x/(1−h)^2)]/h
       =∫_(−1)^1 [−2x/(1+s h)^3] F_m′(x/(1+s h)^2) ds.
This is even in h, with uniform scaled derivatives in x and bounded small h derivatives; differentiating the positive Gamma integrand gives bounded |a^k F_m^(k)(a)| for k≤3. The same |b|/α≤3 bound and symmetric two-branch expansion apply as in the previous actual NN contrast cusp. O(h²) remains uniform after multiplication by the Wick scale. The whole bracket is bounded by C min(1,a−1)+C h², by the same positive denominator and smooth estimates. Thus the t≥1/2 part is O(h²), and for t=h²τ, R=U/t the same U^(3/2) τ^(-1/2) min(1,1/τ) whole-domain majorant justifies dominated convergence. No other native shape sector is neglected.

The scaled time law k0 has ∫U k0(U)dU=1/504 as before. Substituting u=4U/τ therefore gives
   (K^*)′(0+) = [1/(63π)] I_D,
   I_D=∫₀∞ u^−3/2 [D_1(1+u)/(1+u)−D_1(1)−2u D_2(1+u)/(1+u)^2]du.
The factor is half the earlier direct NN sum cusp normalization, because the difference/h already supplies D_m instead of a sum of two equal F_m.

## Exact scalar

Write H(u)=−4 F_1′(1+u). The elementary Gamma identity F_2(a)=F_1(a)−a F_1′(a) implies F_2′(a)=−a F_1″(a), and hence D_2(a)/a²=4F_1″(a)=−H′(u). The integrand bracket is H(u)−H(0)+2u H′(u). Integration by parts gives I_D=4∫u^−1/2 H′(u)du=−16∫u^−1/2 F_1″(1+u)du. In the Beta(4,3/2) representation F_1″=(3/4)F_1(1) E[ω²(1+ωu)^−5/2]. Tonelli and ∫u^−1/2(1+ωu)^−5/2du=4/(3√ω) imply
  I_D=−16 F_1(1) E ω^(3/2)=−16(128/315)(6615π/32768)=−21π/16.
Thus (K^*)′(0+)=−1/48. The active reciprocal quotient has even smooth expansion, and its value exactly cancels 2K^*(0) as separately established. Hence the true physical signed normalized reciprocal quotient is −h/24+o(h); converting it to the full absolute-ratio density supplies the claimed negative w^−4 coefficient.
