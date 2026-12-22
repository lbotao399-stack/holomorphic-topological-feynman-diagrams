# Actual Watson threshold and quantitative non-overlap diagnostic at verified t=.95 seam
Author exact rational/directed replay EXIT0, no GitHub. Uses the already certified terminal finite fold at t=.95, z∈(.9230080672,.9230080673), ξ∈(−9.6305767951,−9.6305767950). Introduce δ=1−z, S=−ξ, η=(1−t)/[(1+t)δ], ε=η−1/6. The following checks hold for the exact seam values throughout their directed brackets, rather than plugging a nominal r_ε or a rounded fold.

## Actual threshold at the same fixed η
On the constant-η physical family z=1−d,k=(1−ηd)/2, q=(2−d)(1−ηd)/2, the exact signed endpoint bracket is C/d²=A(d,η)+B(d,η)m(q), with normalized polynomials:
A=−4dη²+6dη−10η+1;
B=−6d³η²+28d²η²+5d²η−34dη²−19dη+d+12η²+14η−2.
This is algebraic substitution into the pinned outer-tail C, with no small-δ approximation. Uniformly on seam's η interval and 0<d≤.08, exact rectangle guards give B>0, q′<0 and A′+B′m<0 (direct using 1/2≤m≤1); since m′(q)>0 by covariance, C/d² strictly decreases. Its d→0 limit is 12η²+4η−1>0 from m→1. Exact Wallis520 signs at d=.07270978 and .07270980 are respectively [58,71] and [−65,−52] ×10^−9 for C/d². Thus unique first threshold δ_c on 0<d≤.08, bracketed by those two faces; same zero as physical D0. No global δ_c uniqueness beyond this d-range asserted. In particular the actual finite fold δ≈.07699193 is on the positive left-tail side.

## Actual vs leading Watson coordinates
With τ=(δ_c/ε)^(3/2), Θ=log(δ/δ_c)/τ, σ=δS/ε, and v=σ^−1/2, certified bounds:
- τ∈(.288923166,.288923287);
- Θ_f∈(.198061121,.198062161);
- σ_f∈(4.456832031,4.456832049).
The leading cubic fold predicts Θ_*∈(.285483760,.285483762), σ_*∈(3.378021047,3.378021052), giving exact differences Θ_*−Θ_f>.08 and σ_f−σ_*>1. At actual finite fold leading cubic P∈[−.040280715,−.040280193], P_v∈[−.095256133,−.095256131], while exact normalized amplitude and its phase derivative vanish. Thus leading Watson model has an actual pointwise C¹ discrepancy >.0952 at this certified seam. This does not prove that another effective chart cannot overlap here; it does show that a quantitatively small C¹-error premise for the existing leading model cannot be inferred even after replacing the nominal threshold by the actual δ_c.

## Exact finite jets separate coefficient drift from omitted remainder
Let W_ang=S H_ang(−S). The original angular s integration gives π W_ang=∫Σ(−1)^j j! f_j[1−exp(−Sx)E_j(Sx)]dx, f_j=U_j/x^(j+1)(1−qx)^(−3/2)/sqrt[x(1−x)], E_j(y)=Σ_(l≤j)y^l/l!. Subtract c x^−3/2 and 2c x^−3/2 globally (x>0) from f0,f1, c=U0(0), as in original angular finite-part proof; the combined subtracted integral is exactly zero. For h≥1 the remaining x^(h−3/2) coefficient is [x^(j+h)](U_j L), L=(1−qx)^−3/2 (1−x)^−1/2. The actual W half-integer Watson coefficient is
−Γ(h−1/2)/π · Σ_(j=0..3) (−1)^j j! [x^(j+h)](U_j L) · Σ_(l=0..j)(h−1/2)_l/l!.
Its constant term is exact A=−(1−k)²(1+z)C D with D=Σ μ_j² q^j=W/π. Normalize by N_ang · sqrt(η+1/2)δ²/sqrt ε, where N_ang=96δz²sqrt(1−q)/(π(1+t)^3) is the pinned angular-to-density-gauge multiplier. The exact constant plus actual first two jets then gives P^(2)∈[−.011839831,−.011756687] and P_v^(2)∈[−.156757950,−.156408259] at the seam. The omitted remainder itself therefore has derivative magnitude >.1564 there: finite coefficient shifts alone do not salvage a leading two-jet chart. Six exact jets improve value to [−.000785571,−.000611730] and derivative to [−.019317929,−.017553976]. Nine terms still give strict negative derivative, ten include 0, eleven strict positive derivative; these are finite partial sums, not a uniform remainder theorem.

## Effective matching prerequisite
The actual finite seam must map inside a certified uniqueness box in (ε,Θ,σ), with an explicit uniform mixed C²/C³ envelope and numerical ε-domain. The exact endpoint root δ_c must be bracketed on the τ scale, not confused with the nominal r_ε scale. Current .95 seam needs a genuinely improved large-q / higher-order tail chart or further verified continuation, not substitution into an asymptotic-leading formula. All statements here are one-seam diagnosis and local threshold uniqueness, not a bridge to the eventual small-ε Watson branch.

## Standalone exact replay
Takes immutable scaled_u.json (pin in code), for signed angular jets. Wallis tail positive, exact rational interval √, Machin π and short positive artanh log series. No floating point. First numerical bounds print at 10^9 directed scaling. Tables through 14 exact jets are diagnostic only.
See [`watson_t095_actual_threshold.py`](watson_t095_actual_threshold.py).

### Independent replay
Use Python 3 and the same pinned `scaled_u.json` as in [the exact t=.95 continuation](TERMINAL_MINIMUM_THROUGH_T_0_95_AND_WATSON_SCOPE.md). Each linked script takes that source file as its sole positional argument. All cold runs in this bundle passed. Fixed-parameter phase results and fixed-eta mixed results do not imply an overlapping late-corner Watson identification.
