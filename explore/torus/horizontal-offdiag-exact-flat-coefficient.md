# Exact horizontal flat coefficient with shear and sign along the full two-axis tie

Let Q=[[A,C],[C,B]] be SPD, Δ²=AB−C², and suppose the reciprocal horizontal pair k=±(1,0) is retained in the physical-minus-median shell decomposition. Define t=Δ/√B so its length is λ_h=1/t. Its first nonzero candidate contribution in D is
ρ^(5/2) exp(−2π/(tρ)) · (π√t/4) S_h,
S_h=−104(B+C)/(27B) + 4C(7B+4C)/(9Δ²).
This candidate is exact through that order, with uniform factored remainder O(ρ) on compact SPD shape regions with axis shell separated from other lengths if used as the total contribution. The formula is per retained pair and applies even if it is tied or not shortest. When S_h=0 a higher power would be needed. For the near-square notation C_h=−π√t S_h/4. In particular at A=B=1, dC_h/dC at C=0 is 5π/27 exactly.

For A=B=1 and the full strict two-axis tie |C|<1/2, S_h<0: its sign is that of −104−20C+152C²+104C³, bounded above by −104+10+38+13<0. The vertical coefficient of the companion note has sign 5+8C>0 throughout the same interval. Thus the logarithmic off-diagonal crossover holds for **every fixed |c|<1/2** on the path Q=[[1,c],[c,b]] through b=1, not merely sufficiently small near-zero c. A fixed c may have a small shape window depending on its distance from ±1/2; at those endpoints a third shortest pair enters and this two-shell claim is not asserted.

## Exact second saddle calculation
Use coordinates a=(t,α), b_source=(0,β), d=(α/(tβ),−1/β), with α=(B+C)/√B, β=√B. Let normalized weighted center be (tX,Y), variance V=t² V_x+V_y. The exact rational simplex arithmetic is in hepp_HT_torus_horizontal_shear_moments_replay.cjs/.json. The replay computes Laurent coefficients in (2πi)^−1 by simplex antiderivatives, then exactly interpolates homogeneous polynomials in α,β using deg+1 distinct α at β=1 (homogeneity follows from each monomial's known degree in transverse positions). Both groups have E[X² phase]=−2/k₀², E[XY phase]=−2α/k₀² and E[Y² phase]=2(β²−α²)/k₀², k₀=2π. The already proved E phase=E[center phase]=E[V phase]=0 remains valid. At relative ξ⁻², the only terms are the Hessian contraction, variance/translation cross, and variance square, with multipliers respectively k₀²/(2t²), k₀³/(2t³), k₀⁴/(8t⁴) because ξρ=k₀/t.

For the single-a group, H_B=0,H_B,x=0, E[VY phase]=0, so only Hessian survives and is (16α²−12β²)/(9t²). In the single-b group, H_A=−2α/(3β), its Hx=−4iα/(9β), Hy=−2i(α²−t²)/(3tβ), Hxx=28α/(27β), Hxy=−2(α²−t²)/(9tβ), Hyy=−20α/(9β). The needed moments from the replay are
E[V X phase]=i(6t²+2β²+6α²)/k₀³,
E[V Y phase]=i·6α(t²−β²+α²)/k₀³,
E[V² phase]=[24t⁴+(8β²+48α²)t²+24α⁴−24α²β²]/k₀⁴.
Substitution gives all α⁴ and α²β² over t⁴ cancel between the cross and variance square; the single-b total is −(α/β)[112/27+4β²/(9t²)]. Adding the first group produces the complete m1 second coefficient [−112α/(27β)+(16α²−12β²−4αβ)/(9t²)] times the triple prefactor as in the diagonal proof.

At m=2, mass-one simple pole has multiplier (d·e)((a+b_source)·e)/27=α/(27β), e horizontal. Its per-vector prefactor is 2π times this multiplier, which in units of the m1 π/4 prefactor adds 8α/(27β). Multiplying by two vectors and ρ², with ξ=2π/(tρ), gives π√t/4 times the net relative coefficient. The identities α/β=(B+C)/B and (16α²−12β²−4αβ)/t²=4C(7B+4C)/Δ² give S_h above. This uses the same contour uniformity and angular-center cancellation as the earlier actual-minus-median closure; no new assumption about Borel reconstruction of the physical amplitude.
