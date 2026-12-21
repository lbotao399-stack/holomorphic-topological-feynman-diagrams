# Exact competing DN small-ratio cusp: one positive marker master

Keep the two actual competing equal-chord DN cores (D,D,N,D,D,N) and (D,N,D,D,D,D), DN ears, NND exterior, passive ear hol source, and the two odd unfolded sites. There is **no conductance gate**. Use the same common active orientation and original old folded density normalization as MIXED_EAR_UNCUT_DN_EQUAL_COMPETITION_RECIPROCAL.md; multiply later by its already audited singleton exterior and old0 factors. For x=|x0|>0 and w=|x1/x0|, denote the oriented competing old density by F_DN(w;x)=E−2P, including its physical 1/x factor. For any compact positive x-band and bounded smooth odd ear marker h with H=h′ even and nonnegative, bounded with bounded first two derivatives and not identically zero, its exact cusp is
  lim_(w↓0) x F_DN(w;x)/w = (1/40) E[H(x(1−θ+√(θ(1−θ)/(U T)) Y))].
Here θ is uniform on (0,1), U~Beta(1/2,11/2), T~Exponential(1), Y has normalized density exp(−y²)/√π, and all four are independent. The limit is uniform on that compact x-band. This is a strictly positive physical coefficient. For the tanh family its only scale is x/B, it is in (0,1/40), increases in B and tends to 1/40. The linear h(s)=s comparison has coefficient exactly 1/40; it is not needed as a physical profile. With the exterior DDN reversal the same cusp changes sign.

## Set-up and what must be evaluated

The exact old1=0 one-column cancellation gives E(0;x)=2P(0;x) for the actual marker. As in the previous cusp bound, all regularly folded DN phases differ from their pinned sum by O(w²) after integration (uniform over x on compact subsets of (0,∞)); the Wick/precision multiplier F(u)=(1−2u)e^(−u) is bounded in absolute value by one. Thus
  F_DN(w;x)=2 S(w;x)+O(w²)/x,
where S is the nonnegative suppression term P(0)−P(w) evaluated with all **other** four DN phases fixed at their pin. In this term let r be ear conductance divided by the old terminal conductance, v the positive radial scale, and
  ̄H(x;r,v)=∫₀¹ E_Y[H(x(1−θ+√(θ(1−θ)/(vr))Y))]dθ.
The positive ear/radial weight is r^(-1/2)(1+r)^(-5) v^(-1/2)e^(−(1+r)v) ̄H. The suppression factor is 1−F((a_dim−1)w²v), where a_dim=P_var/α is the native ratio of variance of old0 to old1. It is nonnegative everywhere and bounded by a fixed multiple of min((a_dim−1)w²v,1). It remains to evaluate S/w. We use a matching upper and lower, so **no exact identification of a conditional phase function used formerly only as an upper bound is required**.

## Upper by the inherited positive phase cap

In the compact native chart t=1−z², y=tR_nat/(1+t²R_nat), put η=√(1−z), so the combination ŴK√R_nat/α times dz becomes a positive density ŴW(η,y)dηdy. Here ŴK is the inherited sourced phase upper and the physical passive measure is at most (4/5) of it (old source split ∫F_load³=5/4). Its boundary limit, for 0<y<1, is
  W0(y)=(5/(6√2))(1−y)²√[y(1−y)] ∫₀¹ u^(3/2) G(y/[1−(1−y)u])du .
To obtain it, in the established phase upper put D=t(1−y)+z² y and σ=√(z²y/D). Then η→0 gives D→y, σ→1, radial phase A(u,σ)→u, and p→y/[1−(1−y)u]. The last limit follows without 0/0 by p^-1=1+z²(1-y)(1-u)(1+X)/[D(1+σ)], X=σ+(1−σ)u. The phase integrand is bounded by one. The Jacobian cancellation dz/√t=2dη/√(2−η²) and the independent ŴK cap show that ŴW is bounded.

Rescale η=w q. Then (a_dim−1)w²=4z² y w²/t →2y/q² and is ≤4/q². The integrand after division by w is bounded by a constant times min(v/q²,1) times the positive ear/radial weight with ̄H replaced by its supremum. This is integrable over q>0 and v,r>0 because ∫₀∞min(v/q²,1)dq=2√v. Hence dominated convergence applies to the cap even at both ends of the native angular boundary.

The two needed integrals are exact. For k>0,
  ∫₀∞ [1−F(k/q²)]dq=2√(πk).
Indeed set u=√k/q; integrate (1−e^(−u²))/u² by parts and add 2∫e^(−u²). Further,
  ∫₀¹√y W0(y)dy=1/(126√2).
For the latter use p=y/[1−(1−y)u] and swap y,p integrals. The two factors become B(3,5/2)=16/315 and ∫₀¹ p G(p)dp=3/16. The second follows from G(p)=(2/π)∫₀ᵖ√[s/(1−s)]ds, giving [B(3/2,1/2)−B(7/2,1/2)]/π. Including the four pinned rays, source removal and native scale prefactor gives
  limsup x S(w;x)/w ≤ [4·(4/5)/π^(3/2)]·2√(2π)/(126√2) · M_H(x)
                      = 16/(315π) · M_H(x),
  M_H(x)=∫₀∞∫₀∞ r^(-1/2)(1+r)^(-5)e^(−(1+r)v) ̄H(x;r,v),dv,dr.

## Matching lower from exact weak native density

In the unmixed original canonical representation of this one mixed chart set the native reflected conductance a_ref=1, name native core edges (02,03,12,13,23)=(b,c,d,e,f), and ordinary terminals 0,2. The **exact** bare old log-time density before the endpoint Wick bracket is
  μ= P K (bcdef)^(3/2)/(2π √τ_del τ_o^4),
  P=d(c+e+f)+ef,  K=P+ec+c+e+f.
This is the passive-source shape measure, without the old extra split 5/4. Its derivation can be checked directly without assuming positivity of an approximate native law. At native real x0=x2=0 the remaining passive coordinates are y=x1,z=x3 with 2×2 precision [[a_ref+d+e,−e],[-e,c+e+f]], determinant K in arbitrary a_ref before specializing. In the old 9×9 raw wedge pivot real rows 01,02,03,12 (incidence determinant magnitude two). The two extra real rows reduce to c-slot cz/2 and d,e slots −dy/2,−e(z−y)/2. The third hol cycle eliminates the b slot with its ordinary current I_b, and the remaining a,d,e determinant has pivot I_a and factor d y I_e+e(z−y)I_d. In the passive covariance the remaining expectation is a_ref V2/(2K), using (a_ref+d+e)V1=dV2+eV3. With V1=(P/K)V2 and V2=K/τ_o, the raw bare magnitude is a_ref²bcde P K/(4τ_o³). Restoring the two real time factors, Gaussian and Gram determinants and log Jacobian gives a_ref² P K∏deleted g_i^(3/2)/(2π√τ_del τ_o^4), exact in the chosen gauge. This agrees with the prior independent native determinant normalization away from the pin. No Wick factor has been hidden in μ.

Change variables in the **uncut positive lower integral** by b=w²β, d=w²δ, f=w²φ, keeping all c,e,β,δ,φ positive. This is not a window on the physical observable. Put L=c+e, m=β+δ+φ, C0=ce/L. Positive tree expansion gives τ_del∼w²m ce, τ_o∼w²m(L+ce). Also P∼w²(δL+eφ), K→L+ce. For the signed native Gaussian X=x_native0 and Y=x_native2,
  Var X→(L+ce)/(8ce),  Var Y∼1/(2w² m),  G_phys∼w²m.
The first is the independent reflected/common coordinate covariance with deleted conductance C0; the other two follow from Schur complement of the positive strong triangle on 0,1,3 (ordinary grounded and signed respectively). Therefore (a_dim−1)w²→4ce/[m(L+ce)] and
  μ/[w √(Var X G_phys)] →
  (√8/(2π))(δL+eφ)(ce)^(3/2)(βδφ)^(3/2)/[m^5 (L+ce)^(7/2)].
This is a pointwise limit in the rescaled variables and all factors used for S are positive, so Fatou suffices for a liminf, with no claim of an a priori global weak-chart domination.

The physical pinned four-ray prefactor in this form is √2/[π^(3/2)x√(Var X G_phys)] times μ. This follows from endpoint Gaussian prefactor [s√(2 G_phys)/(2π√Var X)] per signed Gaussian, normalized corrected ear 1/[2√π√(sG_phys)], ds/s and v=sG_phys x²; count four equal pinned DN rays. Its equality to 4√R_nat/(π^(3/2)α x) in the compact chart also checks the relative normalization. Multiplying by the previous limit gives numerical coefficient 2/π^(5/2) before integrating the weak variables.

Write β=m i, δ=m j, φ=m k with i+j+k=1. The log Jacobian is dm/m di dj/(ijk), so the weak total factor becomes m^(−1/2)dm and the simplex factor is (jL+e k)(ijk)^(1/2). With k0=4ce v/(L+ce),
  ∫₀∞ m^(-1/2)[1−F(k0/m)]dm=4√(πk0).
This is the same elementary q integral after m=q². The simplex integral is (2π/315)(L+e), using Dirichlet(3/2,3/2,3/2). The remaining strong integral is
  ∫ dc/c de/e · (ce)²(L+e)/(L+ce)^4 = 1/2:
symmetrize L+e to 3L/2 and invert c,e to obtain (3/2)∫₀∞ s²/(1+s)^4 ds=1/2. The product of all constants, with √v canceling v^(-1/2), is 16/(315π). It follows that
  liminf x S(w;x)/w ≥ [16/(315π)] M_H(x).
The matching upper proves the exact coefficient and guarantees that no additional native boundary component can add a same-order contribution. This argument needs neither an equality for the phase upper nor a numerical moment limit. Sequential compactness in x, uniform regular O(w²) error and the same dominated/Fatou arguments for x_j→x give uniformity on compact positive x-bands.

## Normalize the compact probability master

Finally set U=r/(1+r), T=(1+r)v. The r,v mass is B(1/2,11/2)=63π/256, U is Beta(1/2,11/2), T is independent unit exponential, and vr=UT. Since F_DN=2S+O(w²)/x, its coefficient is (32/(315π))·(63π/256)=1/40 times the displayed probability master. The normalization and limiting marker dependence are therefore exact rather than numerical. At H=sech²(·/B), positivity and monotone dependence on B are immediate from the expectation; no universal finite-B width threshold is implied.
