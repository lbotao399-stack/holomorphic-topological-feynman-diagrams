# Nonzero separate bulk with pure degree-one spherical connection profiles
Unit round sphere times circle radius ρ. Set Y=cos θ, A=a Y σ₁ cos(pt/ρ)+b Y σ₂ cos(qt/ρ), F=f σ₃ cos((p+q)t/ρ), p,q distinct positive integers (take p=1,q=3), in the pinned directed convention. Both spatial connection profiles have mean zero; the gauge profile is spatially constant. Curvature DA is nonzero. At cubic mixed order abf, the separate uncut BULK term is strictly nonzero for sufficiently large ρ. Exact result: for the ordered triple (p,q,r=−p−q), after combining its two connection orders, the bulk equals
i Tr([A_p^col,A_q^col] F_r^col) (π(p²−q²)/ρ) [c_*+o(1)],
where the superscript means the Fourier color amplitudes without Y, and c_*>0 below. The opposite Fourier triple contributes equally for the trigonometric real source specified above. This claim is about the separate directed bulk with the exact compact endpoint removed, not the UV contact or an anomaly.

**Spectral data.** Write a_l=l(l+1), α_l=√a_l, u_l(x)=x/(x²+a_l); omit x=0 for harmonic u₀=1/x (the finite-cutoff normal numerator is exactly zero there). For the signed scalar-minus-form pair of Y multiplication set D_lj=Tr(P_l^0 Y P_j^0 Y)−Tr(P_l^1 Y P_j^1 Y), treating P₀^1=0. From the spherical degree-one angular identities, its only nonzero entries are
D_(l,l−1)=D_(l−1,l)=1/(3l) for l≥1, D_ll=−(2l+1)/(3a_l) for l≥1.
Indeed the scalar adjacent band has sum l/3; the form adjacent band is multiplied by (l²−1)/l² and the form diagonal is the signed-azimuthal matrix element μ/a_l, whose squared sum is (2l+1)/(3a_l). Define s=p+q, and
B_n=∑_{m,l,j} D_lj u_l(m/ρ)u_j((m+n)/ρ),
T=∑_{m,l,j} D_lj u_l(m/ρ)u_l((m−s)/ρ)u_j((m−p)/ρ).
The W₂ commutator plus W₃ gauge derivative gives the actual directed coefficient i Tr([A_p^col,A_q^col] F_r^col) [−(B_p−B_q)−sT/ρ]. The opposite connection cyclic ordering gives the same B with the appropriate commutator sign; its triple sum is −T under m→s−m. These formulae follow by expanding the actual δA=∂F+i[A,F]; the F insertion is a spatial identity and so duplicates angular degree l on its two adjacent arms. Cubic cutoff and endpoint limits were already proved in the time-dependent cutoff note. Directly these spectral formulas also converge after the signed angular pairing.

**Positive angular degrees.** For l,j≥1, replacing m/ρ by x, discrete evenness makes each B_n expansion begin at second shift order and T at first shift order after removing its odd zero-shift integrand. Riemann sums after Taylor expansion give, for each such pair,
ρ(B_p−B_q)→(p²−q²)/2 ∫u_l u_j'',
T→(q−p)/2 ∫u_l² u_j'.
The second equality uses ∫u_lu_l'u_j=−(1/2)∫u_l²u_j'. For paired adjacent degrees and diagonals α_l, α_j are uniformly comparable. For ρ≥1 the scaled difference and T are bounded by C_{p,q} α_l^−3 per pair: apply the second/first shift Taylor bounds to the rational functions, rescale x by α_l, and compare the envelope discrete sum at spacing 1/(ρα_l) to its integrable rational envelope. This majorant is summable against |D_lj|=O(l^−1), so all angular sums commute with the asymptotic.
The Fourier transforms of u_l and u_l² are respectively −iπ sgn(ξ)e^−α_l|ξ| and π(1−α_l|ξ|)e^−α_l|ξ|/(2α_l). Therefore ∫u_l u_j''=−2π/(α_l+α_j)^3 and ∫u_l² u_j'=π(α_j−α_l)/(2α_l(α_l+α_j)^3). The contribution to the coefficient of π(p²−q²)/ρ for the actual response is
D_lj (3α_l+α_j)/(4α_l(α_l+α_j)^3).
The shifted compact endpoint slots for these positive l,j do not occur because Π selects a horizontal harmonic state.

**Mixed harmonic paths and subtraction.** Put d=D₀₁=1/3, a=a₁=2, c=ρ√a, and Z=∑_m (m²+c²)^−1=π coth(πc)/c. The mixed harmonic contribution to B_n from both orders together is
2dρ²[c² Z/(n²+c²)+(n²−c²)/(n²+c²)^2].
This follows by shifting j=m+n in ∑_{m≠0} u₀(m/ρ)u₁((m+n)/ρ) and partial fractioning j/[(j−n)(j²+c²)]; the simple pole is summed symmetrically. Thus −(B_p−B_q) contributes +2dπ(p²−q²)/(a^{3/2}ρ)+o(1/ρ).
For l=0,j=1 the part of −sT/ρ is
−s dρ² ∑_{m≠0,s} (m−p)/[m(m−s)((m−p)²+c²)]
=−d(q−p)/(s a)−dπ(p²−q²)/(a^{3/2}ρ)+o(1/ρ).
For checking the expansion, shift j=m−p and split j/[(j+p)(j−q)]=(p/s)/(j+p)+(q/s)/(j−q). For each pole d₀=−p or q use ∑_{j≠d₀} 1/[(j−d₀)(j²+c²)]=−d₀ Z/(d₀²+c²)+2d₀/(d₀²+c²)^2 and subtract the other excluded lattice point. This gives (q−p)/(s²c²)+π(p²−q²)/(s c³)+O(c^−4) before the prefactor.
For l=1,j=0 shift j=m−p and pair j with −j. With u=u₁ and x=j/ρ, one gets T/d→(p−q) ∫u u'/x = π(p−q)/(4a^{3/2}), hence contribution −dπ(p²−q²)/(4a^{3/2}ρ). For the Riemann-sum step, after pairing the quotient [u(x+p/ρ)u(x−q/ρ)−u(−x+p/ρ)u(−x−q/ρ)]/(2x/ρ) is uniformly bounded near x=0 (use mixed shift and spatial derivatives and oddness) and decays with an integrable rational envelope at infinity. The integral follows by integration by parts from ∫u²/x²=∫(x²+a)^−2.
The actual compact endpoint contribution normalized by i times the color trace is −d[u₁(q/ρ)−u₁(p/ρ)]ρ/s, exactly, from the two possible Π placements. It equals −d(q−p)/(s a)+O(ρ^−2). Removing this endpoint from the actual response subtracts the constant term and no 1/ρ term. Since D₀₀=0, the mixed harmonic part of c_* is therefore (2−1−1/4)d/a^{3/2}=3d/(4 a^{3/2}).

**Strict certified sign.** Consequently c_*=3d/(4a^{3/2})+∑_{l,j≥1}D_lj(3α_l+α_j)/(4α_l(α_l+α_j)^3). Every adjacent-degree term is positive. The only negative terms are diagonal and their total absolute value is ∑_{l≥1}(2l+1)/(24a_l^{5/2}). Bound its l=1 term by 0.023 and its tail by (1/8)(2^−4+∫₂^∞ x^−4 dx)<0.014, giving total <0.037, while 3d/(4a^{3/2})=1/(8√2)>0.088. These simple rational bounds can also be replaced by 23/1000, 14/1000 and 88/1000. Thus c_*>0; no numerical threshold on ρ needed. For A,F chosen above the commutator color trace is nonzero, and the opposite circle triple gives the same contribution. Indeed under all labels negated B_n is even, T flips, and therefore the normalized coefficient [−(B_p−B_q)−sT/ρ] is unchanged. The two Fourier color traces are equal (both purely imaginary) with the chosen cosine phase; a sine gauge phase would cancel.
