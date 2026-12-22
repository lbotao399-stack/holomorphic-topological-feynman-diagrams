# Adjacent modal slope and the centered omitted-coefficient guard

## Adjacent log slope of a positive mode

Let shape slope be s_j = u D_X log g_j. Common prefactor (1+κ)^2 cancels in s_(j+1)−s_j. Write mode as three positive components a_{r,j} L_(m,j), m=4−r, and within-mode probability proportional to them. For each component,
- a_{r,j}=α_r N+β_r, N=2j+3; z_r=β_r/α_r lies between zero and 1/κ, with |∂_v z_r|≤2 z_r, from explicit polynomials (for m4 z_r=1/(2κ), for m3 z_r=(2+κ)/(2κ+4κ²), m2 zero). Hence weighted log slope change of the factor ratio a_{r,j+1}/a_{r,j} is at most 4W/(κN²), and after removing common (1+2/N) its ratio is ≥1−2/(κN²), ≤1.
- For a=j+1/2>1, the normalized Laplace adjacent ratio is E_{m,κ,j}[R_j(S)] where R_j(s)=1+s² E_s(A^−1)/(4a). Dropping the positive increment yields lower bound 1, and via the Gamma m rate κ second moment upper bound gives upper ≤1+5/[κ²(j²−1/4)]. Adjacent mean shift ∆M_m≤Cov(S,S²)/[4(j²−1/4)] by the positive Laplace moment comparison. Since Cov≤2(m+1)M³/m² and M≤min(m/κ,2sqrt((m/2)(j+(m+1)/2))), weighted log slope change ≤W·min(κ d(j),10/[κ²(j²−.25)]), where d(j)=(5sqrt2/2)(j+2.5)^(3/2)/(j²−.25).
- The change in within-mode probability across the three components has TV≤(ρ−1)/4, ρ=(1+5/[κ²(j²−.25)])/(1−2/(κN²)), whenever its denominator positive. Indeed likelihood ratio has endpoint quotient ≤ρ after dropping common factors. Extremizing E|L−1| for L in such a range of mean one gives TV≤(sqrtρ−1)/(sqrtρ+1)≤(ρ−1)/4 (linear interpolation of |L−1| at the endpoints and optimize over the lower endpoint). Thus changing weights costs at most R(ρ−1)/4 using the previously proven slope range R across latent slopes, not just across modal means. Here take R=6−4κ or a valid universal larger value for the latent slopes in this TV term. One must NOT insert the m2-dominance reduced modal-mean range unmodified into this TV term. For the rare-pair error below either the latent range or tighter proven modal range is valid.

By triangle, the total weighted modal slope adjacent change is bounded by L = W min(κ d(j),10/[κ²(j²−.25)])+4W/(κN²)+(6−4κ)(ρ−1)/4. This is decreasing as j grows for fixed κ. Use conservative endpoint values W,κ_lower,κ_upper and j=n/4 in slabs. Then for j,k≥n/4 the mean slope difference ≤L|j−k| by telescoping.

## Tail probability and coefficient guard

Conditional grouped pair j,k with j+k=n is dominated in absolute distance by hypergeometric centered positive half shifted outward by one, as in the [complete grouped-tail appendix](HIGH_TAILS.md). For the symmetric base hypergeometric n samples, usual mgf bound follows by Maclaurin inequality on positive factors exp(±a): sampling without replacement mgf ≤ that of n draws with replacement (average product of distinct factors ≤ mean^n). Hoeffding's bound then gives rare actual pair probability ε=P(min(j,k)<n/4)≤4 exp(−n/8+1)≤12(9/10)^n, using shift-one and conditioning probability ≥1/2 conservatively. For n≥80 all the inequalities used here apply.

The exact conditional coefficient law and reversible birth–death variance bounds yield
 [s^n]C/[s^n]q² ≤ −n/2 + M/X + (X+L)^2 S_n²/(2X) + ε(Xn+Rmean)^2/(2X),
 S_n=B+sqrt(n/2+C0) with (.85,3.4) below X=2/3 and (.625,2.225) above, M and Rmean from the complete high-floor table. The omitted −2 is favorable. Good-pair square uses X+L; on rare pairs use |D|≤n and full modal range. The right side is convex on X slabs with fixed upper L,Rmean,M,S,ε. Divide by n for monotonicity in n: L and (S_n²/n) decrease, M/(nX) decreases, and geometric factor ε(Xn+Rmean)^2/n decreases for n≥10 (growth of rational factor ≤1+1/n against .9). Thus checking endpoints at one n0 suffices.

