# Explicit finite rank-four witnesses for the eight- and ten-loop cores

This note gives exact rational *sources* and rigorous nonzero sign/rank certificates, not the full exact values of the integrals at those sources. Conventions and input commit are the same as K35_PROBE.md and K3M_LEAF.md. The theorem about generic coalesced rank does not require these estimates.

## Exact uniform absolute bound in the original graph

Use the original N=2n+1 edge graph at H=T=1, no topological Fourier momentum or displacement, and the original oriented integration normalization. In code/htk/CONVENTIONS.md §2 the raw kernel form is U^(-1) rho_n(M) wedge the n holomorphic one-forms, with rho_n=U^(-1/2) Pf(-1/2 dM M^(-1) dM). Thus the raw projective coefficient, before integrating, has common factor U^(-3/2). There is **no global π-prefactor** in this formula; the π channels in the exact evaluations come from the integrations. The separate physical-note factors in §3 are not incorporated in either the exact narrow coefficients or the bound here.

On the chart t_{e_N}=1 for the largest edge in an ordered sector, the factor (−1)^{e_N}/t_{e_N} in the coefficient definition is a mere sign in value. A term in its real/holomorphic cofactor decomposition chooses an n-element real subset from the other 2n edges, at most binom(2n,n) choices; both cycle minors have absolute value 0 or 1. At T=1, the real Wick coefficient on a fixed subset is a sum of (n−1)!! pairings. The pair on distinct e,f is −[C^T M^(-1) C]_(e,f)/2. With R=diag(t_e), the matrix R^(1/2) C^T M^(-1) C R^(1/2) is an orthogonal projection (symmetric idempotent since M=C R C^T). Thus |cov(e,f)|≤1/(2 sqrt(t_et_f)). Pairing all distinct real edges gives the bound 2^(−n/2) times product over the real subset of t_e^(−1/2). Dropping 2^(−n/2) only enlarges the constant.

The n original holomorphic factors and the two current insertions are determined by the grounded network B^T y=λ, y=R^(-1)B(B^T R^(-1)B)^(-1)λ. The spanning-tree average formula expresses every current as a convex combination of the corresponding signed tree currents at these same sources: the weights are positive real cotree monomials divided by U. Tree currents are sums of sources on one side of a cut, with orientation sign. By linearity the convex formula continues to hold for complex λ, and the triangle inequality gives |y_e|≤Σ_v|λ_v|. In fact the grounded bound can omit the root by picking the component not containing it; we deliberately retain the full sum, including λ0, for a safe simple constant. It applies to both inserted currents too.

For any ordered sector t_{e1}≤...≤t_{eN}=1, set x_j=t_{ej}/t_{e,j+1}. The spanning-tree monomial of the greedy tree gives U≥∏_j x_j^(ℓ(A_j)), where A_j is the j-edge prefix. The coordinate Jacobian is ∏_j x_j^(j−1). If a cofactor is nonzero, the n holomorphic selected edges themselves form a cotree. Their complement is a spanning tree, so at least ℓ(A_j) of the j edges lie on the holomorphic side or in the chart's omitted edge; the omitted largest edge is absent from every proper prefix. Hence the real subset uses at most j−ℓ(A_j) edges of A_j. The exponent margin for x_j is therefore at least j−(3/2)ℓ(A_j)−(j−ℓ(A_j))/2=(j−2ℓ(A_j))/2≥1/2. The last inequality holds componentwise for any nonempty proper prefix by strict Laman sparsity of the original subdivided graph. Each unit ratio has integral ≤2. Summing all N! sectors gives the explicit absolute bound

    |K| ≤ N! · binom(2n,n) · (n−1)!! · 2^(2n) · (Σ|λ_v|)^(n+2).

Ties of sectors have measure zero. This derives the same integrable majorant as the repository bulk-fourier/README.md §“Absolute convergence at every corner,” retaining the sharper, ordinary full Wick matching count at zero real momenta. It does not assume pointwise cancellation of signed cofactors or positivity of the topological kernel.

## Use the bound for an explicit rational assignment

For s split vertices choose \(\lambda_1=1\), all other nonsplit sources except root zero, each split source \(\tau\), and \(\lambda_0=-1-s\tau\). On the unit complex circle |τ|=1, \(\sum_v|\lambda_v|\le2+2s\). In the split-fraction projective coordinates the real cycle forms have no dx_i components, while the holomorphic dx_i factors are each proportional to μ_i. This divisibility is pointwise in all source variables, not just at the previously evaluated coefficient. Consequently M(τ)=τ^s P(τ) exactly, with P polynomial, and P(0) is precisely the verified narrow coefficient because \(\lambda_1=1\) and all effective satellite sources vanish there. The rank-four coalescence argument for the equal three untouched sources applies along this whole line. For each coefficient of P, Cauchy's polynomial coefficient formula on the unit circle gives absolute value at most the stated B. Therefore |P(τ)−P(0)|≤Bτ/(1−τ) for real 0<τ<1.

### Eight loops, s=2

Take τ=10^(-40). The graph has N=17, n=8, giving B=17!·binom(16,8)·105·2^16·6^10=1904709709153713082781505945600000. Hence the Cauchy error is less than 10^(-6). From the independently integrated narrow coefficient, write P(0)=aπ⁴−bπ⁶ with a=3042336389/8249586345000, b=14681/392837445. The rational lower estimate π>6283/2000 and π⁴>3⁴ gives

    −P(0) > 81[b(6283/2000)²−a]
          = 68950517/23963940000000 > 2·10^(-6).

Thus M(τ)<−10^(-86); exact finite balanced sources are λ0=−1−2τ, λ1=1, λ2,…,λ7=0, μ03=μ04=τ.

### Ten loops, s=3

Take τ=10^(-54). The graph has N=21, n=10, giving B=21!·binom(20,10)·945·2^20·8^12=642767675889976490228568826685793553612800000. The Cauchy error is less than 10^(-7). Set a=79261421387/115494208830000, b=1912117/27498621150 in P(0)=aπ⁵−bπ⁷. The lower estimates π>314159/100000 and π⁵>3⁵ yield

    −P(0) > 243[b(314159/100000)²−a]
          = 8291007191417/23764240500000000000 > 2·10^(-7).

Hence M(τ)<−10^(-169), at exact finite sources λ0=−1−3τ, λ1=1, all other old vertices zero, μ03=μ04=μ05=τ.

Both π lower estimates follow from Machin's identity π=16 arctan(1/5)−4 arctan(1/239) and the alternating rational bounds 16(1/5−1/(3·5³)+1/(5·5⁵)−1/(7·5⁷))−4/239 < π. All arithmetic comparisons, including size of B and both errors, were independently recomputed over Python fractions.Fraction. The root review independently checked the sector inequalities and recomputed both integer constants and all sign bounds by rational arithmetic.
