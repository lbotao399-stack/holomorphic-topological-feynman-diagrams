# Three geometric broad-width readings improve first-moment recovery

Scope and response normalization as in SIMPLE_RANK5_RATIO_FIRST_MOMENT_MINIMAX.md. Three noisy ratio readings are available at z_j=c^j z, j=0,1,2, c>1 fixed and z=(A/L)^2; each reading has arbitrary absolute error at most ε. The first normalized exterior moment is M=∫u²dμ and J=∫u²log(u²)dμ. Also denote M2=∫u^4dμ and J2=∫u^4log(u²)dμ, both uniformly bounded. The following fixed three-width estimator has worst-case error O(sqrt(ε/|log ε|)), improving the proven two-width rate. No minimax optimality is asserted for arbitrary three-reading estimators.

## Exact expansion with both second-order nuisance moments

Use Y(z,q)=g_N(q−1/2)/(z(ℓ_D−qℓ_N)), and define
  b(q)=(b_D−q b_N)/(ℓ_D−qℓ_N),
  γ(q)=(ℓ_(D,2)−qℓ_(N,2))/(ℓ_D−qℓ_N),
  η(q)=(b_(D,2)−q b_(N,2))/(ℓ_D−qℓ_N).
These are analytic near q=1/2, and γ_* = γ(1/2)≠0. The validated amplitude expansion and exact linear equation T_D−q T_N=0 give, for a corrupted reading qhat with error ≤ε,
  Y(z,qhat) = M[log z+b(qhat)] + J
     + z[γ(qhat)(M2 log z+J2)+η(qhat) M2]
     + O(z²(1+|log z|)+ε/z).
Constants are uniform over all compact unit-support exterior probabilities. One way to get this directly is to use T_D−qhat T_N=(q−qhat)T_N and divide by z(ℓ_D−qhatℓ_N). The regular b_N,b_D are fixed convergent finite-part integrals given in the earlier note; neither η(q) nor γ(q) need to be evaluated for the estimator.

## Bounded contrast

Choose w_j=w_j(z,c) by the three linear constraints
  Σ_j w_j=0,   Σ_j w_j log z_j=1,   Σ_j w_j z_j log z_j=0.
After dividing the last row by z log z, the coefficient matrix tends to the one with rows 1, j log c, c^j on j=0,1,2. Its determinant is nonzero because c>1. Thus the weights are well-defined and uniformly bounded for sufficiently broad widths. The equalities imply
  Σ_j w_j z_j = −[z/log z] Σ_j w_j c^j j log c = O(z/|log z|).
The estimate is
  Mhat = [Σ_j w_j Y(z_j,qhat_j)]/[Σ_j w_j(log z_j+b(qhat_j))],
with optional clipping to [0,1]. The denominator is 1+O(z|log z|+ε) because qhat_j=1/2+O(z|log z|+ε), and is bounded away from zero.

In the contrast the J term vanishes; γ_* M2 z_j log z_j also vanishes exactly. The still-unknown regular nuisance γ_* J2+η(1/2) M2 multiplies Σw_j z_j and therefore contributes only O(z/|log z|). Replacing γ(qhat_j),η(qhat_j) by their limits in the coefficient analysis costs O(z²(1+log²z)+ε z(1+|log z|)), uniformly, since the coefficient functions are Lipschitz near 1/2. The direct expansion remainder is O(z²(1+|log z|)+ε/z). Together these give O(z/|log z|+ε/z), since the other terms are asymptotically smaller. Pick z proportional to sqrt(ε |log ε|), so both terms are O(sqrt(ε/|log ε|)).

## Remaining nuisance obstruction for this contrast

The residual suppression is not an accidental higher-order cancellation: the limiting weights satisfy w_2→−1/[(c−1)log c], w_1→−(c+1)w_2 and w_0→c w_2. Consequently Σ_j w_j c^j j log c→−c, and Σ_j w_j z_j∼ c z/log z. Since γ_*≠0, a genuine independently variable J2 direction contributes at order z/|log z|. Independence is exact: 1,v,v log v,v²,v² log v are linearly independent on an open positive interval, using analyticity and their successive limits as v↓0; five fixed narrow smooth bumps then allow a signed perturbation with mass, M, J, M2 all zero but J2 nonzero, preserving nonnegativity after adding it with sufficiently small coefficient to a positive mixture. For that perturbation each ratio change is O(z_j²), and hence the contrast's change is precisely γ_* ΔJ2 Σw_j z_j+o(z/|log z|) by the same expanded identity. This is an obstacle for this particular contrast, not an asserted impossibility for all three-width schemes.

## A constants-free regular-part simplification

The same upper rate in fact holds for Mhat=Σw_j Y(z_j,qhat_j) without dividing by the b-dependent factor. Expand b(qhat)=b(1/2)+b′(1/2)(qhat−1/2)+O((qhat−1/2)²). The constant part vanishes under Σw=0. By the uniform broad ratio expansion, Σw(qhat_j−1/2)=O(z/|log z|+z²(1+log²z)+ε): its leading M z_j log z_j term is killed by the third contrast constraint, and the regular coefficient times z_j is suppressed by Σw z_j. The quadratic remainder is O(z²(1+log²z)+ε²). Hence replacing the denominator by one modifies the estimator by only O(z/|log z|+ε/z). This simpler estimator uses just g_N, ℓ_N and ℓ_D, all exact rationals. For the specific J2-only perturbation the difference of the omitted denominator corrections is O(z²), so the stated order-z/log z nuisance obstruction persists for this simplification as well.

