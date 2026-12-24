# Three geometric broad-width readings improve first-moment recovery

Scope and response normalization as in SIMPLE_RANK5_RATIO_FIRST_MOMENT_MINIMAX.md. Three noisy ratio readings are available at z_j=c^j z, j=0,1,2, c>1 fixed and z=(A/L)^2; each reading has arbitrary absolute error at most ε. The first normalized exterior moment is M=∫u²dμ and J=∫u²log(u²)dμ. Also denote M2=∫u^4dμ and J2=∫u^4log(u²)dμ, both uniformly bounded. The following fixed three-width estimator has worst-case error O(sqrt(ε/|log ε|)), improving the proven two-width rate. A matching lower bound below proves this rate is minimax for the stated fixed-geometric design, not for arbitrary placements.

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

## Exact finite-data aliasing obstruction (not just this contrast)

The five-bump family also gives genuinely equal three-reading noiseless data at moment separation of order z/|log z|. At a fixed positive base mixture, normalize each exact ratio-matching row as in the earlier two-width proof. On the four coordinates (ΔM,ΔJ,ΔM2,ΔJ2), its coefficient vectors α,β,g,h across rows j=0,1,2 satisfy
  α_j=log z_j+b_*+O(z log²z),  β_j=1+O(z|log z|),
  g_j=γ_* z_j log z_j+η_* z_j+O(z² log²z),
  h_j=γ_* z_j+O(z² log²z).
These follow directly from the validated second-order linear-amplitude expansion, because higher bounded moments are fixed linear combinations of the coordinate perturbations, and q_j−1/2=O(z|log z|). Rescale g by γ_* z log z, and replace α by α−(log z+b_*)β. The columns then tend to c^j, j log c, and 1 (up to their ordering), giving an invertible limit matrix. Let the exact contrast w̃ annihilate β,g and satisfy w̃·α=1. Its limiting values equal the w_j limits above. From w̃·g=0, dividing by γ_* and separating log z from log z_j shows w̃·(z_j)∼ c z/log z, because w̃·(c^j j log c)→−c and the row error O(z² log²z) is negligible. Thus w̃·h∼ γ_* c z/log z.

Fix ΔJ2 to a sufficiently small nonzero constant h0 and solve the three exact equations for ΔM,ΔJ,ΔM2. In particular ΔM=−h0 w̃·h∼−h0 γ_* c z/log z. The solutions remain admissible: after the above column rescaling, the right-hand side is O(z), so z log z·ΔM2=O(z), ΔM=O(z), and ΔJ+(log z+b_*)ΔM=O(z). The more precise ΔM estimate therefore gives ΔJ=O(z), while ΔM2=O(1/|log z|). Thus two nonnegative fixed-mass smooth profiles produce exactly identical three readings and differ in M at the stated order. This lower bound applies to the exact fixed-width design regardless of the estimator; no extrapolation to other placement strategies is needed.

## Matching noisy lower bound for the same fixed-geometric design

Use the exact matching-row coefficients of the same smooth five-bump family. Choose ΔM=h, ΔM2=ΔJ2=0, and ΔJ=−h α_0/β_0 so that the first reading is matched exactly. On the other two rows the normalized response discrepancy is h(α_j−β_jα_0/β_0)=O(h), since α_j−β_jα_0/β_0→j log c. Undoing the normalization and using the lower bound on the physical NN transforms gives both ratio discrepancies O(z|h|). The perturbation is admissible if |h| is at most a sufficiently small constant times 1/(1+|log z|), because ΔJ=O(h(1+|log z|)). Choosing |h| a small constant times min(ε/z,1/(1+|log z|)) makes the three readings compatible with the same adversarially corrupted data. This is a lower bound on worst-case first-moment error, independently of the estimator.

Combine with the exact alias lower bound z/|log z|. Let z*=sqrt(ε |log ε|). For z≥z* and z below a fixed sufficiently broad cutoff, the exact alias bound is at least a constant times sqrt(ε/|log ε|). For ε²≤z≤z*, the noise lower bound is at least that large, since ε/z≥ε/z* and 1/(1+|log z|) is much larger. For z<ε², the uniform broad response puts all three ratios within O(z|log z|)≪ε of 1/2, so two fixed smooth profiles with unequal moments are indistinguishable. Thus the matching minimax rate Θ(sqrt(ε/|log ε|)) holds over freely selectable sufficiently broad z with the other two squared inverse widths fixed at cz and c²z. This is a statement about exactly this fixed-geometric design, not about arbitrary three-width placements or adaptive sampling.

