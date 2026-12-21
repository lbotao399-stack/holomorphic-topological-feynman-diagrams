# Minimax first-moment recovery from finitely many broad-width ratios

Scope: the corrected rank-five Gaussian averaged response, compact nonnegative exterior measures, dimensionless squared inverse width z=(A/L)^2 and dimensionless exterior coordinate u=x/A∈[0,1]. Normalize exterior mass to one. The target is M=∫u² dμ (multiply by A² for the physical second moment in x); put J=∫u²log(u²)dμ and M2=∫u^4dμ. A ratio reading has independent adversarial absolute error at most ε. All constants below are independent of profile and sufficiently small z; c>1 is a fixed broad-width ratio multiplier. Smooth bounded nonnegative profiles on a fixed inner annulus suffice for all lower bounds.

## Validated expansion, without a spurious quotient log squared

Set G_i(a)=N(sqrt(a)) or D(sqrt(a)), and use the previously derived Laplace-tail expansion. It gives, uniformly for 0<a≤a0,
  G_i(a)=g_i+a(ℓ_i log a + b_i)+a²(ℓ_(i,2) log a+b_(i,2))+O(a³(1+|log a|)).
Indeed after extracting density powers u^−2, u^−3 from the large Laplace variable u, the remaining density is O(u^−4). After subtracting its Taylor terms through order two, split its Laplace integral at u=1/a. On the first region the cubic Taylor bound gives O(a³(1+|log a|)), on the second the quadratic bound gives O(a³). Model tail powers produce exactly the displayed log terms and analytic terms. One can repeat through further finite orders. Substituting a=zu² and integrating yields the uniform outer expansion; powers u^(2k)|log(u²)| are bounded on [0,1] and vanish at zero. In particular
  T_i(z)=g_i+z[ℓ_i(M log z+J)+b_i M]
       +z²[ℓ_(i,2)(M2 log z+J2)+b_(i,2)M2]+O(z³(1+|log z|)),
where J2=∫u^4log(u²)dμ. Here g_D/g_N=1/2, B1=ℓ_D−ℓ_N/2=40/2079>0, g_N=5/63, B1/g_N=8/33, and B2=ℓ_(D,2)−ℓ_(N,2)/2≠0 by the exact opposite signs of the second plus-series coefficients. Thus the naive ratio expansion is 1/2+(8/33)Mz log z+z[(8/33)J+bM]+O(z²(1+log²z)) for a fixed b. For the two-reading estimate, avoid its extra log² by working with the linear combination T_D−q T_N instead.

For true observed ratio q and a reading qhat with error ≤ε, set b(qhat)=[b_D−qhat b_N]/[ℓ_D−qhat ℓ_N] and
  Y(z,qhat)=g_N(qhat−1/2)/[z(ℓ_D−qhat ℓ_N)].
As z,ε→0 the denominators are uniformly bounded away from zero. The exact identity T_D−q T_N=0 and the uniform linear-amplitude expansion give
  Y(z,qhat)= M[log z+b(qhat)]+J+O(z(1+|log z|)+ε/z).
Using z and cz, subtract these equations and divide by log c+b(qhat(cz))−b(qhat(z)), tending uniformly to log c>0. This is an explicit estimator (b_i are fixed kernel constants, definable by the finite-part expansion); clamp to [0,1] if desired. Choose z proportional to sqrt(ε/(1+|log ε|)); then worst-case error is O(sqrt(ε(1+|log ε|))). For one reading, discard the bounded nuisance regular term and take z=ε in the naive ratio estimate M≈(qhat−1/2)/[(8/33)z log z]. The resulting uniform error is O(1/|log ε|).

## Matching minimax lower bounds in these sampling designs

A finite-dimensional smooth test family suffices. The functions 1,v,v log v,v² on v∈(0,1) are linearly independent (e.g. the third derivative of a linear combination kills the polynomial terms and gives −1/v² times the log coefficient). Hence there exist four interior radii with invertible evaluation matrix; taking normalized smooth nonnegative disjoint narrow bumps around their positive square roots preserves invertibility of the corresponding moment matrix. Let the base probability μ* be the equal mixture of the bumps. There exist three fixed signed directions in their span of mass zero, whose (ΔM,ΔJ,ΔM2) form the standard coordinate basis. Every sufficiently small vector of coordinates yields a nonnegative smooth probability perturbation, with common compact support and uniform height bound. In particular ΔJ2 and all higher bounded moments are bounded linearly in the coordinate norm.

At each sampled z_j, let q_j be the exact ratio of μ*. Matching q_j for a perturbed measure is equivalent to the exact linear equation ∫[G_D(z_j u²)−q_j G_N(z_j u²)]dΔμ=0. Normalize this row by z_j[ℓ_D−q_j ℓ_N]. In the three moment coordinates its coefficients are α_j,β_j,γ_j, where uniformly as z_j↓0,
  α_j=log z_j+b(1/2)+O(z_j log² z_j),
  β_j=1+O(z_j |log z_j|),
  γ_j=(B2/B1)z_j log z_j+O(z_j).
The errors include the bounded linear contributions of J2 and the baseline q_j−1/2=O(z_j|log z_j|). Thus for one noiseless reading choose ΔJ a fixed nonzero small constant, ΔM2=0 and solve ΔM=−β_jΔJ/α_j, giving exact ambiguity of order 1/|log z_j|. If an optimized design chooses z<ε², even two fixed profiles with different first moments are indistinguishable within tolerance because every ratio is within O(z|log z|) of 1/2. For ε²≤z≤z0 the noiseless ambiguity is at least a constant times 1/|log ε|. This proves the matching single-reading rate over selectable sufficiently broad z.

For two noiseless readings z and cz, choose ΔM2 a fixed nonzero small constant h2 and solve the two exact rows for ΔM,ΔJ. Their 2×2 determinant tends to ±log c, and direct subtraction gives
  ΔM=−h2 (B2/B1)(c−1) z log z / log c + o(z|log z|),
  ΔJ=O(z log² z).
The coefficient is nonzero. Therefore exact two-reading aliasing is of order z|log z|.

A separate noisy lower bound for the two-reading design chooses ΔM=h, ΔM2=0, and solves ΔJ=−α_1 h/β_1 to exactly match the first reading. This remains an admissibly small perturbation when |h|≤C/(1+|log z|). The second normalized row equals (α_2−β_2 α_1/β_1)h=O(h) (it tends to log c times h), so the second ratio discrepancy is O(z|h|); its denominator is uniformly bounded away from zero and above. Choosing h a fixed small multiple of min(ε/z,1/(1+|log z|)) makes both readings compatible with the same adversarially corrupted data, giving that lower bound on worst-case error. Combining this with the noiseless ambiguity and the z<ε² argument above yields a uniform lower bound of order sqrt(ε(1+|log ε|)) over all sufficiently broad selectable z with the second reading fixed at cz. Indeed if z≥sqrt(ε/|log ε|) the aliasing risk suffices (z|log z| increases for z<e^−1); if ε²≤z is smaller the noisy risk suffices. The constants may depend on c and a fixed sufficiently broad upper cutoff z0, but not on ε. These rates are not assertions about arbitrary multi-width, adaptive, or differently spaced designs.

For implementing the two-width estimator, a convergent expression for each fixed b_i needs only the already known positive Laplace density H_i(v)=F_i(1/sqrt(v))/(2v^(3/2)). Namely
  b_i=(γ_E−1)ℓ_i − ∫_0^1 v H_i(v)dv − ∫_1^∞[v H_i(v)−ℓ_i/v]dv.
This follows by subtracting ℓ_i/v² at v≥1 and taking the finite derivative at zero of the remainder, using ∫_1^∞v^−2 e^−av dv=1+a log a+(γ_E−1)a+O(a²). The last v-integral has tail O(V^−1) beyond V by the controlled coefficient expansion. The difference b(qhat(cz))−b(qhat(z)) depends only on b_D,b_N and can be precomputed or enclosed to bounded accuracy; asymptotically its magnitude is O(z|log z|+ε), so even replacing that difference by zero changes the two-reading estimate only by an amount at the same proved error order.

