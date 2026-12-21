# Full positive conditional width fibers: 2m−1 genuine Schwinger integrations

For the strict signed single-return even path family, one can integrate not only the added totals but also all **m−1 independent crossing-leaf split directions** with source fixed. For each even m≥2, there exist positive held old widths and a positive fixed weighted leaf mean g for which the full `(2m−1)`-dimensional conditional positive width domain retains the ordinary-dlog obstruction for its moving-w-cutoff function. This is not the unconditioned integral over all 2m original widths, not one leaf with the other original widths fixed, not a common radial scale, and not a varying-source prescription. In the m=2 case one can take the explicit old finite normalized example c=1/1000 and g=1 with published full-total contour checks.

## Literal coordinate and fixed physical source

On each added path from old side A to old vertex 4 through its new midpoint, let g_i>0 be the crossing leaf width and t_i>0 its internal width. Keep the old return width c=t04 and all old other held data fixed. Put
```
r_i=t_i+g_i,       a_i=1/r_i,       s=sum_i a_i,
q_i=g_i/r_i,       g=(sum_i q_i)/s .
```
Here g is the held weighted average of the original crossing leaf widths, not their individual prescribed values. The remaining m−1 split coordinates may be q1,...,q_(m−1), with q_m=gs−sum_{i<m}q_i. This is a smooth positive Schwinger coordinate system away from the boundary and is invertible on its stated domain: g_i=r_i q_i, t_i=r_i(1−q_i). In particular at fixed g the full positive fiber consists of r_i>0 and 0<q_i<1 with sum q_i=gs. The upper bound s<m/g follows but no individual lower bound r_i>g is necessary.

Choose the fixed source λ=Bᵀj0, where the old crossing currents j0 are the unit-cut-potential values at the held old crossing widths and the new crossing-leaf currents j0 all equal 1/g. All internal j0 vanish. This is an assigned feasible flow on the full crossing tree, independent of every actual variable r_i,q_i and of the old varying x,y,z,w. It is the same single source at all points of the fiber; its definition does not require that the formal equal-leaf split g_i=g itself lies inside every fiber. Use zero topological source and no word insertions.

Let C be the cycle basis with old cycles followed by one path-return cycle for each added midpoint. The two new columns on a path are +e_i and −e_i in its new component, with old components zero. The common old return column has equal new components, and every other old edge has zero new components. The precision M=C T Cᵀ depends on the new widths only through r_i and the common old return. At any positive point the actual mean current is
```
y=j0−Cᵀ M^-1 C T j0 .
```
Indeed it remains divergence λ and has zero cycle voltage, hence is the unique physical mean. Because j0 on old and reference leaf widths realizes the constant two-side potential, one has exactly
```
C T j0 = (0; (g_i−g)/g).
```
Write δ_i=(g_i−g)/r_i=q_i−g a_i, so Σδ_i=0 by the held coordinate. The Schur block, or direct block multiplication, shows M(0;δ_i/g)=(0;(g_i−g)/g): the rank-one return and old-new coupling terms are both proportional to Σδ_i. Therefore the correction has zero old coordinates and every **old mean current** is unchanged, including the return edge (its new components all equal). This proof holds even for r_i<g: the feasible j0 is defined directly at the positive actual times, and the algebraic subtraction by g does not assume a realizable positive equal-leaf reference at that r.

## Exact signed top coefficient on full chart

For H=T=1, κ=0 the actual kernel form is
```
(det M)^(-3/2) Pf(−½ dM M^-1 ∧ dM) ∧ ∏_r ψ_r,
ψ_r=Σ_e C_re y_e dt_e .
```
This is the [general network kernel](../../../../papers/unified/sections/s02_kernel.tex), not the rank-one selected numerator assumed off its support. The full variable chart before taking a coefficient is (old times,r1,...,rm,g1,...,gm); all g_i are independent there. Since M depends only on old times and r_i, dM and the Pfaffian contain no dg_i. In the current wedge the contribution in the new cycle direction on path i is
```
e_i [(y_cross,i+y_internal,i) dg_i − y_internal,i dr_i].
```
Both oriented edges enter the midpoint, so the dg_i coefficient is its fixed negative source, 1/g. To supply every external leaf differential dg_i in the full top coefficient, one must take these m constant independent new vectors. All remaining old current factors are therefore their unchanged baseline forms. This isolates the usual signed rank-one Pfaffian in the complement old internal and new dr_i slots; no ignored exterior terms depend on q. In particular the exact signed coefficient in this chart is independent of every relative leaf split on the fixed g fiber. It is legitimate to perform the coordinate change at the level of the full top coefficient first and then condition on g, rather than incorrectly pull the top form back to a lower-dimensional slice and call its vanishing the conditional density. An overall fixed orientation sign is retained but does not affect nonvanishing.

After old-tree saturation, the marked covariance on internal old and new path-total slots is the exact same signed Schur/Hafnian as in the complete internal-width theorem. For each new index its row enters once, giving ∏a_i from the Hafnian and ∏a_i^(3/2) from det M. All residual active dependence is K_s: it uses effective return width b=c/(1+c s), and the exact signed old/current combination, not an absolute value or positive surrogate. This block argument holds at any positive r_i in the fiber even if a formal t_i=r_i−g were negative. In the smaller s<1/g chamber the equal-leaf reference would in fact be positive, so the relation to the already verified inactive signed coefficient is immediate as well.

## Complete conditional integrations

Change (r_i,g_i) to (r_i,g,q1,...,q_(m−1)) with q_m=gs−Σq_j. At fixed r, the absolute full g-coordinate Jacobian is
```
s ∏ r_i .
```
For example dg_m includes s dg minus Σdq_j after factoring its r_m, while the first m−1 rows have unit dq coefficients after factoring r_i; all partial derivatives in r vanish in the block determinant because the full dr wedge is already taken. Thus the physical coefficient at fixed g, before integrating r and q, is
```
s (∏ a_i^(3/2)) K_s dr dq .
```
Now dr_i contributes a_i^-2 da_i, and a_i=s u_i with u in the positive full simplex contributes Jacobian s^(m−1). The resulting exact signed conditional density is
```
s^(m/2) ∏u_i^(-1/2) K_s ds du dq,
0<s<m/g,   u_i>0 sum u_i=1,   0<q_i<1 sum q_i=gs .
```
The orientations may be fixed by the signed Jacobian of the given coordinate orders; any overall constant sign is independent of variables here. The q-slice measure is in the first m−1 coordinates (not the Euclidean hypersurface element with extraneous √m). Its volume is exactly
```
B_m(z)= (1/(m−1)!) Σ_{j=0}^m (−1)^j binom(m,j) (z−j)_+^(m−1),
z=gs .
```
This formula follows by differentiating the ordinary cube sublevel volume via inclusion-exclusion. It is bounded and nonnegative on [0,m], and is z^(m−1)/(m−1)! for 0<z<1. The u integral is Γ(1/2)^m/Γ(m/2). Thus the full conditional integration of m independent totals and m−1 independent exterior splits has exactly the weight
```
M_ext(s)= [Γ(1/2)^m/Γ(m/2)] s^(m/2) B_m(gs),    0<s<m/g .
```
For s<1/g this equals the positive constant Γ(1/2)^m g^(m−1)/(Γ(m/2)(m−1)!) times s^(3m/2−1). This is exactly the inactive total exponent in [the prior complete internal-width theorem](complete_added_widths_every_even_loop.md); the difference in tail weights is real, bounded and independent of w. The inverse square roots u_i^-1/2 are integrable at all simplex faces, and the cube slice is bounded. Compactness of the effective b interval at fixed c>0 plus the same active positive determinant Gram bounds gives absolute convergence of the actual signed physical germ in x,y,z and all conditional widths. The same common original loop deformation applies uniformly once the full effective width range is in the contour neighborhood, with bound O(z^-5/2) after rationalizing the two active integrals. Thus exchanging the partial analytic continuations is justified by the same dominated argument, not positivity of K_s.

## Surviving obstruction and scope

For the explicit finite case m=2, c=1/1000 and g=1, the weight becomes π s min(s,2−s) on 0<s<2. This is a uniform factor eight times the former inactive πs²/8 for 0<s<1 and a different but fixed bounded tail. The exact common original two contours apply on the [same b range and exact contours](../physical_ten_loop_obstruction/full_added_internal_widths_secondary_obstruction.md). The same exact three s=0 event locations miss every tail root band. Thus the secondary loop difference produces the same non-Liouvillian elliptic relative period with nonzero constant scale, and no tail cancellation.

For arbitrary even m, use [the established complete internal-width dichotomy](complete_added_widths_every_even_loop.md) unchanged. Its normalized secondary differential on the inactive part depends on m and the old return width c, not on the new tail shape. Take c for the first or second branch of the proof as before, and choose a sufficiently large fixed g to make the full effective range [c/(1+c m/g),c] fit the same common-contour and isolated tail-band neighborhood. The inactive physical differential at zero topological source has the same signed m numerator and exponent N=3m/2−1. The tail has all the same raw w denominator loci and hence no new secondary contact. In the nonexact case the cycle-period route survives; in the exact-relative case the diagonal endpoint-dlog contradiction uses the same normalized endpoint primitive up to nonzero scale. This proves existence for every even m without assuming a rational width in the fallback or a common g threshold.

The frozen g is one explicit condition on the original 2m widths, with full positive (2m−1)-dimensional fiber integrated. This is a new exterior shape integration, not the projective radial scale and not source variation. The final g integral, fixed individual leaves with other axes moved independently, other held old widths, and fully definite graph arithmetic remain outside the claim.

## Direct fixed-source check outside the equal-leaf reference

Run the [exact original-graph current and Jacobian replay](verify_fixed_source_conditional_leaf_current.py) with Python, SymPy, and the repository code/ on PYTHONPATH. It uses two unequal actual totals (3/4,2), held weighted mean one, and three nontrivial positive original splits. In particular one total is less than the held mean, so an actual positive equal-leaf reference for that total would not exist. The check reconstructs the full incidence, cycle precision, fixed divergence, zero cycle voltage, unchanged old means, all midpoint factors, and the conditional Jacobian exactly at the actual positive inputs. The preceding top-form proof is what gives the general signed statement and the conditional angular density, beyond these three checked splits.
