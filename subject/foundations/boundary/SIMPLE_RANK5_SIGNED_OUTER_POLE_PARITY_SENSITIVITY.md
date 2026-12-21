# Endpoint parity, stable root motion and universal escaping-pole residues

Scope: corrected rank-five Gaussian averaged signed outer response, with separated inner negative and outer positive compact annular supports; smooth weights are sufficient, and the same formulas apply to finite measures for fixed locations. Write n(L)=∫W(x)N(x/L)dx and d(L)=∫W(x)D(x/L)dx. Previous strict Gaussian ratio ordering ensures d(L)<0 at every NN zero for this orientation. These are averaged poles, not individual labeled-DD statements.

## Signed parity invariant

If total signed mass M0=∫W≤0, then n(L)<0 for every finite width: outer NN averages are below inner NN averages because N strictly decreases with x. Thus consider M0>0. At broad widths n has positive sign (limit N(0)M0). Put I1=∫x^−1 W(x)dx, I3=∫x^−3 W(x)dx. The exact narrow expansion gives n(L)=C_N L[I1+(3/22)L² I3+O(L^4)]. If I1≠0 its sign determines the narrow-end sign. If I1=0, the two positive and negative x^−1-weighted masses balance; separation then gives I3<0, since the weighted average x^−2 is strictly smaller on the positive outer support. Thus the narrow sign is negative iff I1≤0. There are finitely many zeros on a fixed annulus by the separate pole-count theorem, and all are genuine poles by d<0.

Count zeros with odd multiplicity (the sign-crossing zeros). Ordered from narrow to broad, the number of upward crossings minus downward crossings equals one if I1≤0 and zero if I1>0, by telescoping the endpoint signs. In particular the total zero multiplicity has odd/even parity respectively. If all poles are simple, an upward crossing has negative residue d(L*)/n′(L*) and a downward crossing has positive residue, so number of negative residues minus positive residues has this same value. No statement about the sign of the ordinary residue at higher-order poles is required. This parity applies to arbitrary smooth shape, not only the special multiscale examples.

## Local perturbation of a simple pole

Let W_η be a C¹ family in L¹ on a fixed compact annulus, and n₀(L*)=0, n₀′(L*)≠0. Kernel smoothness on compact widths justifies differentiation under the integral. The implicit function theorem gives a locally unique C¹ pole curve with
  dL*/dη = −[∫ (∂_ηW)(x) N(x/L*)dx]/[∫ W(x)(−x/L*²)N′(x/L*)dx].
The original residue sign remains unchanged under sufficiently small perturbations: d and n′ stay bounded away from zero on that branch. More explicitly, choose a compact neighborhood of L* on which |n₀′|≥m>0 and its sign is fixed. If a perturbation is small enough in L¹ to retain opposite endpoint signs and C¹ closeness <m/2, there is exactly one perturbed root there and its displacement is at most (sup_{x,L}N(x/L))||δW||₁/m by the baseline mean-value theorem. This works even for perturbations not preserving support order, provided they are small enough locally; preserving strict order additionally gives a nonremovable numerator at any root.

For moving support points it is equivalent to differentiate their expected kernels. Increasing only the positive outer mass, or moving only the negative inner support outward at fixed mass, both increase n (N decreases with x, and the inner mass enters negatively). Hence either moves the pole opposite the sign of n′. Moving only the positive outer support outward decreases n, and moves the pole in the sign direction of n′. Increasing λ on W=ψ_+−λψ_− also decreases n and moves the pole with the sign of n′. These are local branch statements, not global uniqueness.

## Escape laws and residues for fixed normalized annuli

Let ψ_± be positive unit-mass shapes on the two fixed separated compact annuli, and W_λ=ψ_+−λψ_−. As before H(L)=N_+(L)/N_−(L), where N_± are the positive NN integrals, and define h0=I_(1,+)/I_(1,−)<1, k_±=I_(3,±)/I_(1,±), I_(j,±)=∫x^−jψ_±(x)dx. Set b=h0(3/22)(k_−−k_+)>0. The uniform narrow expansion (with derivative) gives
  H(L)=h0−bL²+O(L^4),   H′(L)=−2bL+O(L³).
Thus as λ↑h0 from below there is one narrow-end pole satisfying
  L_n∼sqrt((h0−λ)/b),  dL_n/dλ∼−1/[2sqrt(b(h0−λ))].
The branch exists uniquely in a fixed narrow tail because H strictly decreases there. At its root the residue is λ[(D_+/N_+)−(D_−/N_−)]/H′(L). The Gaussian narrow law gives the contrast (48/143)(k_+−k_−)L²+O(L⁴), and therefore
  Res_(L=L_n) (d/n) ∼ (16/13) L_n.
The coefficient 16/13 is universal because the two annular moment differences cancel exactly.

At broad widths set m_(2,±)=∫x²ψ_±(x)dx and a=(16/33)(m_(2,+)−m_(2,−))>0. The exact Gaussian Laplace log expansion and the positivity of the mass denominators give
  H(L)=1−a L^−2 log L+O(L^−2),   H′(L)∼2a L^−3 log L,
and the individual Gaussian DD/NN expansion yields (D_+/N_+)−(D_−/N_−)=−a L^−2 log L+O(L^−2). The equality of the log coefficient here uses ℓ_N/N(0)=8/33 and (ℓ_D−ℓ_N/2)/N(0)=8/33, both exact from the density slopes. Differentiated remainders follow from the same Laplace model tail with one derivative. Hence λ↑1 from below produces a unique broad-tail pole
  L_b∼sqrt{a log[1/(1−λ)]/[2(1−λ)]},
  dL_b/dλ∼ L_b/[2(1−λ)],
  Res_(L=L_b)(d/n)∼−L_b/2.
Here solve 1−λ∼a log L/L² and note log L∼(1/2)log[1/(1−λ)]. Both residue asymptotics refer to residues with respect to the physical width L, not log L. No global count beyond parity is inferred.
## Local coalescence at an interior critical weight

For fixed normalized shapes, if H(L_c)=λ_c and H(L_c+u)=λ_c+A u^p+O(u^(p+1)) with p≥2 minimal and A≠0, analyticity guarantees a finite p unless H is constant (it is not). For even p there are exactly two nearby real simple poles on the side (λ−λ_c)/A>0, with offsets u_±=±|(λ−λ_c)/A|^(1/p)(1+o(1)), and none on the other side. For odd p there is exactly one simple branch on either side. The sign and uniqueness of branches follow from H′=pA u^(p−1)+O(u^p) on each half-neighborhood. Define C_c=λ_c[(D_+/N_+)−(D_−/N_−)] at L_c, which is strictly negative by the separated-width order. The residue on each simple branch is asymptotic to C_c/(pA u^(p−1)), so even-p branches have opposite signs and diverge at rate |λ−λ_c|^(−(p−1)/p). At the critical value itself the quotient has an actual order-p pole with leading coefficient C_c/A. This is a local analytic bifurcation classification, not a claim that high p must or can occur for particular families.

