# Complete all-odd-terminal divergent-half-power cancellation at the interior spectral point

Use the one-moving-height tree and actual signed source channel of [the general one-moving-height tree formula](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md). Let N=2k+1≥5, with distinct circle pins such that Z=0 is an interior image value and radial W-pushforward f(T), T=|Z|²=1−q, has an analytic germ at T=0. In particular the nonantipodal interior-origin shapes covered by the transported simplex-section triangulation have this property. Let ε=1+σ, initially positive near σ=−1 on a chosen continuation sheet from σ>0.

Index the Wick terms by p=k−j (0≤p≤k). Let c_j=(2k)!/[4^j j!(2p)!]. The undifferentiated term is
G_p(σ)=∫ f(T) q^−p c_j [(1−p/k)t^(2p−1/2)−(p/k)t^(2p−3/2)] (1+t)^−(k+1/2) dT,
t=σ q.
The spectral density is Σ_p ε^p ∂_σ^p G_p(σ). For p=0 the second bracket coefficient is zero. These formulas follow from the integer radial Stieltjes power r=p+1: the derivative order is p, Γ(r) cancels the Stieltjes p!, and the two Wick binomial coefficients have ratio b_j/c_j=p/k. The undifferentiated q-exponent has been simply grouped into q^−p t-powers.

## Lower primitive before differentiating

Choose a small fixed real T cutoff δ>0, so the outer integral is analytic in ε=0 (including at q=0 by the corner integrability estimates). On the inner part, directly use D=1+t=ε+(1−ε)T. Then q=(1−D)/(1−ε), T=(D−ε)/(1−ε), t=−(1−D). The half-powers of t differ by a minus sign; for continuation from the upper half-plane the common phase of t^(2p−1/2) is −i (the lower choice merely conjugates the fixed phase). Hence the integrand after this substitution, excluding a common fixed phase, is
c_j (1−ε)^(p−1) D^−(k+1/2) f((D−ε)/(1−ε)) ×
[(1−p/k)(1−D)^(p−1/2)+(p/k)(1−D)^(p−3/2)] dD.
The analytic factor of D^−(k+1/2) is analytic in D and ε in fixed small complex disks, for every p. Expanding it in D and integrating each monomial gives an exact convergent decomposition
G_p(σ) = analytic germ + (common phase) c_j ε^(1/2−k) B_p(ε).
Indeed division by n+1/2−k is always permitted (no logarithmic resonance), and the upper endpoint ε+(1−ε)δ stays in a nonzero neighborhood with an analytic choice of every half-power. The lower endpoint D=ε supplies the half-power part. Absolute uniform convergence follows from the analytic D radius and a smaller fixed cutoff; the same reasoning gives analyticity of B_p and permits exterior p derivatives.

For a fixed density coefficient a_r in f(T), let b_{p,r,ν} be its coefficient in B_p at ε^ν. It is zero for ν<r and is a polynomial in p of degree ≤ν−r. To prove the degree bound, its factor f contributes exactly a_r(D−ε)^r(1−ε)^−r, homogeneous of degree r in D and ε aside from the analytic denominator. The front factor (1−ε)^(p−1−r) contributes polynomials in p of degrees at most its Taylor orders. In the square bracket the D^u coefficient is
(−1)^u [ binom(p−1/2,u) + (p/k)(binom(p−3/2,u)−binom(p−1/2,u)) ].
This too has degree ≤u: the unit shift difference drops degree by one, paying for the p/k. Coefficients of combined homogeneous degree ν in (D,ε) thus have p-degree ≤ν−r; their lower primitive evaluations preserve this degree because the denominators n+1/2−k do not depend on p. Summing r≤ν shows the total B_{p,ν} has degree ≤ν in p.

## Full-row Vandermonde cancellation

Apply ε^p ∂_σ^p=ε^p ∂_ε^p to the half-power at ε^(ν+1/2−k) before summing p. It multiplies that coefficient by (ν+1/2−k)_(p,falling)=(−1)^p(k−1/2−ν)_p, preserving its exponent. Also
c_{k−p}=c_k (−1)^p (−k)_p/[(1/2)_p p!].
Consequently the row after summing over p is a multiple of
Σ_{p=0}^k [ (−k)_p (k−1/2−ν)_p / ((1/2)_p p!) ] B_{p,ν},
with B_{p,ν} a polynomial in p of degree at most ν. Expand this polynomial in falling factorials p_(d,falling), d≤ν. For each such term set p=d+m. After taking out the first d Pochhammer factors, the remaining finite series is ₂F₁(−k+d,k−1/2−ν+d;1/2+d;1). Chu–Vandermonde gives (1−k+ν)_(k−d)/(1/2+d)_(k−d). It is zero for every 0≤ν<k and d≤ν, because the product starts at the nonpositive integer 1−k+ν and contains zero. Thus **all** divergent half-powers cancel, including the formerly unresolved off-diagonal entries: the actual C_N has locally
C_N(σ)=A(ε)+√ε B(ε)
with A,B analytic germs. There are no logarithms from this interior analytic-density regime.

This does not assert that B(0) is nonzero for every N or geometry. The [seven-terminal split-equilateral example](SEVEN_TERMINAL_HEIGHT_TREE_PHYSICAL_BRANCH.md) establishes that it can be nonzero. The physical odd-terminal prefactor ℓ=−σ is analytic nonzero at σ=−1, so it preserves any actual nonzero half-power. The argument is specific to the algebraic Wick sum of this tree; it is neither a rank theorem nor a statement for antipodal/boundary-origin degenerations, whose radial densities need not be analytic.
