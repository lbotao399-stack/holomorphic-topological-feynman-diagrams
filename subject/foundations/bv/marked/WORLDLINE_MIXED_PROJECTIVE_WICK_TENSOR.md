# All mixed holomorphic dimensions: exact convergent projective Wick tensor

This extends the [H=1 projective Wick theorem](WORLDLINE_H1_PROJECTIVE_WICK_TENSOR.md) to every fixed H≥1 with T=1, for the same radial physical primitives and the ordered exterior Leibniz sum. It is not a formula for weighted individual marks or arbitrary pre-ear substitutions.

Let N=V−1, E the number of graph edges, L=E−N, and assume the physical critical condition EH+1=(H+1)N, equivalently HL=N−1. Set d=2H+1. For each radial primitive write its numerator as `b_e=i_(v(p_e))ω_e`, where `v=(bar z_1,...,bar z_H,u/2)` and ω_e is the edge anti-top volume before contraction. Their ordered wedge has critical anti-top degree `(H+1)N−1`; define the polynomial J by

    ∧_e b_e = J i_Eul ω,

with ω the ordered product of the N anti-top relative blocks. Coprimality of independent linear Euler coordinates, or the cofactor argument of the H=1 theorem, shows J is polynomial of degree E−1. For a homogeneous holomorphic f of degree HL, rooted incidence B, projective rates λ, and `Sλ=B^T diag(λ) B`, put

    Gλ(m)=∫_(R^{dN}) J(X) f(z) exp[−X·(Sλ+mI)X] dX.

This is the ordinary finite Wick Gaussian, with determinant factor π^(dN/2) det(Sλ+mI)^(-d/2); in each of the H complex directions the z/bar-z covariance is (Sλ+mI)^−1, and the real top covariance is half that matrix. Let C_(H,N) be the fixed volume conversion Ω∧ω=C_(H,N)dX; in interleaved real blocks `(Re z_1,Im z_1,...,Re z_H,Im z_H,u)`, it is `[(-1)^(H(H−1)/2)(−2i)^H]^N`. The complete scalar value is

    Λ(f)=(-1)^E C_(H,N) ∫_(Σλ=1) (∏λ_e^(d/2−1)) Gλ(0) dλ_1…dλ_(E−1).

The projective integral **after Wick evaluation** converges absolutely and represents the same contact even for arbitrarily diverging independent ratios of the original radial heat widths. It is a convergent universal representation of the full source tensor; it does not evaluate general periods.

## Proof of the H dependence

The structural arguments for Gaussian bump, rooted tree basis, max-tree path inequalities, precision/covariance and the finite-width Schwinger projective decomposition are unchanged from the H=1 theorem. In detail:

1. Ward integration by parts contributes `−(-1)^(EH)` when d'χ is written after the primitive wedge. Then `i_Eulω ∧ d'χ=(-1)^(EH)(Eulχ)ω`, because the anti-top total degree is EH+1. For χ=e^(−|X|²), Eulχ=−|X|²χ, so the product is +|X|²χ. Primitive signs give (-1)^E, and their Γ(d/2) factors are canceled by the radial Schwinger denominators. The projective Gaussian scale integral remains `∫_0^(1/m_0) s^−2 (−Gλ'(1/s))ds=Gλ(m_0)` with m_0=max λ_e/L_e; indeed `dN+(E−1)+HL=dE` exactly. Gaussian versus compact bumps is controlled by the uniform annular finite-order Ward bounds as before.
2. In the descending rate chamber fix any rank-deficient high-edge set of rank r and size e, and write c=N−r. A connected internal subgraph saturated or oversaturated in mixed anti-top slots has identically zero exterior wedge. Hence in every high rank-deficient cut not already of this identically zero kind, `(H+1)r−He>0` by summing positive margins of the nontrivial internal connected components. The last tree-coordinate Euler slot is outside every such high block, so computing J by that exterior cofactor and dividing by its external Euler coordinate does not affect internal degrees.
3. The e high primitives each contribute internal polynomial degree one. Their original He antiholomorphic differential slots can leave at most Hr internal antiholomorphic differentials; at least k=H(e−r) therefore give internal antiholomorphic position factors. For a monomial of Jf with internal degree e+δ, at most δ internal holomorphic factors can appear. Every nonzero Wick term must cross this tree cut in at least p=(k−δ)_+ pairs. This argument uses only the vanishing of bar–bar, bar–top and same-helicity covariances and holds across H independent complex directions. It remains true after polynomial division by the external Euler slot.
4. In a Wick term each paired tree covariance is bounded uniformly by C/max(q_j,q_k), where q_j are the maximum-tree rates. Thus only low–low pairs contribute a low denominator at a given cut. If D_low=dE−dN−e−δ is the number of low slots, the denominator exponent there is at most `(dc+D_low−p)/2`. The sorted-rate measure exponent plus one is d(E−e)/2. Their difference is at least

       [dr−(d−1)e+δ+p]/2 ≥ [(H+1)r−He]/2 > 0.

Each pair uses the larger of its two rates, so the exponents improve simultaneously across every cut by honest multiplication, with no overlapping-sector loss. When the high-edge subgraph already spans all N relative directions there is no low covariance exponent and the rate measure gives a strictly positive power. Every sorted sector thus admits an integrable massive uniform majorant; dominated convergence gives the formula.

For H=1 this reproduces the exact single-edge and prism signs in the separate audits. Odd loop rank still gives zero by the original top reflection theorem, which is compatible with the formula. The only assumptions imported here are the general mixed radial Ward cutoff/locality theorem and its finite-order shell bounds; no claims about general propagator perturbations are made.

## Consequences and an independent normalization

A critical graph with a bridge is exterior-zero unless it is the single-edge graph: deleting the bridge gives two component Euler margins summing to zero. At least one nontrivial component has nonpositive margin, which makes its exterior wedge zero. For an articulation separating two nontrivial pieces, the margins sum to one, so at least one of those integer margins is nonpositive. These statements do not turn generic tree subsets of a bridgeless graph into singular sectors; such subsets have a strictly positive rate margin.

The [separate H=2 theta (2,2,3) calculation](WORLDLINE_H2_THETA223_PROJECTIVE_NORMALIZATION.md) tests the sign and normalization without using a prior equality between iterated and simultaneous limits. It reproduces +128 π^(27/2)/15 on the indicated quartic.
