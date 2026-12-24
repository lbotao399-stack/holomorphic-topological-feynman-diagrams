# Irreducible H2 wheel: rank-two auxiliary-rate angular master

Consider H=2,T=1 with four rim vertices 1,2,3,4 and root 0. The core skeleton is W4 with all four spokes and rim 1−4 replaced by one centered two-edge short path, and bare rims 1−2,2−3,3−4. The physical core is simple critical N=9 **relative** vertices (10 total), E=13, L=4. Its effective skeleton has four relative vertices, five degree-one short residual forms and three degree-two bare primitives. The effective graph W4 has no 1- or 2-vertex separator: deleting the central vertex and any one rim leaves a connected rim path, and otherwise the center connects the remaining rim vertices. The physical subdivision vertices have already been eliminated by their exact short-path transfers. This is not a one-midpoint or two-hub separating kernel.

Assign centered short colors (1,1,1,2,1) on the spokes in rim order followed by 1−4. Take surviving core source z_(1,2)^3. Attach two balanced off-diagonal scalar pieces of the previously normalized type to the opposite bare rim differences p=x₂−x₁ and q=x₄−x₃. They supply the two angular densities bar z_(p,1)z_(p,2)/|p|² and bar z_(q,2)z_(q,1)/|q|², up to the explicit piece constants. The resulting larger physical graph is critical L=8. Below we calculate a **fixed-base-rate conditional Wick master**, not its integral over the original wheel rates.

All computations below are at strictly positive fixed wheel rates. They do not invoke an interchange with integration in the original base rates.

## Rank-two master at any fixed base rates

Let S be the strictly positive base reduced Laplacian, G=S^−1, and p,q their incidence columns. For independent differences p,q define A=pᵀGp, B=qᵀGq, C=pᵀGq and γ=C²/(AB)<1. The two extra rates t,s change the determinant by D=1+At+Bs+(AB−C²)ts. Woodbury gives the covariance as a bivariate multiaffine numerator divided by D. For two off-diagonal angular factors |p|^−2,|q|^−2, no extra rate power appears. Every grouped Wick monomial is a finite sum of

    ∫_0^∞∫_0^∞ t^m s^n D^(-ν) dt ds
      = A^(-m−1) B^(-n−1)
         B(m+1,ν−m−1) B(n+1,ν−n−1)
         · ₂F₁(m+1,n+1;ν;γ).

Here m,n are nonnegative integers and ν exceeds each of m+1,n+1: with k covariance pairs ν=d/2+k and each numerator has degree at most k separately in either rate. Integrate t via the first beta, then substitute Bs=v/(1−v) to obtain Euler's second beta/hypergeometric integral. If C=0 it reduces to the product of independent betas; if C≠0 the two rates really couple. This exact closure is stronger than “another Schwinger parameter”: only one cross-ratio-like covariance invariant survives after the separate scale factors.

## Explicit wheel master and rigorous non-beta obstruction

Choose bare edge order (1,2),(2,3),(3,4), then short edges (0,1),(0,2),(0,3),(0,4),(1,4). Use relative rim anti/top blocks in rim order, with H2 bare numerator i_vω and stripped short numerator i_(e_i)i_vω. Define the effective cofactor J by ∧ effective forms = J i_Eulω (fixed relative ordering). In this subsection all constant primitive normalization, external angular-piece constants, and the base Gaussian mass π^(10)/det(S)^(5/2) are stripped. This cleanly specifies the exact sign/phase being tested without equating a conditional master with a full physical period.

At equal base rates, det S=45 and for p=(1,2),q=(3,4) the rational impedance entries are A=B=8/15, C=−2/15, γ=1/16. Their Gram determinant is strictly positive. The nonzero z_(1,2)^3 core source has 22 effective cofactor monomials. With the two opposite off-diagonal auxiliary numerators included, the conditional joint numerator over D^(19/2) has degree 4 in each rate and exactly 25 nonzero terms (value −53/12150000 at t=s=0). Integrate t by Beta and put Bs=v/(1−v), then v=1−z². The exact remaining rational integral is

    ∫_0^1 z^8(1089z^6+47610z^4+439225z²−1384500)
           /[555984000(z²+15)²] dz
      = 823070663/3891888000 − (2225√15/10296) atan(1/√15).

The exact replay builds the primitive wedge from incidence, checks the rational inverse of the updated Laplacian, performs the independent Wick products, and verifies this rational integrand and antiderivative. The angular master is strictly negative: writing √15 atan(1/√15)=Σ_(k≥0)(−1)^k/[15^k(2k+1)], the odd truncation through k=3 gives the negative upper bound −191/555984000. Its arctangent coefficient is nonzero, and the arctangent itself is transcendental by Lindemann's theorem: if its nonzero angle were algebraic then its e^(2i angle) would be transcendental, but that exponential equals (1+i/√15)/(1−i/√15), which is algebraic. Thus at these rational rates the normalized master is not an algebraic-coefficient sum of products of the **uncoupled beta masters** at γ=0 (the indicated integer and half-integer beta ratios there are rational). This is an actual surviving coupling in an irreducible-core Wick coefficient, rather than merely finding a nonzero Gram off-diagonal. It says nothing by itself about sign, closed form, or arithmetic of the entire period after integrating all base-wheel projective rates.

Exact replay: `ht-contact-irreducible-H2-wheel-rank-two-auxiliary-rate-master-replay-2026-12-21.py`. Scope is the fixed physical unweighted exterior and the explicitly stripped conditional normalization; no arbitrary mark weights or full wheel period claims.

### Rank-k extension: finite exact integration-by-parts recurrence

For k linearly independent added incidence vectors form their positive definite Gram matrix G in the inverse base Laplacian metric. The determinant polynomial is Δ(t)=det(I+diag(t)G)=Σ_S d_S t_S with d_S the strictly positive principal minors (d_∅=1). At fixed base rates it is comparable to Π_i(1+t_i), so the moment I_m(ν)=∫_(R_+^k)t^m Δ^(−ν) dt has the sharp independent indexing condition ν>m_i+1 for every i (m_i>−1). For each i, integrate the derivative of t_i t^m Δ^(−ν) with cutoffs: boundary vanishes under the same condition, and t_i∂_iΔ≤Δ controls the differentiated term. This yields the exact sparse pair of recurrences

    I_m(ν)=Σ_S d_S I_(m+χ_S)(ν+1),
    (m_i+1) I_m(ν)=ν Σ_(S containing i) d_S I_(m+χ_S)(ν+1).

They apply directly to the determinant-adjugate Wick numerators. They supply an orderly rank-k closure relation without assuming k coupled angular variables factor into one-midpoint masters. If the p_i are linearly dependent this sharp indexing argument does not apply, because some principal minors vanish and the full-product comparison is lost; this recurrence is asserted only where the actual moment integrals converge. The explicit rank-two wheel calculation is the first nonzero worked obstruction in this branch.