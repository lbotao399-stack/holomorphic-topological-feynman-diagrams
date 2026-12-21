# Two-terminal separator reduction of mixed projective Wick periods

Consider a critical connected H≥1,T=1 graph whose edges split into p pieces G_i sharing exactly two hubs and no other vertices, each piece connecting the hubs. Use the fixed unweighted exterior Leibniz form and physical radial primitives. Put the source hub at 0 and other hub at y. Each piece has E_i edges and n_i internal vertices; then N=1+Σ n_i, E=Σ E_i, d=2H+1, HL=N−1. Choose grouped edge order versus the original with the degree-H permutation sign tracked, and order relative blocks (hub followed by the internal blocks of pieces in order). Decompose a holomorphic test into finite sums of products of piece polynomials and a hub polynomial; linearity suffices.

The result is an exact reduction of the projective period to a finite sum of products of **single-piece shape periods**, with known beta/gamma scales and explicit exterior and covariance factors. A common shape Mellin regulator is used only if individual piece shape terms have poles; its combined limit exists and is the canonical period. This is not the assertion that every individual factor has a finite unregularized value.

## Conditional hub forms and orientation

At fixed projective rates write λ_(i,e)=μ_i ρ_(i,e), with Σ μ_i=1, Σ_e ρ_(i,e)=1. The Gaussian in the internal coordinates of distinct pieces factors conditionally on y. Let M_i(ρ) be the Dirichlet internal precision, R_i(ρ)>0 its scalar Schur effective conductance between the hubs. At piece scale μ_i, the conditional real mass is π^(d n_i/2) μ_i^(−d n_i/2) det(M_i)^(-d/2), accompanied by exp(−μ_i R_i |y|²). Conditional means are linear in y and independent of μ_i; every Wick covariance supplies one factor μ_i^−1. These statements follow from solving the rooted Gaussian block completion, using holomorphic covariance twice the real coordinate covariance, as in the general projective theorem.

Extract all internal anti/top slots from each piece's wedge. The residual form on y has degree D_i=H E_i−(H+1)n_i; Σ D_i=H. If any D_i<0, the global cofactor omitting hub du cannot be filled and the whole polynomial J vanishes. In the nonzero case all D_i lie in [0,H]. The residual each piece is annihilated by i_(v(y)): decompose the piece's common Euler identity by maximum internal form degree. An internal contraction cannot create that maximum internal degree, hence the external contraction kills the max-internal component. This remains true after Gaussian conditional expectation and in each individual covariance-scale coefficient, since distinct powers of μ_i separate. Thus for each chosen tuple of Wick contraction counts ℓ_i, the product residual hub form is a polynomial multiple of i_(v(y)) ω_y, with no singular division: the same cofactor/coprime-Euler-coordinate argument applies to this H-form.

For a fixed order, define ν_i as the canonical internal anti/top volume of the piece. Write its max-internal part as ν_i∧ℛ_i, reserving R_i for the scalar conductance. The regrouping from the original wedge supplies the actual primitive permutation sign (-1)^(H·number of inversions), and regrouping internal volumes contributes (-1)^(Σ_(i<j) D_i(H+1)n_j). Moving the final degree-H hub form back to the front contributes no further sign because H(H+1) is even. All scalar moments thereafter inherit the original general Ward prefactor (-1)^E C_(H,N). This rule calibrates the reduction for signed tensor values, not just absolute magnitude.

## Closed Dirichlet scale elimination

For the hub cofactor missing du_y, every internal piece cofactor uses precisely n_i top differentials and no hub top differential. Each edge contraction removes either its top or one antiholomorphic slot. Thus among its E_i primitive coefficient factors exactly E_i−n_i are top positions and n_i are antiholomorphic positions. If k_i is the piece's holomorphic test degree, the count of internal Wick contractions in a term obeys

    ℓ_i ≤ min(n_i,k_i)+floor[(E_i−n_i)/2].

The μ_i exponent plus one after the piece conditional mass, source pairing and Schwinger measure is

    a_i = d(E_i−n_i)/2−ℓ_i
        ≥ D_i+n_i−min(n_i,k_i)+( (E_i−n_i) mod 2 )/2 ≥0.

The equality case need not be regularized. It would require D_i=0 and every primitive coefficient to be internally paired (all n_i anti positions with source factors, and every top position paired). For D_i=0, the fixed-y scalar max-internal cofactor is a polynomial that vanishes identically at y=0: at that value its internal volume has full degree and is killed by internal Euler contraction. Thus at least one of its primitive polynomial factors is external, even after shifting conditional means, and the equality-case fully internally paired coefficient is zero. Consequently a_i>0 on every surviving term.

The remaining hub polynomial after quotient by the hub Euler slot has homogeneous degree E+HL−1−2Σ ℓ_i. Its Gaussian y integration contributes the factor (Σ μ_i R_i)^(-Σ a_i), by critical dE=dN+(E−1)+HL, with a finite sphere/Wick moment at unit Gaussian precision. Expand that finite hub polynomial into monomials before integration, so its coefficient is a finite sum of products of piece functions. Then the exact scale integral is

    ∫_(Σ μ=1) (∏ μ_i^(a_i−1)) (Σ μ_i R_i)^(-Σ a_i) dμ
      = [∏ Γ(a_i)/Γ(Σ a_i)] ∏ R_i^(-a_i).

One elementary verification is to use one positive gamma variable per piece, integrate the independent exponential `exp(−Σ t_i R_i)` both directly and after t_i=s μ_i, and cancel the global Γ(Σ a_i). No coupling between the remaining shape variables survives this step.

## Precise shape limit

For a compact truncation of every piece shape simplex, the formula above gives an ordinary finite linear combination of products of independent lower-dimensional shape integrals. To handle boundaries without presuming termwise cancellation, introduce the factorizable common regulator `Π_(i,e)ρ_(i,e)^ε` with real ε>0. The full absolutely convergent projective tensor from the universal Wick theorem is multiplied by a factor ≤1, and tends to its original value by dominated convergence. For sufficiently large ε the expanded piece shape terms are separately integrable. Each conditional covariance or mean is a rational function of rates with denominator det M_i; R_i is the ratio of the full rooted tree determinant of G_i to det M_i. Both are positive graph polynomials: for M_i identify the two hub vertices into one grounded vertex and use the spanning tree polynomial there; direct hub-to-hub edges become loops and are ignored for M_i. On each descending shape sector, maximum-tree factorization makes each such polynomial a monomial in ordered ratios times a real-analytic unit strictly positive on the closed ratio cube. Thus finite Wick terms, determinant/rate fractional powers and Mellin factors become finite sums of monomials in ratios times smooth analytic units. Repeated Taylor subtraction makes their Mellin integrals meromorphic near ε=0, constructively. Larger real ε gives the initial absolutely convergent identity; continuation of the finite sum then agrees with the full regulated projective integral down to ε→0 by dominated holomorphic dependence for Re ε>0. The combined limit exists. Individual shape poles may cancel and must not be reported as independently finite effects.

For θ subdivisions each piece is a path, the relevant source has ℓ_i=k_i=n_i, and a_i=d/2−k_i; the reduction specializes to the exact theta product and its beta normalization. For general pieces it does not evaluate the remaining two-terminal shape periods or assert any number ring. The statement is for the specified exterior Leibniz graph sum and does not apply to marked graph/color weights, arbitrary pre-ear regulators, or a width-changing summand alone.

### Independent all-theta normalization crosscheck

For three path pieces of lengths k_i+1 with Σ k_i=2H, select alternating source indices as in the theta witness. In edge reciprocal variables s_e=1/λ_e, each Gaussian arm determinant is D_i=Π s_e/S_i with S_i=Σ s_e in that arm. Internal mass plus the alternating holomorphic pairings gives D_i^(d/2+1). The reciprocal projective Jacobian Π s_e^−2 and edge weight Π s_e^(−d/2+1) cancel every per-edge power. Intra-arm simplex volume leaves S_i^{k_i}/k_i!, and the hub Gaussian contributes the global positive factor π^(d/2)/(8 [Σ_i 1/S_i]^(d/2+1)) once its u_y²/4 factor is inserted. Hence the scalar rate integral is

    ∫ (Π_i S_i^{k_i−a}/k_i!) (Σ_i S_i^−1)^−a Ω_S,
    a=d/2+1.

Inverting the three S_i projective variables again gives the elementary Dirichlet integral with indices d/2−k_i, which sum to a. The complete magnitude is

    [2^(Hd−3) π^{d(H+1/2)}/Γ(d/2+1)] Π_i Γ(d/2−k_i)/k_i!,

identically the established theta value. The H=2 fixed-order sign is independently replayed in the theta223 audit and yields +128π^(27/2)/15. This calculation checks the gamma/scale normalization without assuming generic separator pieces are separately absolutely integrable.

See the [convergent general contact master](WORLDLINE_MIXED_PROJECTIVE_WICK_TENSOR.md) and [independent H2 theta normalization](WORLDLINE_H2_THETA223_PROJECTIVE_NORMALIZATION.md).
