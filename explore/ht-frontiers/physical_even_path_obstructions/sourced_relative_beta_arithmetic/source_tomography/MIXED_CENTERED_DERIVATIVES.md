# Mixed physical source derivatives from one set of fixed-source sum bins

Use the established strict even-path full-width graph, with normalized Q(ξ,y)=E P(ξ+yV), y=1/g, P of degree at most seven, and V the sum of m independent uniforms in the peeled cube. The signed physical prefactor from the fixed-source chart is a common nonzero source-independent factor times g^(-m). Keep the original ξ,g fixed while measuring the eight disjoint original sum-bin labels. For the recovered polynomial and centered coordinates define L=ceil √m and
  μ=m/2, Z=(V−μ)/L, u=ξ+μ y, H(z)=P(u+yLz).
All formulas below use μ exclusively. No graph computation at a shifted source is needed.

From the same eight labels, any mixed derivative of total order a+b≤7 is the polynomial functional
  ∂_ξ^a(∂_y|ξ)^b Q = (yL)^(-a-b) E[(μ+LZ)^b H^(a+b)(Z)] .
Holding the centered source u instead gives
  ∂_u^a(∂_y|u)^b Q = y^(-a-b)L^(-a) E[Z^b H^(a+b)(Z)] .
Both identities follow by differentiation of finite polynomials. Higher total orders vanish for normalized Q in (ξ,y) or (u,y), not necessarily for physical differentiation in g.

For directed label intervals, linearly combine the same exact inverse bin matrix with either displayed target row. The common raw-radius amplification order for uncentered derivatives is Θ(y^(-a-b)m^((b−a)/2)), compared with Θ(y^(-a-b)m^(-a/2)) for nonzero centered derivatives, at fixed a,b,y as m grows. Indeed the standardized moment matrices and their inverses are uniformly bounded by the earlier Gaussian-bin convergence theorem. The normalized uncentered row divided by μ^b tends to the row for E H^(a+b), which is nonzero. The centered row is bounded directly. Matching lower bounds hold among arbitrary measurable domain readouts: test with H(z)=z^(a+b) in the uncentered case; its derivative expectation is proportional to E V^b, of order m^b. Use the same test for centered even b; E Z^b has strictly positive limiting value. For centered odd b, instead take H=z^(a+b+1), provided a+b≤6; then E Z^(b+1) has strictly positive limit. In every such test each label has magnitude at most a fixed centered absolute moment. When a+b=7 and b is odd the centered functional vanishes identically by symmetry.

## Physical g and the prefactor

At fixed ξ one has ∂g=−y²∂y, and at fixed u one has D_g=∂g+μ/g² ∂ξ=−y²(∂y|u). Acting on a physical amplitude I=Cg^(-m)Q, with C fixed by graph normalization, define the prefactor-corrected operator D_g+m/g (or ∂g+m/g at fixed ξ). It satisfies (D_g+m/g)^b I=Cg^(-m)D_g^b Q, because the derivative of the prefactor cancels at every iteration. An exact conversion from the already recovered y derivatives is
  (−y²∂y)^b = (−1)^b Σ_(j=1)^b [b!/j! binom(b−1,j−1)] y^(b+j) ∂y^j
for b≥1, by differentiation and Pascal's identity (the zeroth power is the identity). This also distinguishes genuine physical g derivatives from formal y coefficients.

At a simple physical zero on a branch ξ_*(g), the useful centered readout gives
  dξ_*/dg = y²[ μ + (∂y|u Q)/(∂u Q) ] .
The prefactor drops out on the zero. The centered numerator avoids subtracting two separately measured quantities of order μ, while the denominator is the same source derivative. Thus the correction to μ y² is better conditioned at the numerator level. No uniform bound on the slope ratio follows without a certified lower bound on |∂u Q| in the specific threshold neighbourhood.
