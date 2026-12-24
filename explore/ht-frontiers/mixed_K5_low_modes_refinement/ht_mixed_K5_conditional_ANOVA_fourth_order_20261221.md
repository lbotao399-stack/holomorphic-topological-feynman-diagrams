# Conditional-covariance quartic compact scheme (method only)

Use the corrected fixed K5 physical pair factors F_xy,F_xu,F_yu
in the positive mode-zero factorization, with the half edge yu.
Fix a compact product chart with smooth coordinate maps, heights
bounded below, bounded site densities relative to chart area,
and partition into product site cells of side at most δ.
Each cell is equipped with three normalized independent site laws;
zero-mass cells are discarded. Treat the local cell mass separately.

Write each edge f_ij=μ_ij+a_ij^i+a_ij^j+b_ij, where μ_ij is its
cell mean, a_ij^i=E[f_ij|i]-μ_ij, a_ij^j likewise, and b_ij has zero
conditional mean separately at each endpoint. Put Z_ij=f_ij-μ_ij.
For edges sharing site i,
 E[Z_ij Z_ik]=E_i[a_ij^i a_ik^i]
exactly, by conditioning i and independence of the other sites.
Thus the product cell integral, divided by the positive cell mass,
is the product of the three means plus three exact conditional
covariances times their opposite edge mean, plus E[Z_xy Z_xu Z_yu].

The last term admits a sign-free computable bound without third
joint moments. Expand Z=A+b, A=a^i+a^j. The expectation of the
all-A product is zero: every monomial chooses one endpoint of
each triangle edge. No site can receive all three choices, so some
site receives precisely one centered factor (and independence
kills that monomial). Every surviving term has at least one b.
Rather than expand all seven terms, telescope the products
Z_xy Z_xu Z_yu-A_xy A_xu A_yu; the absolute expectation is bounded
by the sum of three sup-b times products of two sup-Z or sup-A.
With common edge Lipschitz constant L and chart cell diameter δ,
one may use |Z|<=2Lδ, |A|<=2Lδ and |b|<=4Lδ. When ij cells are
separated, the exact four-corner conditional identity
 b_ij(x,y)=E_{x',y'}[f(x,y)-f(x,y')-f(x',y)+f(x',y')]
gives |b_ij|<=M_ij δ² for an enclosing mixed Hessian bound.
Thus each term has a computable, direction-safe bound
 4L²δ² min(4Lδ,M_ij δ²)
before multiplication by the cell mass. Combine with directed
signed intervals for the three covariance integrals, never
with an unsigned estimate that could reverse a covariance sign.

In the fixed physical compact kernel each ordinary pair is smooth
in chord length and positive height away from coincidence; its
mixed site-coordinate Hessian is at most C(1+1/d) off d=0. This
follows from the Euclidean norm Hessian and bounded first and
second derivatives of the positive compact functions of distance
and heights. The half pair has the same bound via the approved
beta mixture: for beta parameter >=1/2 the shifted chord square
is >= half physical chord square, and for beta parameter <1/2
all differentiated denominators are separated. The beta factor
has finite total mass. The mixed derivative conclusion also
follows by composing the cut pair square formulas with a square
root, bounded away from zero on the same compact chart.

On far pair cells with distance >cδ, sum 1+1/d uniformly, using
the 2D site chart's local O(r²) area growth (in the physical compact
chart), site-density bounds, and the integrability of 1/d. This
gives O(δ^4) after positive cell mass summation. On near pair cells
the summed mass is O(δ²) and the Lipschitz fallback gives O(δ³)
cell-integrand error, hence O(δ^5). The union of simultaneous-near
cells causes no additional loss: use edgewise positive summation.
Therefore, *if the edge means and conditional covariances are
independently certified to sufficiently small summable error*,
the whole compact product has a fourth-order additive enclosure.
This is a structural improvement on a quadratic compact independent
Finner upper, not a measured speedup or an equality on whole K5.
Numerical implementation requires one-site conditional mean functions
for the three pair factors and certified covariance pairings. Ordinary
pair mean tables alone cannot supply these covariances. Radial rim,
preexisting masks, and endpoint composition are unchanged.
