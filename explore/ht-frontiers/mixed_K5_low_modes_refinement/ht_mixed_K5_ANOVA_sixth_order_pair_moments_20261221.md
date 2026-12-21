# Sixth-order up to logs, using only pair moments of degree two per site

Same physical compact product chart and physical half edge yu as
[the lower-order compact projection method](ht_mixed_K5_ANOVA_projected_finite_moments_20261221.md). No
fixed-period endpoint, runtime, or removed-rim approximation is claimed.
Keep all independent compact chart, density and metric assumptions.
The assertion below requires certified moments to separately summable
tolerance and directed arithmetic, and bounded geometry/density on
the retained chart.

Take the endpoint ANOVA expansion f_e=m_e+a_e^i+a_e^j+b_e,
with b_e zero conditional mean separately at either endpoint.
For a triangle, the product expectation is exactly the sum of:
1. product of means;
2. opposite-edge mean times each shared-site covariance;
3. for each edge ij, the term
     E[b_ij a_ik^i a_jk^j];
4. E[b_xy b_xu b_yu].
Proof of (3)-(4): the triple of all endpoint-only projections
has zero expectation (a singleton selected site). For exactly
one b, terms using site k either integrate a singleton at k or
use both projections at k and then E[b]=0. With two b's sharing
i, any endpoint-only choice on the opposite edge leaves one of
the b's other endpoints as a zero-conditional-mean singleton.
This is exact for arbitrary square-integrable edge factors with
finite product moment, without symmetry between edges.

On site i let V_i be the centered polynomial space of degree
<=2 in its two chart coordinates (dimension <=5), with a well-defined ideal
orthonormal basis e_{i,l}. Let P_i be the exact L² projection.
Use edge moments
 c_{ij}^{i,l}=E[f_ij e_{i,l}],
 C_{ij}^{l,r}=E[f_ij e_{i,l}e_{j,r}].
The latter equals the same moment with f_ij replaced by b_ij,
by independence and centering. Use the dot expression for
covariance from the previous proof. Replace (3) by the exactly
contractible signed bilinear expression
   sum_{l,r} C_{ij}^{l,r} c_{ik}^{i,l} c_{jk}^{j,r}.
This adds only a <=5×5 table per edge-cell, no three-site
conditional quadrature. Null polynomial directions must be
removed explicitly or compact boxes chosen with nonsingular
site laws; unstated floating-point inverses are not sufficient.

The physical cut pair factors have pure endpoint third
derivatives O(1+d^(-2)) away from collision, in addition to
mixed second derivatives O(1+d^(-1)). For an ordinary pair
compose the smooth positive compact function of chord length
and heights with the Euclidean chord norm; kth norm derivative
is O(d^(1-k)) through k=3. For the half pair, under the positive
beta mixture associated to its squared factor, the regularized
chord variable is sqrt(1-T+TD), D=d²/4. For T>=1/2 it is a
constant-factor regularized norm of the same chord; its kth
site derivative is bounded by C(1+d^(1-k)) uniformly in T.
For T<1/2 it and the denominator stay separated. Finite beta
mass allows differentiation at d>0, and the positive square
root of the resulting squared factor preserves these estimates.
Constants depend on compact height/metric bounds.

Therefore for b_ij use H_ij=C min(δ,δ²(1+1/d)), by the exact
four-corner identity and Lipschitz fallback. For R_ij^i =
||(1-P_i)a_ij^i||₂ use C min(δ,δ³(1+1/d²)) via quadratic
Taylor competitor and projection optimality. As before near
cells use the Lipschitz alternative and chart separation means
whole-box separation. R and H positive envelope sums over a
neighbor cell, uniformly in the shared fixed site cell, are
O(δ³ log(e/δ)) and O(δ²), respectively. This follows from
local 2D area growth O(r²) and dyadic integration of 1/d² or 1/d.
The exact shared-site covariance dot error sums to
O(δ^6 log²(e/δ)). Each one-b contraction replacement error
is bounded by H_ij times one residual norm R_ik^i or R_jk^j
times an O(δ) endpoint factor. Indeed the telescoping
difference contains exactly one projected residual, and the
other projection has L² norm no larger than its original
a (bounded by Cδ); endpoint cell independence handles the
product of L¹/L² norms. Neighbor sums for H and R factor
after conditioning their common endpoint cell, so this error
sums to O(δ^6 log(e/δ)).

The omitted all-b term sums to O(δ⁶): each H is at most
Cδ²/(d+δ) on the bounded chart, interpreted via comparable
chart-center separation and the Lipschitz fallback. For a
triangle of points take its smallest pair distance r and
largest R. The middle is at least R/2. On dyadic scales
r<=R above δ, choosing the smallest pair (three options),
the associated independent site volume at fixed anchor is
O(r²R²), while the kernel denominator contributes at most
O(1/(r R²)). Sum first over r<=R (O(R)) then over R;
the absolute sum is finite. At scales below δ fold into
the first dyadic rung of size δ; identical counting applies.
This proves the needed uniform product regularization bound
through all multiple coincidences in the actual compact chart.

Conclusion: projected pair means and signed weighted moment
contractions of at most quadratic order per site yield a
two-sided compact approximation with total analytic residual
O(δ⁶ log²(e/δ)) under the stated uniform assumptions. The
preceding quartic proof alone cannot auto-improve: an
independent symmetric cube with f_xy=1+xy, f_xu=1+x,
f_yu=1+y has exactly +δ⁴/9 departure from the
mean-plus-covariance formula when each coordinate is uniform
on [-δ,δ]. The bilinear projected term captures this leading
mixed correction. Site rim and certified moments still require
separate error budgets, so this is not a quantified whole-period
complexity or a new fixed-period numeric result.
