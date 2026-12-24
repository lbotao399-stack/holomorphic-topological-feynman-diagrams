# Fourth-order compact ANOVA using only finite edge moment tables

Continuation of [the preliminary compact conditional expansion](ht_mixed_K5_conditional_ANOVA_fourth_order_20261221.md).
All variables/scopes refer to the corrected real physical mode-zero
pair kernels on bounded independent site chart cells, not the full
period or an already replayed numerical endpoint.

For each site cell X_i, let V_i be the span in its normalized
L² law of centered chart coordinates (dimension at most two).
Take an orthonormal basis e_{i,l}, dropping exact null directions.
Let P_i denote orthogonal projection onto V_i. For edge ij set
  m_{ij}=E f_{ij},  c_{ij}^{i,l}=E[f_{ij} e_{i,l}].
If the two incident edges are ij and ik, their exact shared-site
covariance was <a_ij^i,a_ik^i>. Orthogonality gives
  C_i = sum_l c_{ij}^{i,l} c_{ik}^{i,l}
       + <(1-P_i)a_ij^i,(1-P_i)a_ik^i>.
Thus the rigorous directed error in replacing covariance by a
rank-at-most-two dot product is the PRODUCT of the two individual
projection residual norms. It is not a one-factor first-order
error. Estimate each residual by choosing any affine competitor,
as orthogonal projection is optimal.

On a site chart box of diameter δ, an endpoint conditional mean
is uniformly Lipschitz with the edge's own Lipschitz constant.
Always choose the constant competitor for residual ≤ Cδ. If the
two occupied edge cells are separated by d>cδ, choose the
first-degree Taylor polynomial in the shared site coordinates,
then average its coefficients over the other endpoint. The same
pure-site Hessian bound C(1+1/d) as the mixed bound holds by
differentiating the Euclidean chord metric twice at either site
and using the same compact kernel/positive beta mixture argument.
Subtract the cell mean to produce a centered linear competitor;
orthogonal center subtraction decreases L² norm. Therefore
  ||(1-P_i)a_ij^i||₂ ≤ C min(δ, δ²(1+1/d)).
Use directed Hessian bounds (or Lipschitz fallback) as finite
local error constants. The exact spanning choice may instead use
unnormalized centered moments and Gram pseudoinverse, but a
directed implementation must never assume conditioning: choose
one stable explicit basis on nonsingular boxes and revert to
the valid one- or zero-dimensional subspace elsewhere.

For the full far+near summation let r_ij be this norm bound.
For each fixed shared site cell and all other cells, positivity
and 2D local volume growth give sum_j mass_j r_ij = O(δ²)
uniformly. Far uses integrable 1/d and near uses O(δ²) site mass
times O(δ). Since j and k are independent, the weighted sum over
their boxes of r_ij r_ik factorizes into the two such sums, so
the total covariance projection error is O(δ⁴). This applies
also to all simultaneous near edges, with no independence
assumption on ij and ik observed edge factors themselves.

Consequently the fourth-order compact enclosure needs only
three pair means and at most four first weighted moments per
edge-site pair cell, plus site density moments for the basis.
No pointwise conditional function or joint triple integral is
required, aside from the already bounded signed triple residual.
Fixed-cell formula uses the positive product of means, three
signed products of a mean and a two-component dot, and symmetric
outward error from triple residual and covariance projections.
At distributional-chart boundaries or exact near-degeneracy
the method requires an explicit Lipschitz-fallback coefficient;
the result assumes compact chart density/metric bounds. Two-site
moment quadrature and a certified finite runtime are still
independent engineering obligations. This is a method, not a new
global bracket or assertion of speed at fixed numerical budget.
