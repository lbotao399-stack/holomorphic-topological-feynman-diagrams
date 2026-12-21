# Global constructive projective fit for separated signed finite mixtures

This is an algorithmic corollary of the proved signed finite-grid wedge lower, not a new identifiability theorem or improved gap exponent. It applies to all anchor strata at once, including total signed mass zero and U0=0, using a fixed bounded positive width window, not widths tending to zero. The method is finite and certified but exhaustive in positions, intended for small fixed k and moderate resolution.

## Model and measured data

Fix k, annulus [a,b] with a>0, minimum ordered gap Δ, minimum absolute weight w_*>0, TV normalization Σ|w_i|=1 and first ordered weight positive. Assume the resulting class is nonempty. Put δ=min(1,Δ). Choose the predetermined separation-certified Chebyshev-angle grid z_j in the fixed inverse-squared width interval from SIMPLE_RANK5_SIGNED_MIXTURE_QUANTITATIVE_FINITE_GRID.md. Its raw wedge bound is
  max_j |det(F_μ(z_j),F_ν(z_j))| ≥ c δ^K ||θ_μ−θ_ν||,
with fixed explicit conservative gap exponent K and O(1+log(1/δ)) widths. Here F=(NN,DD), θ is the ordered location/weight array, and its Euclidean norm is used. This raw bound is the actual one proved before converting to projective sine distance.

Each measurement is a unit line representative y_j∈R² (either sign). Whenever the true vector F_*(z_j) is nonzero, its angular or sine error from y_j is at most ε. A true zero vector imposes no restriction and can be assigned an arbitrary ray, since its wedge with all rays is zero. No ordinary ratio chart is required, and no weight or anchor branch is selected from the data.

Define the residual
  R(θ)=max_j |det(F_θ(z_j), y_j)|.
Uniform TV gives ||F_θ(z_j)||≤B for all candidates. Hence R(θ_*)≤Bε, whether or not the true vector vanishes at an individual node. For any two vectors U,V in R² and any unit ray y, resolving each into components along y and its perpendicular gives
  |det(U,V)|≤||U|| |det(V,y)|+||V|| |det(U,y)|.
Therefore for any candidate θ,
  ||θ−θ_*||≤ (B/c) δ^(−K)[R(θ)+Bε].
Likewise the diameter of any residual sublevel R≤r is at most (2B/c)δ^(−K)r. This observable loss is deliberately unnormalized: if a candidate vanishes at a sampled width, it contributes zero there but cannot cheat globally because a nonzero raw wedge witness must occur at another sampled width. The argument also yields a posteriori error radii from achieved residual and a known reading-error bound, not just from a prior sampling calculation.

## Explicit constrained search with only O(η^−k) location tuples

Let S_x=b−a−(k−1)Δ≥0. Express positions using the k+1 nonnegative slacks
  s_0=x_1−a,  s_i=x_(i+1)−x_i−Δ (1≤i<k),  s_k=b−x_k,
whose total is S_x. Enumerate the simplex lattice s_i=S_x n_i/M_x with n_i nonnegative integers and Σn_i=M_x (if S_x=0 there is a single tuple). This preserves endpoints and minimum gap exactly. Rounding any admissible slack vector by flooring its lattice coordinates and distributing the leftover integers to the largest fractional remainders gives each slack error ≤S_x/M_x, hence ordered Euclidean location error ≤k^(3/2)S_x/M_x. Choose M_x so this is at most η. There are binom(M_x+k,k) location tuples, O(η^−k) for fixed k. Apart from the fixed positional offset, each x_i is a cumulative lattice index and belongs to the cache set a+(i−1)Δ+S_x q/M_x, 0≤q≤M_x; hence at most k(M_x+1) distinct candidate evaluations per width need to be tabulated.

For each location tuple and each allowed sign pattern σ with σ_1=+, set w_i=σ_i v_i and solve the small linear program
  minimize t subject to  v_i≥w_*, Σv_i=1,
  −t ≤ Σ_i σ_i v_i det(K(x_i,z_j),y_j) ≤ t  for every sampled j,
where K(x,z) is the known two-component atom response. This has k+1 variables and O(k+#widths) linear constraints; arbitrary signed total mass and near-anchor degeneracies require no special handling. Take the smallest objective over all tuples and sign patterns, allowing a specified optimization slack. If a weight lattice is desired instead of LP, a second simplex rounding of absolute weights is possible but costs O(η^−(k−1)) more search and is not necessary.

The best rounded tuple to the truth can use the exact true weights, so its exact residual is at most Bε+C_axis η, by uniformly bounded position derivatives of K on the fixed domain. If every cached wedge coefficient has absolute numerical error ≤τ, then the LP residual for every candidate differs from its exact value by ≤τ, because the absolute weights sum to one. Including an overall optimization slack ξ, the chosen candidate has R≤Bε+C_axisη+2τ+ξ. Thus the deterministic guarantee is
  ||θ̂−θ_*|| ≤ C δ^(−K)(ε+η+τ+ξ).
Choosing all algorithmic tolerances of order ε yields the conditional projective Lipschitz rate. No branch classification, unknown moment extraction, or absolute amplitude observation is needed. For fixed k the total search costs O(2^(k−1) ε^(−k)) small LPs (ignoring fixed constants/slack degeneracy and the logarithmic number of rows). This is a reproducible exhaustive algorithm, not a claim of efficient large-k scaling.

## Certified kernel coefficients without a pole-sensitive quadrature

Use the known positive Laplace densities in v=t^(−2) to evaluate each component G_i(z x²). Truncating at v=V costs at most G_i(0) exp(−V z_min a²). At v→0 the closed form is v^(−1/2) times an analytic function, so a small discarded interval costs a constant times its square-root length, or use v=u² substitution. At v=1 the piecewise rationalized integrals have uniformly bounded density: with p=min(v,1/v), 1−pz²≥1−pz and ≥1−z in their internal z-integrals, so their denominators are canceled enough by the listed (1−pz)/(1−z) factors to bound by constant multiples of sqrt(z) or z^(3/2). In detail the N_+ and H_− integrands have factors (1−z)^4(1−pz)^3, while N_− and D_+ have (1−z)^3(1−pz)^4, each over (1−pz²)^7 times bounded polynomials. Thus a small cut around v=1 has uniformly small absolute mass. On the remaining finite bands p is uniformly separated from one, so their nested integrands have explicit continuous derivative bounds after the elementary square-root endpoint substitution; interval quadrature or derivative-controlled rectangles give certified accuracy. This uses no division by observed NN or DD amplitudes. If a ray itself is supplied to numerical precision, its normed error enters ε or τ through the same wedge bound.

The novelty relative to the earlier finite sampling theorem is the concrete finite constrained optimizer, safe projective residual and propagated computational tolerance, not a stronger inverse exponent, a smaller certified width count, or minimax optimality. All statements concern the fixed corrected averaged Gaussian rank-five response.

## A conditional branch-and-bound implementation for small k

The exhaustive spatial lattice can be replaced by a certified dyadic search with substantially better dependence on measurement precision at any fixed gap. Enclose the ordered location polytope in [a,b]^k and bisect boxes to side r. Reject empty intersections with the linear gap/location inequalities. For each nonempty box and sign pattern, find one representative in that intersection by a linear feasibility test; solve the weight LP there. Let t_hat be its approximate primal optimum, with objective/duality error bounded by ξ and kernel coefficient error τ. Uniform kernel Lipschitz dependence in positions gives that the LP objective anywhere in the box is at least t_hat−τ−ξ−C_axis r, because a fixed feasible weight vector can be moved to the representative and its wedge residual changes at most C_axis r. Reject the box if this lower bound exceeds the known true residual budget Bε. A box containing the true location/sign choice is never rejected. Keep τ,ξ=O(r) through intermediate levels and O(ε) at the stopping level r comparable to ε.

Any retained box's representative, together with its approximate LP weights, has actual residual at most Bε+2τ+ξ+C_axis r. At each level r≥ε, the inverse wedge bound consequently puts every such location representative in a ball of radius C δ^(−K)r about the true ordered location vector. An axis-aligned dyadic lattice of side r has at most C_k(1+δ^(−K))^k boxes meeting that ball (including the box diameter); there are only 2^(k−1) sign strata. Thus for data consistent with the specified noise/model class, the total number of approximate weight LPs is O(2^k δ^(−Kk)(1+log(1/ε))), up to fixed constants and cache/quadrature work: at each level one tests a fixed branching factor of children of the retained boxes. Return any retained representative and its fitted weights at the final level for O(δ^−K ε) error. This is a certified fixed-gap complexity improvement for small k, not an attractive worst-case guarantee as δ→0 (the explicit K is very conservative), and not a bound for arbitrary misspecified data. If there is no retained box, the supplied noise/model consistency claim fails under the certified tolerances.
