# Digon-tree profile formula, non-star fixed-label switch, and subdivision no-go

In the original normalized scalar-profile setup, subdividing one branch of a digon does not produce a simple-graph version of its top lower-chain amplitude. There is nevertheless an exact non-star multigraph extension: any finite rooted tree of free sites can be doubled edge-by-edge into digons and attached to one fixed positive anchor. Its full physical amplitude has a precise subtree parity rule and a multiplicative leaf-path profile kernel.

## Degree obstruction to literal subdivision

For a connected graph with one fixed anchor and n integrated vertices, h=E−n ordinary hol cycle rows. The scalar-profile real wedge has degree E, so together the form has degree E+h=2E−n. The real-space times inward-facet domain has dimension n+E−1. They agree precisely at E=2n−1. Subdividing d branches adds d edges and d free vertices while leaving h unchanged. It therefore raises the domain dimension by 2d but the available form degree by d. There is no nonzero top component of that same scalar-profile lower problem for any d>0. Restricting an auxiliary insertion to supply missing differentials or inventing extra edges is a different setup, not an exact extension of the bare subdivision. Locally the resulting simple triangle also falls one edge below the detached unbalanced degree condition (m=3, r_H=2, r_R=3 require m=4).

## Exact formula on a rooted tree of doubled edges

Let the free-site base be a rooted tree with root u, k edges directed parent→child, and attach the fixed positive anchor r to u by a single high bridge. Replace every tree edge e by parallel a_e,b_e directed in the same way. Use tree gauge a_e and r→u direct. Set every physical chord b_e to N, and determine the remaining physical edge labels uniquely by the even-profile parity equations along the rooted spanning tree (solve leaf to root). When the nonroot outdegrees in the base tree are all even, this simply gives every a_e D and the high label (−1)^(k+1). All sources below are encoded by arbitrary complex subtree currents λ_e, equivalently by taking the free divergence differences of these assigned oriented currents, up to the invisible bridge transfer. Let g_v be even bounded continuous profiles.

For an oriented edge e, let d_e be the number of base edges strictly below it, and let path(v) denote the directed route from u to v. Write Y_e independent with probability density W_1(y)=(1/4)min(1,y^-2). If any d_e is odd, the complete original normalized inward lower chain is exactly zero for all these even profiles. If all d_e are even, it is exactly

    K = ε_orient (∏_e λ_e)
            [ 1_{k odd} ∏_v g_v(0)
              − E∏_v g_v(A ∏_{e∈path(v)}Y_e) ].

The empty path at u gives g_u(A) in the second product. The parity condition is equivalent to every nonroot vertex having even child count: each nonroot rooted subtree then has an odd number of vertices, and conversely the odd-size condition recursively forces even child counts. This formula includes all lower facets, not a selection of signed low prefixes.

## Direct derivation and orientation character

The same-image chart of any doubled pair is killed by its two-edge real wedge and hol cycle row, as in the star proof. Thus just the tree-gauge chart with every b_e reflected remains, with physical coefficient one. Its normalized hol angle rows are ±λ_e dα_e, where α_e=b_e/(a_e+b_e). At fixed angles and pair Gaussian heat variables define U_e,V_e as in the star, now equal to x_parent/√s_e and x_child/√s_e respectively, with s_e=a_e+b_e. The ratios Y_e=V_e/U_e relate spatial sites by x_v=x_u ∏path(v)Y_e. The ordinary lower a/b faces thus aggregate at the smallest allowed |x_u|: the maximum over e of |U_e|√[ε/min(α_e,1−α_e)] divided by the absolute product of Y on the route to its parent. This tends to zero at fixed generic Gaussian coordinates. At the lower high-bridge face x_u tends to +A, as in the star. Upper time constraints are eventually inactive pointwise in both face maps; all variables equal zero only on null sets. The same bounded-profile full-Gaussian domination proves the joint cutoff limit.

At fixed root coordinate and angles, the Jacobian from the per-edge (s_e,x_child) variables to its two real heat variables is triangular under parent-first ordering. Each diagonal determinant has sign sgn(x_parent), exactly the single-digon determinant. Converting x_u to its absolute radial value contributes the additional root sign. The orientation character on a root sign σ sector is thus

    σ^(k+1) ∏_e sgn(Y_e)^d_e,

up to one fixed constant. Conditional on α_e and ratio Y_e the sign of U_e is uniform by simultaneous reversal of its two Gaussian coordinates; across edges these signs remain independent. The consistency conditions that each sign U_e match the induced parent sign cost exactly 2^-k for either root sector. This condition does not bias the ratio law, already computed in DIGON_STAR_HIGH_FACET_PROFILE_KERNEL.md; the independent Y_e law is W_1. The a/b faces each have normalized root heat mass 1/2, and the positive-u high-root face has full mass and the opposite inward orientation. The original real factor 2^k cancels the 2^-k compatibility mass exactly.

At the a/b faces all profiles evaluate at zero. At the root-time face the even profiles depend only on |Y_e|. In either case the independent sign of each symmetric Y_e kills the contribution if its character exponent d_e is odd. If all exponents are even the character disappears, the two radial sectors give the odd-k indicator, and the stated formula follows.

## Explicit non-star single physical assignment and broad profile switch

Take base edges u→v, v→w, v→z, w→p, w→q, so k=5 and p is depth three. This base tree is not a star; both v and w branch, and nonroot child counts are even. Use both edges on each pair in order (D,N), the high root edge N, all λ_e nonzero and fixed, and every real profile constant one except at p. Set

    g_{p,τ}(x)=1/2+τ[exp(−(x/A)^2)−1/2],     −1≤τ≤1.

All profiles are nonnegative continuous and have broad real scales. The exact physical bracket is τ[1−E exp(−(Y_1Y_2Y_3)^2)]. Since P(|Y|≥1)=1/2, the deficit is at least 2^-3(1−e^-1)>1/16. Thus τ=+1 and −1 give strictly opposite signs of the **same actual full image-summed amplitude** at this fixed graph and source, each with normalized magnitude >|∏λ_e|/16, while τ=0 gives exact cancellation. No shrinking profiles or unknown physical label selection is involved. The independent product can also be computed by one real integral: log|Y_e| has density (1/2)e^(-|s|), and its three-fold convolution is e^(-|s|)(s²+3|s|+3)/16. Insert exp(−e^(2s)) against this density. This is an exact one-dimensional profile dependence, not a simple-graph result.

The replay check_digon_tree_profile_switch.py verifies the degree defect, exact depth and parity count, and log-density normalization.
