# Distinct articulation tree: unique parity allocation and an exact K4 moment

> **Normalization correction:** The block formula below includes the [original-measure articulation conversion](ARTICULATION_ORIGINAL_MEASURE_NORMALIZATION.md).


Extend [the common-articulation gluing calculation](DETACHED_K4_ARTICULATION_ODD_GLUING.md) by allowing shared articulation sites to be different. Take k detached blocks arranged on a rooted block tree, successively identifying one site of each child with its indicated parent site, with no other overlaps. Several edges of the block tree may use the same site on a block. Assume each participating block is unbalanced, has absolutely integrable standalone reduced low top form, and that its standalone real density is invariant under simultaneous sign reversal. These hypotheses hold for the singly reflected K4 blocks previously computed. The global root is attached by one high edge to an indicated site, and its nonzero real height is fixed.

## Contribution of distinct real sign correlations

Fix a reference edge time in the top block to one. For every other block allow a positive standalone radial time L_b and its own projective ratios. For a tree edge parent p to child b, the two standalone coordinates at the identified site satisfy y_{b,s}=sqrt(L_p/L_b) y_{p,s}. This defines a bijection between global coordinates (outside the null articulation hyperplanes) and product standalone coordinates restricted by equal signs across every pair of identified sites. The ratios L_b/L_p are recursively their squared coordinate ratios. The relative orientation on each sign chamber is a fixed global sign times the product of the shared signs across all tree edges. Indeed, choosing radial differences by the child reference times, the diagonal signed derivatives are −x_s/(2 L_b^{3/2}); ancestor variables are handled in tree order, giving a triangular Jacobian and positive other diagonal spatial scale factors. The hol cycle and real heat differential products are exactly the block pullbacks, as in the common-articulation proof, with no additional density factor. This applies even when one block shares different sites with its different neighbors.

For one tree edge its matching sign times its chamber indicator is exactly half the sum of its two endpoint signs (for signs ±1). Thus expand the product, choosing one endpoint at each edge; the closed-surrogate measure factor is 2^{1−k}, canceled by the original-measure factor 2^{k−1}. Each block with an odd number of chosen endpoints has zero signed moment by simultaneous reflection. On a tree the surviving allocation is unique if k is odd, and absent if k is even: a leaf must assign its edge away from itself, then eliminate it and toggle the required parity at its neighbor if that neighbor received the mark. Inductively any leaf's last edge is forced. The last vertex satisfies its parity if and only if the total number of edges k−1 is even. Equivalently this is the rank k−1 incidence system over F2. The resulting product is a product of standalone sign moments at the marked articulation sites, counting each occurrence (duplicate signs square away), **not** in general the product of the unmarked block amplitudes. With one common articulation, every surviving even count concerns the same site and all signs disappear, recovering the previous formula.

## Exact different-site moment for a reflected K4

For a standalone K4 with reference source (−1,+1,0,0), reflection only on edge 01, consider the moment marked by sign(x0) sign(x1). Write S=x0+x1 and Δ=x1−x0. In the signed real Gaussian, S is independent of the differences and has weight exp(−a S²); after conditioning the passive sites 2,3 at fixed endpoints, Δ has marginal weight exp(−C Δ²), with C the effective 01 conductance of the deleted direct graph. The conditional means are x2=x0+(v/u)Δ and x3=x0+(w/u)Δ, because the passive ordinary hol voltages solve precisely the same interpolation problem. In the exact low determinant there are two real linear factors

    v(x0−x3)−w(x0−x2),
    −u x2+u x3+v x1−v x3−w x1+w x2.

Both have conditional mean zero by substitution. Their conditional covariance is independent of x0,x1. Consequently the Wick numerator factor at fixed times is multiplied simply by the Gaussian mean of sign(S²−Δ²), with no missing conditional polynomial. After standardizing S,Δ to a rotationally invariant two-dimensional Gaussian, the wedge angle gives the multiplier

    1 − (4/π) arctan sqrt(a/C).

Use t=a/(a+C) in the exact reference reflected-edge integration. Its unmarked a weight is (1−t)² dt. The marked integration is

    ∫₀¹ (1−t)² [1−(4/π)asin sqrt t] dt
    = 1/3 − (4/π)(1/6) B(1/2,7/2) = 1/8.

The Beta expression follows from a direct integration by parts, taking the primitive −(1−t)³/3 and the derivative 1/(2√[t(1−t)]) of asin sqrt t. Thus the endpoint marked period is exactly 3/8 of the unmarked signed coefficient, with the same sign. Its normalized magnitude is 1/24.

## Three-block witness at two different articulation sites

Take three K4s in a path, gluing the two leaves to the distinct vertices 0 and 1 of the middle K4, and attach one high root edge to global site 0. In all three blocks reflect only the local 01 edge and choose the reference local divergence; global divergence at a shared site is the sum of its local contributions. The unique parity allocation marks only the middle block, exactly at both distinct active endpoints. The fixed signed coefficient has normalized localized magnitude (1/24)(1/9)²=1/1944. This differs sharply from the common-articulation value 1/2916 on the exact same local signed data.

The full physical image sum also has a nonzero example, without choosing a winning label explicitly. On a connected graph rooted at the fixed vertex the required even-profile parity constraints uniquely determine all tree D/N labels after arbitrary choices of the cycle-chord labels: solve the tree incidence parity equations from leaves toward the root. Tree gauge makes the image sum an invertible Walsh transform on the nine independent chord signs as in the previous K4 proof. The signed nonzero channel above therefore implies that one physical assignment has absolute localized amplitude at least 1/1944 (by the triangle inequality on the inverse transform). The narrow even tents again eliminate all other prefixes: any root-low term is incompatible or forces the located site to |x|=A; a free high real coordinate is suppressed; a disconnected unbalanced whole-site low set is killed by joined-block radial cancellation. The remaining connected unbalanced whole-site set on ten sites has r_H=9,r_R=10 and requires 18 low edges, i.e. the complete three-block path. Therefore at least one fixed physical assignment has nonzero complete inward lower-chain amplitude. The same E=19,n=10,h=9 high-pivot argument yields error <10^-6 at δ/A≤10^-460, strictly below 1/1944. This is a finite nonzero width guarantee, not a finite-width exact constant or a named winning label.

The replay check_distinct_articulation_sign_correlation.py verifies the unique parity assignments on finite paths and stars, the exact Beta ratio, and the normalized witness and finite-width comparison.

[Exact sign allocation and angular moment replay](check_distinct_articulation_sign_correlation.py).
