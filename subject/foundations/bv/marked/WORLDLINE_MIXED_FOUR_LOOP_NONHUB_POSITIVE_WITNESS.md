# Four-loop classification and a non-hub sign-definite contact

## Connected simple V=6,E=9 classification

The exact enumerator four_loop_euler_zero_classification.js checks all edge subsets and all relabelings. There are 20 classes. A nonempty proper connected vertex cluster gives a primitive-wedge obstruction precisely when it has at least 2(v_c−1) induced edges: for H=1 this is the Euler-top threshold, with oversaturation beyond it. It suffices to test induced subgraphs (adding any missing internal edges only strengthens the threshold). On these simple graphs the only possibilities are a K4, or a five-vertex set with at least eight edges. Counts: five have K4, five have the latter, three have both, giving seven identically zero exterior products. Six of these seven have an articulation: five have a pendant vertex (the other five vertices then have exactly eight edges), and one is K4 and K3 sharing a vertex. The seventh is 2-connected yet has K4. No other articulation is possible: after removing an articulation the nonempty groups of other vertices partition 5; the edge maximum for groups of sizes k_j is Σ binom(k_j+1,2). To reach nine edges requires groups 4+1 or 3+2, the former giving a pendant, the latter attaining its maximum only with K4 and K3 blocks.

For reproducibility the seven zero reps, in 0-based pair notation, are:
     
    01 02 03 04 05 12 13 14 23  (K4+five-set; pendant)
    01 02 03 04 05 13 14 23 24  (five-set; pendant)
    01 02 03 05 12 13 14 23 24  (K4+five-set; pendant)
    01 03 04 05 12 13 14 23 24  (five-set; pendant)
    01 02 05 12 13 14 23 24 34  (K4+five-set; pendant)
    01 02 03 04 05 15 23 24 34  (K4; articulation with triangle)
    02 03 04 05 12 15 23 24 34  (K4; 2-connected).
     
K3,3 is an additional symmetry-forced zero, independent of the proper-cluster criterion. Among the other twelve, K2,4 plus hub is the previously exact nonzero graph; the graph below is another provably nonzero case. The other ten are not classified as zero/nonzero here.

## Non-hub graph, one-dimensional contact tensor

Take core diamond hubs 0 and y, tips x,w, with extra two-edge path via a between 0,y and another via b between x,w. The ordered edge list and real vertex block orientation are
     
    [y,x,y−x,w,y−w,a,y−a,b−x,w−b],   (y,x,w,a,b),
     
with one holomorphic slot per block and the same normalized primitives as prior H1 packets. Write A=z_a−z_y/2, B=z_b−(z_x+z_w)/2, q=x−w and use the witness F=A B z_y z_q.

Exact arm swaps a→y−a and b→x+w−b force oddness in A and B, respectively, for the matched-profile contact functional; the edge and holomorphic signs cancel and real orientation reverses. They are affine only in each tested arm variable, but linear maps on the global independent vertex vectors. Choose a compact bump invariant under these involutions, together with hub and tip swaps. They generate a finite group (the arm involutions commute and are compatible with the hub and tip symmetries). In the core variables (y,q,p=(x+w−y)/2) the tip swap sends q→−q and fixes y,p, and the hub swap sends y→−y and fixes q,p. Both fix A,B and give sign − on the functional: the edge permutation swaps two core-spoke pairs and separately one of the two added-arm pairs. Real and holomorphic vertex determinants cancel in this graph-permutation computation. Degree four after the arm projections allows only AB times a core quadratic, A³B, or AB³. The last two are even under both swaps, and the core quadratic must be odd in y and q separately, so is proportional to z_y z_q. This narrows the entire quartic contact to a one-dimensional tensor, not merely to the eight-dimensional automorphism space of the abstract graph.

## Sign-definite exact integral proving nonvanishing

Use compact radial hub cutoff in y; first remove large internal cuts in a and b, then in x and w. The two short-arm integrations with centered linear insertions A and B have the same moment as the uncentered linear insertions (the constant conditional short-arm determinant integral is odd under increment interchange). The a arm gives −(4π/|y|)u_y/2 and the b arm gives −(4π/|q|)(−u_q)/2 in the indicated edge orientations. Thus together they supply −4π² u_y u_q/(|y| |q|). The remaining core short pairs give Δ(x,y)Δ(w,y) since their two internal wedge minus signs cancel; the direct y arm gives i_vω. The formal hub Ward, scalar conversion and negative χ' give the +i phase of the direct-first four-loop calculation. The additional minus above therefore predicts a negative imaginary phase if the remaining real integral is positive.

Rigorous cutoff removal uses the earlier short-arm bounds: an internally differentiated large arm cut is O(R^−1) with the raw shell bound, while a fully extracted arm with its linear insertion has O(1) absolute integrated majorant after determinant row replacement, uniformly in its hub displacement. At this stage the core variables are compact. The compact core product weighted by |z_y z_q| is uniformly absolutely integrable: away from its full collision, the only dangerous proper clusters are its two triangles, each with raw degree zero but with the y factor supplying one internal power (the annular angular subclusters are forests); at the full collision the bare nine-dimensional radial power for five primitives is −1, increased by the two test powers to +1. Apply the same proper-cluster charts on the unit shell after factoring these test powers. Thus both internally differentiated a,b terms vanish uniformly in the widths, and the two arm cutoffs can be removed first. Use centered position coordinates in those cutoffs so their derivatives are confined to the independent arm blocks; this position change has unit determinant.

After that removal the two added-arm scalars are bounded even where y or q is small. At bounded y, a large differentiated x or w shell of the remaining core has the same raw two-edge bound: weighted by one power of its local internal position it is O(1), without that power O(R^−1), then its cutoff derivative gives another R^−1. Its opposite (fully extracted) arm integrates O(|y|^−1) without a linear internal factor and O(1) with one, by the determinant gain. Split |q|≤|x|+|w|, and the direct hub factor times |z_y| is O(|y|^−1); the worst hub power is therefore |y|^−2, integrable. For the hub derivative itself y is away from 0 and both extracted arms have absolute integrability with zero or one internal power. All these bounds are uniform down to zero heat widths. Thus the canonical result agrees with the stated massless hub Ward integral by joint limit and cutoff-shape independence.

Write ℓ(p)=(u_y bar z_p−bar z_y u_p)/2, so the core pair numerator is ℓ(x)ℓ(w). At fixed nonzero y, represent the four passive massless radials on x,y−x,w,y−w by positive Schwinger mixtures, and 1/|q| by its positive Gaussian Laplace mixture. Fubini is justified by the absolute bounds just proved, using |u_q z_q|/|q|≤|q|. At each fixed set of mixture parameters, before the q tilt, x,w are independent isotropic Gaussians, means parallel to y, and real coordinate variances α,β>0. Tilt by exp(−t|x−w|²), t>0. Their new means remain parallel to y and q has mean κy for real κ. The cross-covariance and covariances with q, in the same scalar-per-coordinate convention, are
     
    c = Cov(x,w) = 2tαβ/[1+2t(α+β)] >0,
    A_q = Cov(x,q) = α/[1+2t(α+β)] >0,
    B_q = Cov(w,q) = −β/[1+2t(α+β)] <0.
     
The covariances follow from the rank-one update on the 2×2 scalar covariance matrix. The linear form ℓ annihilates y; its coefficient vector satisfies ℓ·ℓ=bar z_y²/4, ℓ·u=−bar z_y/2 and ℓ·z=u_y (bilinear Euclidean dot on complexified vectors). The covariance between u_q and z_q is zero by isotropy. Wick's formula therefore gives, under the normalized tilted Gaussian,
     
    E[ℓ(x)ℓ(w) u_q z_q] = u_y bar z_y [c κ² |z_y|²/4 − A_q B_q] .
     
The external factor u_y z_y leaves u_y²|z_y|² times a strictly positive bracket. It is strictly positive on open hub directions, and all mixture normalizations and radial factors are positive. Choose χ nonincreasing with a nonempty transition: −χ' is positive somewhere. Therefore the full scalar contact on F is nonzero with phase −i in the declared edge orientation. This is an exact sign-definite integral, not an evaluated closed period or numerical assertion. Together with the one-dimensional constraint, it proves the entire tensor is a nonzero scalar of this phase on that unique invariant sector. No other four-loop classes, external graph coefficients, or entry-10 reductions are inferred.