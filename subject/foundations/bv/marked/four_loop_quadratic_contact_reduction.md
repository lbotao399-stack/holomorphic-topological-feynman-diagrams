# Exact quadratic reduction of mixed four-loop Laman contacts

This is for the scalar ordered geometric \(H=T=1\) heat primitive, not a physical color-, interaction-, or operator-summed claim. Use \([dz]\wedge d'(\prod_e P_e)\): the exterior derivative acts on the anti-topological product before the holomorphic volume is wedged. Relative real orientation is standard \(d\operatorname{Re}z\,d\operatorname{Im}z\,du\) in vertex order. For a bare tight graph \(G\), its normalized polynomial \(A_G(\lambda)\) is the signed contact tested against \(\exp(\sum_v\lambda_v z_v)\) with \(\sum_v\lambda_v=0\), divided by \(i^{L+1}\pi^{2L+3/2}\) at loop number \(L\). To obtain the value on a Taylor monomial, multiply its source coefficient by the factorials of the powers.

## Exact outcomes

There are 13 simple unlabeled four-loop Laman graphs on six vertices. Their edge-sign symmetry allows 355 polynomial coordinates; the 8-dimensional multitheta contact is fixed as exact input and \(K_{3,3}\) has zero allowed dimension. The remaining system has 347 coordinates and exact affine dimension **five**. Six graphs are completely determined, including these non-multitheta examples (sorted edge order, root 5):

| Edge set | \(A_G\) |
|---|---|
| \(03,04,13,15,24,25,34,35,45\) (three ears on the three edges of a central triangle) | \(0\), though its edge-sign jet space is nonzero |
| \(03,05,14,15,24,25,34,35,45\) | \(\lambda_0\lambda_1\lambda_2(2\lambda_0-3\lambda_1-3\lambda_2+4\lambda_3-6\lambda_4)/45\) |
| \(02,04,13,15,24,25,34,35,45\) | \(\lambda_0\lambda_1(10\lambda_0^2+\lambda_0\lambda_1+18\lambda_0\lambda_2+2\lambda_0\lambda_3+22\lambda_0\lambda_4+2\lambda_1\lambda_4+8\lambda_2^2+20\lambda_2\lambda_4+4\lambda_3\lambda_4+12\lambda_4^2)/90\) |
| \(02,05,13,15,24,25,34,35,45\) | \(\lambda_0\lambda_1(\lambda_0\lambda_1+2\lambda_0\lambda_3+2\lambda_0\lambda_4+2\lambda_1\lambda_2+2\lambda_1\lambda_4+4\lambda_2\lambda_3+4\lambda_2\lambda_4+4\lambda_3\lambda_4+12\lambda_4^2)/90\) |

The two other determined graphs are the input multitheta and \(K_{3,3}\). The first nonzero polynomial above has a separate exact selected-edge check below.

The **triangular prism is provably nonzero** without evaluating its two unknown parameters. Put \(0,1,2\) and \(3,4,5\) in the two triangles, matching \(03,14,25\), and use edge order \(01,02,12,03,14,25,34,35,45\), root 5. Then
\[
[\lambda_0^3\lambda_1]A_{\rm prism}+[\lambda_0^3\lambda_4]A_{\rm prism}=-4/45.
\]
Equivalently the pairing on \(z_0^3(z_1+z_4)\) divided by \(i\pi^{19/2}\) is \(-8/15\).

Five ordinary polynomial coefficients can parameterize the residual freedom: those of \(\lambda_0\lambda_1\lambda_2^2,\lambda_0\lambda_1\lambda_2\lambda_3,\lambda_0\lambda_1\lambda_4^2\) for the crossed multitheta with sorted edges \(04,05,14,15,23,24,25,34,35\); and those of \(\lambda_0^3\lambda_1,\lambda_0^2\lambda_3\lambda_4\) for the canonically relabelled prism with sorted edges \(01,02,03,12,14,25,34,35,45\). Root 5 in both. The ordinary-jet affine matrix in the [exact replay](verify_four_loop_quadratic_contact_reduction.py) has invertible \(5\times5\) homogeneous part. Only two directions of this identity system affect the prism. The [exact crossed-master calculation](crossed_multitheta_elementary_periods.md) independently fixes the three crossed directions, so the two prism jets are the only remaining unknown values.

## Quadratic identities and signs

Use convergence and locality for sparse mixed heat primitives and insertion of proper tight-subgraph contacts, as proved in the companion angular BPHZ note (or the standard Schwinger-face locality/factorization of Wang–Williams [arXiv:2407.08667v3](https://arxiv.org/abs/2407.08667v3)). Quadratic anomaly relations are standard; see Gaiotto–Kulp–Wu, [Higher Operations in Perturbation Theory](https://arxiv.org/abs/2403.13049), Section 3.5. The new calculation here is the finite exact reduction with the decorated diamond generator, not priority for the identity.

Let \(H\) have seven vertices, ten edges, Laman sparsity, and minimum degree at least two. Its primitive derivative factors as a sum over proper tight induced \(S\), inserting their local contacts in the projected quotient primitive. The local holomorphic normal-delta derivatives act by Leibniz on the outside edge coefficients and test; the cutoff-independent quotient primitive gives the global distribution. Apply \(d'\) again. Since \(d'^2=0\), the resulting sum of tight contact compositions vanishes. If the quotient is not sparse its projected wedge is identically zero (an overfull subgraph has an anti-topological top wedge of one-forms all annihilating the common weighted Euler vector). Minimum degree two excludes tight six-vertex subsets, and odd-loop vanishing removes sizes three and five. The surviving terms are a size-two edge contracted to a bare four-loop quotient, and a size-four diamond contracted to a diamond. The edge contact is \(A_{\mathrm{edge}}=2\); the bare diamond is \(2\lambda_y\lambda_z/3\) on its two side sites when ordered center, first two-edge path, second two-edge path. The at-most-two quotient derivatives in a diamond-pair term are evaluated by the exact multitheta Dirichlet-current formula.

Move the internal edges of \(S\), in their inherited order, to the front. The sign is the parity of this edge-buffer permutation since each propagator has degree one. After evaluating the local block contact, \(d'\) on the quotient passes the even anti-topological internal degree \(2(|S|-1)\) with positive sign. In regrouping the holomorphic volume and corresponding real coordinates, anchor changes and vertex permutations have the same determinant sign on the holomorphic volume and the real orientation (three real components per vertex), so they cancel. Moving quotient holomorphic volume past the internal anti-volume is even. Use the inherited-to-canonical edge permutations of both factors with their signs. Reversing an undecorated edge is even as a pullback \(P(-p)=P(p)\); a holomorphic derivative in the reversed displacement contributes its usual \((-1)^k\). At a normal variable \(z_s-z_{s_0}\), use \(\lambda_s+\sum_e \epsilon(s,e)\partial_e\) in the internal contact polynomial, where \(\epsilon\) is \(+1\) if increasing \(z_s\) increases the chosen quotient edge displacement, \(-1\) otherwise. The plus sign is ordinary Leibniz on the test jet defining the contact polynomial. Quotient sources sum the sources of all vertices collapsed together. Choose a degree-three internal anchor for a diamond so that both degree-two sites supply independent normal coordinates. Both normalization products are \(i^6\pi^{11}\) (total loop number four in either channel), so divide by this common factor.

## Exactness of the elimination

Delete one edge from each seven-vertex Henneberg class, keep min-degree-two sparse graphs, remove duplicates: this yields 60 underfull classes used in the system, 18 with diamond-pair driving terms. A five-vertex lower-loop check tests the edge/volume signs against the known diamond. For each unknown graph, automorphism averaging projects degree-four monomials onto its edge-sign character; the computed basis reaches the exact Molien dimension, so no characteristic-zero unknown is discarded by modular sampling.

Rows evaluated at fixed source configurations have rank 342 modulo the verified prime 1000003. The denominators of the equations are invertible there, so this is a characteristic-zero rank lower bound. Rational reconstruction proposes one particular solution and five independent homogeneous generators. The replay does **not** assume they are rational lifts: it checks every one of the 60 source-polynomial identities coefficientwise over \(\mathbb Q\) on all six solutions (360 exact polynomial checks). The exact ordinary-jet matrix proves independence. This certifies the affine dimension of this audited system and all its forced claims. Extra identities not used here could determine the residual values but cannot change the already forced quartics. The script's optional --json flag prints the normalized polynomial particular and five null directions on every graph. The prism identity is an exact nonzero affine row annihilating both prism directions.

## Independent exact selected-edge check

Take the asymmetric three-ear graph with sorted edge set \(03,05,14,15,24,25,34,35,45\), root 5. Select mark 35. Put \(x=z_3\) for its displacement and \(y=z_4\). Test with \(z_0z_1z_2z_3\) times a bump equal to one near zero. By the selected-edge reduction for tight graphs, take all other propagators to time zero first. Indeed \(d'\) on the rest would insert a proper tight block; after multiplying the smooth selected edge its quotient has top anti degree and vanishes by the common weighted Euler annihilator. Thus the following is a direct calculational route to the signed contact that does not use any quadratic-elimination coefficients.

The time-zero first branch moment on a leaf test \(z_v\) for endpoints 0 and \(p\) is
\[
\int |v|^{-3}|p-v|^{-3}(u_v\bar z_p-u_p\bar z_v)z_v\,dv
=-4\pi u_p/|p|.
\]
Schwinger completion of the square gives perpendicular second moment \(2\sqrt\pi\int_0^\infty(p')^{-1/2}e^{-p'|p|^2}dp'=2\pi/|p|\); pairing the alternating factor with \(z_v\) gives \(-2u_p\) times that variance. The ears at 0,1,2 use \(p=x,y,y\) respectively. The core wedge calculation reduces to
\[
\int J(x,y)u_y^2 |y|^{-5}|x-y|^{-3}dy=\frac{4\pi}{3}\frac{u_x\bar z_x}{|x|^3},
\qquad J=u_y\bar z_x-u_x\bar z_y .
\]
Use Schwinger exponents \(5/2,3/2\) and variables \(B=s+t,\alpha=t/B\). Conditional on \(x\), \(y=\alpha x+\xi\), with real variance \(1/(2B)\). Then \(E[J u_y^2]=\alpha u_x\bar z_x/B\). The Gaussian volume gives \(\pi^{3/2}B^{-3/2}\); the resulting Schwinger weight is \(B^{1/2}\alpha^{3/2}(1-\alpha)^{3/2}\). The \(B\) integral gives \(\Gamma(3/2)[\alpha(1-\alpha)|x|^2]^{-3/2}\), leaving a uniform auxiliary interval and the displayed coefficient. The alternating numerator is kept combined throughout, avoiding a spurious separate divergence at \(y=x\).

Multiplying the three ear moments, core result, and \(z_x\) gives \(-256\pi^4 u_x^2|z_x|^2/(3|x|^4)\). Its normalized heat average is \(-512\pi^4/45\) from the angular factor \(1/3-1/5=2/15\). The mark index \(7\) (zero based) gives the exterior sign \((-1)^7\). The successive path wedge orders \(05,03;\ 15,14;\ 25,24;\ 45,34\) require four swaps from the inherited order, of total positive parity. Moving the mark two-form and moving the packed vertex two-forms are even. The heat factor is \(-\pi^{3/2}\), the four wedges give \((\pi/8)^4\), and holomorphic/anti volume grouping gives \((-2i)^5\). Thus the prefactor in this convention is \(-i\pi^{11/2}/128\), yielding
\[
\langle d'U_G,z_0z_1z_2z_3\rangle=4i\pi^{19/2}/45
\]
with the left holomorphic volume understood as above. This exactly matches the normalized quartic coefficient \(4/45\). At fixed marked time all unmarked limits are dominated on this test: each ear's \(\int |B(p,v)z_v|dv\) is uniformly bounded, and the core \(\int |B(x,y)|dy\le C/|x|\) balances the factor \(z_x\). Both bounds follow from homogeneity and local integrability at the two distinct endpoints using the alternating numerator. Rescaling all displacements by the square root of the marked time proves dominated removal of the test bump. Thus this is an actual independent finite local coefficient, not a regulator-profile extrapolation.
