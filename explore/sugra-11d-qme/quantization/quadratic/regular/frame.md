# Absolute regular frame with a one-dimensional torus

Use the [two-parameter frame](puncture.md). The following is an upper bound by filtered complexes, sufficient for ruling out components. It does not assume a splitting of the full absolute cohomology.

Let $C$ be the [nonlinear scalar complex](../../odd/regular.md#the-scalar-differential), retaining the two translations $A_{0,0},D_{0,0}$, omitting the torus letter $A_{1,0}$, and **without the triplet**. Use all negative powers of $Y_{0,1}$ and ordinary nonnegative powers of every other form coefficient, including $Y_{1,1},Y_{0,2}$. For any subset of $5,7,9$ let $h$ be its sum. At principal weight $5T$ and total degree $d$ the upper bound uses just the cohomology of $C$ in the following weights:
$$
 \sum e=5T-d+7+h,\qquad
 \sum S=5T,\qquad \sum P=0 .
 \tag{1}
$$
Here $e$ is principal weight minus degree before support shifts, and $S,P$ are the two compensated weights of the three-square chart. All sums include signed powers. Thus there are no separate tests with $h=2,4$. We keep the degree-five differential in the argument.

## A Cartan presentation

Write $B$ for the fixed complex before horizontal projection, including the linear ghosts. The absolute regular frame uses the simultaneous $K$-basic complex of $\Lambda\mathfrak{sl}_5^*\otimes B$, with $K=SO_3\times\mathbb G_m$. In the auxiliary Cartan presentation take an argument $x$ in the rotation algebra and $u$ for the torus generator $t_0$, both of degree two. Write $s=\operatorname{tr}_3(x^2)$. Use invariant cochains, completed in the auxiliary arguments, and exterior generators $e_{2i-1}$ in the indicated degrees for $2\le i\le5$. The differential is
$$
  D-\iota_{x+u t_0}
       +\sum_{i=2}^5 p_i(x+u t_0)\partial_{e_{2i-1}},
 \tag{2}
$$
where $p_i$ denotes trace of the $i$-th power in the defining five-dimensional representation.

Here are details of this comparison for supported coefficients. Evaluate the arguments on the curvature of the $K$ component of the Maurer form, and the exterior generators on the trace transgressions between the flat full connection and that component. Use the horizontal substitution in $B$. Cartan's identity gives the curvature insertion in (2) and the transgression identity gives the four other differentials. The signs are chosen with $D-\iota$ in the Cartan complex. Evaluation is finite by frame dimension. Filter the source by the degrees of the arguments and the four exterior generators, and the target by horizontal frame degree. After internal cohomology the coefficient module is $H(B)$ with trivial connected $K$ action by Cartan insertion. In degree step one the remaining comparison is the scalar Cartan presentation of $H(SU_5/(SO_3\times U_1))$ tensored with this module.

For clarity, this scalar comparison is the homogeneous-space Cartan theorem. In the fibration with fibre $SU_5$ over $B(SO_3\times U_1)$ and total space homotopy equivalent to the quotient, the primitive generators of degrees $3,5,7,9$ transgress to the trace powers restricted from $BSU_5$. These traces generate the rational polynomial ring there by Newton's identities. In our case the first two restricted powers are
$$
       p_2=s+8u^2,\qquad p_3=3u p_2-30u^3 .
$$
They form a regular sequence in $\mathbb C[s,u]$. The last two belong to their ideal by [the trace calculation](../three-physical.md#two-closed-frame-forms). Thus the first two transgressions successively take the quotient by $p_2,p_3$ and the last two generators admit closed corrections by the transgression identity. Multiplying these closed corrections and the surviving curvature polynomial classes gives the full scalar comparison. This also proves it directly from the fibration spectral sequence. In particular the auxiliary-degree page after that step is bounded. The filtered comparison applies with completion: to remove a cycle in the comparison cone lift its leading boundary and repeat in strictly increasing auxiliary or frame degree. The corrections converge in the completed source and terminate on the target. At any fixed auxiliary degree we use only ordinary finite pole orders.

Choose corrected exterior coordinates $e'_7,e'_9$ closed in (2) by subtracting the indicated multiples of $e_3,e_5$. Replace $e_5$ by $e'_5=(3u e_3-e_5)/30$. Thus
$$
        D_{\rm aux}e_3=s+8u^2,\qquad D_{\rm aux}e'_5=u^3 .
$$
The other two exterior generators form independent tensor factors in this presentation.

## Eliminating pairs with rotation curvature

First work before imposing invariants, with $D_x=D-\iota_x$. It squares to minus the infinitesimal rotation action. Choose rotation- and torus-stable splittings, keeping a torus connection letter $\theta$ with $\iota_{t_0}\theta=1$ and $\iota_x\theta=0$. One can measure it by $-\partial_z X^z(0)/2$ on the adapted linear ghost. All first members $a$ of the other pairs can be chosen horizontal for $t_0$. Replace their second members by $D_xa$. These replacements therefore introduce no $u$. The ideal of any ordinary set of these pairs is preserved by $D_x$ and by $\iota_{t_0}$, since the square on the first members is an infinitesimal action on the same module. In particular the eliminated pairs do not leave a new torus insertion.

Here are the pair choices and the support comparison.

* Remove the sixteen tangent directions using the ordinary formal pairs, by the moving-frame connection change. The projected linear ghost is the transported connection. The additional right rotation and torus insertions on it are those of the stabilizing algebra. Equivalently one sets the sixteen frame coordinates and their $D_x$ images to zero. The frame coordinates are adapted $K$-equivariantly, so the square and insertion statements above apply.
* Use three even-first supported pairs for translations in $x^i$, six odd-first pairs for the linear rotation and shear ghosts against the six horizontal constant forms, and twenty-two odd-first pairs for the normal equations. These are the [invertible blocks](puncture.md#a-common-frame-for-the-triangle) over the completed $l,t$ frame. At zero auxiliary argument the support change is the ordinary one. With curvature each replacement differs by a multiple of the auxiliary ideal. On the completed Laurent row such a change is invertible by finite expansion at each auxiliary order, retaining finite poles at that order. This also covers the shift of the triplet by $x$.
* For the remaining ordinary pairs use the scalar comparison of [the regular calculation](../../odd/regular.md#removing-pairs), now keeping $\theta$ and with the rotations already paired. In the scalar form sector take the complementary coordinates to $dz\wedge d(q+H(z,y))$ as first members. On setting the ordinary pairs to zero at $x=0$, their differential equations give exactly the stated nonlinear lift, with the one extra linear parameter for the torus. The excluded rotation and shear components and the chosen twenty-two quadratic ghosts vanish on this lift. For the quadratic ghosts one may project away the rotation-invariant part since the linear normal map has no rotation-invariant image. The remaining linear pairs exist by the three-square adjoint calculation. Choose their first members vanishing on the lift. This is possible by lifting the linear generators of the kernel and subtracting their nonlinear restriction, using the independent scalar coordinates on the lift. The linear part is unchanged.

For ordinary pairs projection to their zero values is a chain map before restricting to invariant coefficients. For supported pairs use the inverse comparison multiplying by the product of odd-over-even residues. Their squares are infinitesimal actions on the first members. These terms either repeat an odd factor or cancel an inverse power in the simple residue, so do not change this inclusion. Multiplication by any coordinate of a supported pair kills its residue. Likewise the torus insertion on a second member gives the torus action on its first member, and kills the residue. Hence these comparisons also intertwine the torus operations on invariant cochains. To check that they remain equivalences first work modulo the auxiliary ideal, where the usual signed count for the supported pairs and the ordinary pair contraction apply. Then use the complete auxiliary filtration. All coordinate substitutions on the ordinary positive jets can first be made in the completion by deviation count. After the supported reductions the two weights and excess give finite count at every fixed auxiliary order as in the [regular comparison](puncture.md#a-common-frame-for-the-triangle). In particular this completion adds no terms on the prescribed components.

The surviving jet variables consist only of rotation scalars and $\theta$. All rotation dependence of invariant coefficients now uses $s$ since the adjoint representation of $SO_3$ has just its quadratic polynomial invariant. On torus-invariant horizontal cochains the resulting $D_x$ is independent of $\theta$: insertion of $t_0$ on its output vanishes by Cartan's identity. The element $\Omega_s=D_x\theta$ is horizontal and closed. Write $D_s$ for the differential on the horizontal invariant scalar coefficients. It is obtained by a derivation on the regular coordinates extended to the Laurent row, since the residue inclusion contributes no multiplication term. For the action on individual horizontal letters one first projects the torus connection to zero. In particular
$$
 D_s=D_0+\sum_{a\ge1}s^a D_a,\qquad
 \Omega_s=\Omega_0+\sum_{a\ge1}s^a\Omega_a .
$$
Here $D_0$ is the differential of $C$, and every $D_a$ is a derivation before passage to invariant Laurent coefficients. The curvature $\Omega_0$ consists of products of two scalar exterior letters times regular form coefficients. Indeed all the lifted scalar forms wedge to zero and the vector differential is the [scalar bracket](../../odd/regular.md#the-scalar-differential). In the torus component this uses only finitely many specific exterior letters. Thus $\Omega_0$ is nilpotent in the regular algebra.

## The two even substitutions

Apart from the two closed group factors the model has differential
$$
 D_s+(\Omega_s-u)\partial_\theta+
             (s+8u^2)\partial_{e_3}+u^3\partial_{e'_5}.
$$
We may eliminate the pair $\theta,\Omega_s-u$ and set $u=\Omega_s$. The substitution converges in $s$ because $\Omega_0$ is nilpotent. Now $s+8\Omega_s^2$ has nilpotent constant term and linear coefficient $1+16\Omega_0\Omega_1$, a unit. Its zero is the unique formal solution
$$
                   \sigma=-8\Omega_\sigma^2
$$
congruent to zero modulo $(\Omega_0)$. Indeed it is zero modulo $(\Omega_0)^2$ and lifts successively in this nilpotent ideal by the invertible derivative. Equivalently $s+8\Omega_s^2$ is a formal coordinate with this translated zero. This gives the second ordinary pair $e_3,s+8\Omega_s^2$. Both changes are made in the regular algebra before applying them to supported coefficients. They leave the supported scalar $Y_{0,1}$ unchanged. For either projection the kernel contracts by the ordinary pair comparison, or by the Koszul complex of multiplication by the new formal coordinate. In the latter proof first hold the other exterior transgression generators fixed by their finite filtration. On the complementary coefficients the new even coordinate is closed and is a nonzero divisor as a formal variable, so its two-term Koszul cone maps quasi-isomorphically to its quotient. This also works with Laurent coefficients at each formal order.

Consequently the remaining complex uses $D_\sigma$ and the exterior generator $e'_5$ with differential $\Omega_\sigma^3$. Filter by the presence of $e'_5$ first. For the internal differential filter by the number of scalar exterior letters. The correction $D_\sigma-D_0$ increases this count by at least three, because $\sigma$ is divisible by $\Omega_0^2$, of exterior count four, and a derivation removes at most one exterior letter. The first nonzero step is therefore precisely $D_0$, raising exterior count by one. This is a finite filtration at fixed degree and weights by the excess and weight bounds already given.

The three translation residues contribute six to degree minus principal weight. The other twenty-eight residues contribute zero and the one scalar support shift contributes one. Every group factor has principal weight zero and contributes its ordinary degree. These facts give (1). The computation permits higher differentials, including the degree-five transgression. It requires no independent vanishing tests for powers of the torus curvature.
