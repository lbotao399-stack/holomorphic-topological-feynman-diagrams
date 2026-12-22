# Two-vector transport on nineteen gauge letters

Use the integrated transport complex with $40+h$ derivatives at vector degree $h$. The [enumeration](two8.py) leaves at most **137** ordinary colour types for $H^2(d_X)$ at nineteen gauge letters. In particular the following three types have zero cohomology.

| Colour | Corner deletion | Dimension $d$ in the first test | Horizontal shape in the first test |
|---|---|---:|---|
| $(5,5,5,4)$ | $(5,5,4,4)$ | 1 | $(4,4,4,4)$ |
| $(8,5,3,3)$ | $(7,5,3,3)$ | 3 | $(6,4,4,4)$ |
| $(9,6,4)$ | $(8,6,4)$ | 5 | $(5,5,5,5)$ |

The [remaining list](two8.log) includes $(10,6,3)$ and $(12,6,1)$. This support bound gives no multiplicity for a surviving type.

## Four coordinate functions in degree two

Take a corner deletion $\rho$ with vanishing [one-vector integrated cohomology](shear8.md) at eighteen letters. The scalar exact sequence permits unrestricted derivatives on the last scalar since its possible kernel at degree two comes from that degree-one group. Integration by parts off that scalar gives the point complex of vector fields fixing the origin. Use kinematic type $\nu=\rho^\top$. The [usual fixed-frame argument](scalar-one.md#reduction-to-the-stabilizer) alone only gives injection through degree one, because the bad locus for four gradients has codimension two.

Introduce a scalar label space $L=U\oplus W$ with $\dim U=4$ and $\dim W\ge18$. A positive scalar jet assignment is linear on $L$ and the polynomial coordinate functions carry covariant labels in $L$. By polarization a putative nonzero point class in type $\nu$ is detected by a copy of $V=S_\nu L$ in the point cohomology. Take its representative equivariantly under $\mathrm{GL}(L)$ by complete reducibility. Add the abelian label algebra
$$
                         \mathfrak n=\operatorname{Hom}(U,W)
$$
acting both on the cochains and on the additional tensor factor $V^*$. Its infinitesimal action replaces a label in $U$ by one in $W$ and commutes with transport. The equivariant representative is closed for the sum differential. It stays nonzero in total cohomology since projecting to label cochain degree zero recovers the original class.

**Restriction of the total complex.** Restriction to independent $U$ gradients is injective in degree two for this enlarged complex. First restrict to the open where the $W$ gradients map $W$ onto the five-dimensional cotangent space. The complement has codimension $\dim W-4\ge3$ and the cochain terms are free over these gradient variables. Hence cohomology with support there starts in degree at least three.

On each maximal-minor chart for the $W$ gradients, choose a right inverse to their map. The label algebra then splits over the coordinate ring of those gradients into translations of the four $U$ gradients and maps from $U$ to the kernel of the $W$ gradients. The translation operators have extra commuting terms acting on higher $U$ jets and $V^*$. These terms are independent of the $U$ gradients and locally nilpotent. Conjugate them away by the exponential of their linear combination with coefficients the negatives of the $U$ gradients, a finite operation on each polynomial. The kernel summand commutes with this change. The translation complex now computes ordinary algebraic de Rham cohomology of the space of four gradients, tensored with the remaining variables. On the independent locus the fibre is $\mathrm{SL}_5$ modulo an additive vector subgroup, so has the same cohomology through degree two as affine space. Indeed the fibration has affine fibres with local sections, and $\mathrm{SU}_5$ has vanishing first and second cohomology.

This calculation applies on all chart intersections. Compute label cohomology before transport and use the Čech complexes of these charts. This gives the claimed injection on further restricting to independent $U$ gradients. The two restrictions factor through the open of independent $U$ gradients without a condition on $W$, proving the assertion there. Homogeneous components can be taken after the injections for the full polynomial complexes.

**Label degrees.** Compute transport hypercohomology on this last open first, writing $M_s$ for the result in degree $s$. The total-degree-two terms lie in
$$
 H^p(\mathfrak n,V^*\otimes M_s)
       =\operatorname{Ext}^p_{\operatorname{Sym}\mathfrak n}(V,M_s),
 \qquad p+s=2 .
$$
Only $\mathrm{GL}(U)\times\mathrm{GL}(W)$ invariants are needed. These groups preserve the open and act rationally on the complexes using the minors of the $U$ gradients. Take a graded minimal free resolution of $V$ over $\operatorname{Sym}\mathfrak n$, graded by $W$ degree. Generators in homological degree $p$ are $H_p(\mathfrak n,V)$, by tensoring with the residue field and using the Koszul resolution of that field. All lifts can be made equivariant for the two general linear groups. A necessary condition is therefore that $M_s$ contain a Levi type of $H_p(\mathfrak n,V)$.

By Kostant's parabolic homology theorem for the lower off-diagonal block, these types $(a,b)$ are given by the following shuffle. Index the entries of $\nu$ from zero, padding by zeros. Choose $i_0<\cdots<i_3$ with $\sum_j i_j=6+p$, and let $k_0<k_1<\cdots$ be the complement. Then
$$
              a_{j+1}=\nu_{i_j}-i_j+j,\qquad
              b_{j+1}=\nu_{k_j}-k_j+4+j.
$$
Only the subscripts on $\nu$ in this formula start at zero. This is the shifted Weyl action with shuffle length $p$. At $p=0$ it gives the first four entries on $U$. At $p=1$ it interchanges the fourth and fifth entries and shifts them by $-1,+1$. In particular negative last entries on $U$ must be allowed.

## Transport on the frame

Use the [moving frame](scalar-one.md#reduction-to-the-stabilizer) on $U$, polarizing the residual functions into $m=|b|$ entries. Its base de Rham cohomology vanishes in degrees one and two by the same affine-fibre calculation. The remaining stabilizer is the additive shear group, acting trivially on its own cohomology with coefficients by the insertion homotopy. The necessary stabilizer test has
$$
      d=m-1,\qquad \sigma=(8-a_4,8-a_3,8-a_2,8-a_1).
$$
Vertical degree at shear degree $s$ is $8+s$ by the horizontal determinant action and total derivative count. Thus $m=0$ or a negative entry of $\sigma$ is impossible. The horizontal width is at most $8+p$.

The [linear shear Laplacian](scalar-one.md#linear-shear-reduction) excludes cohomology with $j>0$ linear ghosts at the relevant degrees $s=1,2$. Indeed their exterior indices give a vertical strip. If the momentum type is $\tau$ and adjoining these indices gives $\lambda$, the coupling in the Laplacian is
$$
          c(\lambda)-c(\tau)-c(1^j)\le j(\sigma_1-1),
$$
where $c$ is the sum of box contents. The added boxes occupy distinct rows and $\lambda$ lies in $\sigma$. The positive diagonal contribution is $j(8+s)$, strictly larger since $p=2-s$. The other term is positive semidefinite. Thus only the cohomology of nonlinear shears on linear invariants is needed as an upper bound. At $s=0,1$ use the [scalar and one-vector tests](shear8.md). Their pole and normalized-kernel arguments depend only on $d,\sigma$ and the specified vertical degrees.

## The two nonlinear ghosts

At $p=0$ work first over the field of the vertical momenta $v_i$. The invariant slot space $E=\{c:\sum_i v_i c_i=0\}$ has dimension $d$, with quadratic metric $\sum_i v_i c_i c'_i$. Two symmetric ghosts of degrees $k,l\ge2$ leave momentum types obtained by removing horizontal strips of lengths $l,k$. If none has at most $d$ rows, the cochain is already zero.

Write $A_{kl}$ for a component of a closed two-cochain. On the two quadratic ghosts the Laplacian is again
$$
                      b_d(\sigma)-\mathcal C,\qquad
 b_d(\lambda)=2c(\lambda)+(d-1)|\lambda|,
$$
with $\mathcal C$ the orthogonal slot Casimir of the [quadratic calculation](h1/README.md#the-one-vector-test). In fact the commutator part for $j$ quadratic ghosts of total type $\eta$, coupled to momentum type $\tau$, is
$$
                    2jd+2(c(\sigma)-c(\tau)-c(\eta)).
$$
Each exterior factor contributes the same constant $2d$ and twice its transposition coupling with the momenta. For $j=2$, $\Lambda^2\operatorname{Sym}^2$ has type $(3,1)$ of content two. Add $b_d(\tau)-\mathcal C$ to obtain the formula. Allow all $\tau$ obtained by removing a three-strip and a single box since $(3,1)$ occurs in that product. As in the one-vector test a zero eigenvalue requires a subshape $\xi\subseteq\tau$ of the same size parity satisfying the two-column bound in dimension $d$ and $b_d(\xi)=b_d(\sigma)$.

If this fails, subtract a boundary to make $A_{22}=0$. Closure on two quadratic shears and a degree-$k$ shear now makes $A_{2k}$ a quadratic one-cocycle, with total type obtained by removing a $k$-strip. Apply the one-ghost quadratic test in every such type. If they all vanish, subtract boundaries from the remaining one-cochain components to set $A_{2k}=0$. Each remaining $A_{kl}$ is harmonic by closure with a quadratic shear. Inspect in increasing order of $\min(k,l)$. When all smaller minima have vanished, closure makes the current component invariant under every shear of smaller degree. Apply the single cubic test for $\min(k,l)\ge4$ and the joint cubic and quartic test for $\min(k,l)\ge5$.

In the three examples above the degree-two tests are short. For $d=1$ no two strips can leave fewer than two rows. For $d=3$ both quadratic tests exclude cohomology, and the harmonics would retain two rows of length at least four. For $d=5$ both quadratic tests again exclude cohomology. The only possible harmonic types are $(5,5,1)$ for $A_{45}$ and $(5,5)$ for $A_{55}$. Both are excluded by the [five-dimensional cubic](descendant.md#the-three-taller-colour-shapes).

## Lifting the primitive

A primitive over the generic field is now unique only modulo degree-zero boundaries. The following checks suffice to lift it. Work on the projective space of vertical momenta $\mathbb P^d$ for $d\ge1$. Here $E$ denotes the kernel bundle of the universal map $\mathcal O^{d+1}\to\mathcal O(1)$. The linear-invariant nonlinear cochains form bundles $C^j$ built from the momentum Schur functors of $E$ with twist $8+j$ and the fixed ghost spaces. The differential is a bundle map as each shear uses one vertical weight.

First require that the degree-zero differential have full column rank in codimensions zero, one and two. To verify this, for $0\le r\le\min(d,2)$ remove $r$ arbitrary horizontal strips from $\sigma$ and require every resulting shape to fail the two-column bound in dimension $d-r$. Indeed the rank defect of the metric is the number of vanishing coordinates plus one if the sum of the remaining coordinates is zero. Each loss of rank therefore costs at least one codimension. Splitting off the radical gives precisely the indicated strip test for a quadratic invariant. Consequently
$$
               B=C^1/\delta C^0
$$
is reflexive. It is locally free in codimension at most two, and elsewhere its length-one locally free resolution gives depth at least two by the depth lemma.

Next require zero degree-one cohomology in the fibres at every generic divisor. At a nondegenerate metric use only the full-shape harmonic bound, the one-quadratic-ghost test, and the harmonic bound on each strip of size at least three. At a degenerate divisor the radical is a line. Filter by the degree in this line. The induced differential on the graded pieces is the reduced shear differential in dimension $d-1$, by the [one-radical calculation](shear8.md#one-vector). Test each shape obtained by removing one arbitrary strip using the generic one-vector calculation over the field, without any polynomiality requirement. These reduced weights are generic. Vanishing makes $B\to C^2$ injective on each codimension-one fibre.

The unique rational section of $B$ representing a primitive is therefore regular in codimension one by the full-rank minors, and extends globally by reflexivity. It lifts to $C^1$ since
$$
                   H^1(\mathbb P^d,S_\sigma E(8))=0 .
$$
Indeed the weight $(8,\sigma)$ is dominant since $\sigma_1\le8$, so this is the degree-zero case of Borel–Weil–Bott for the universal quotient line. The lifted section gives polynomial coefficients of vertical degree nine in the original momenta by the bundle inclusion. Project back to positive jets and the prescribed label symmetry. This completes the degree-two comparison.
