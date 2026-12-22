# A complex on the two-dimensional colour spaces

Use the [open paths](README.md#the-open-paths) after taking gauge cohomology and setting to zero all terms containing a closed cycle. Keep the [two even and two odd endpoint labels](determinant.md#the-two-colour-spaces), the diagonal action with $W=U^*$ and the raising and lowering operators $R_{ir},L_{ri}$. Let $\ell$ be half the excess of the number of even over odd ends, and let $e$ count the extra letters beyond one per path. At fixed jet weight the number of paths is the weight minus $e$. Thus $e$ determines the endpoint tensor degree. Write $H_\ell$ for the subspace killed by all four raising operators in the diagonal character $(\det U)^\ell$. This notation will refer to spaces of tensors, with cohomology denoted separately.

## Taking a quotient before the joining map

For a symmetric two-by-two matrix $Z$ let $L_Z$ replace even ends by odd ends with matrix $Z$. Write $C_\ell$ for the same diagonal character in the quotient of the tensor space by the sum of the images of these three symmetric lowering operations. Use the [odd mixed contraction](twenty.md#the-unprojected-operation) $\Delta$, joining paths with the exterior product of their jet words. It respects this quotient and increases $e$ by one. Indeed the contraction pairs an even and an odd endpoint with opposite signs in their two orders. Its stabilizer contains the three symmetric lowerings and the skew raising
$$
               R=R_{12}-R_{21}.
$$
The first property is the symmetry of $Z$. For the second, variation on two odd endpoints is the sum of the two transposed entries of a skew matrix. Hence the odd contraction anticommutes with these four operators. Two successive contractions cancel in opposite orders, including when both orders give zero in the quotient by cycles.

There is an exact sequence, with $R$ reversing the sign of the differential,
$$
             0\longrightarrow H_\ell\longrightarrow C_\ell
                 \xrightarrow{\ R\ } H_{\ell+1}\longrightarrow0 .        \tag{1}
$$
Here and below all spaces have positive endpoint degree in the terms used. To see that $R$ induces a map, the anticommutator $\{R,L_Z\}$ is in the diagonal $\mathfrak{sl}_2$, by the matrix-unit formula of the [projector calculation](determinant.md#projection-after-contraction). In the projection onto a diagonal character the image of any such action is zero. One may take diagonal invariants after passing to the quotient, since in each weight the ordinary representations are completely reducible. The skew raising has diagonal weight one in determinant units.

For exactness set $L=L_{21}-L_{12}$. Orthogonal decomposition on each tensor power gives the mixed-highest space and the sum of images of **all four** lowerings, since each is adjoint to its raising. The two summands respect the diagonal action, as can be seen from their kernel and image descriptions. After quotienting by the three symmetric lowerings every element of $C_\ell$ therefore has the form
$$
                           h+L h',\qquad h\in H_\ell,\quad h'\in H_{\ell+1}.
$$
In fact apply the same decomposition to the coefficient of $L$. A symmetric lowering there vanishes in the quotient by anticommutation and $L^2=0$. No nonzero mixed-highest element is lost. The anticommutator $\{R,L\}$ is the sum of the four diagonal units, acting by the total number of ends. Hence $R(Lh')$ is that nonzero integer times $h'$, proving (1). This argument also proves that the differential on the included $H_\ell$ is precisely highest projection after the mixed contraction. There is no need to choose the edge multipliers simultaneously in different degrees.

At $\ell=17$ this is the complex of the tested maps between the two-row partitions in the first linear strand. If it is exact at a specified degree, both actual ranks are at least the corresponding tested ranks by the [cover comparison](determinant.md#which-joining-map-is-tested). Since the actual arrows compose to zero their ranks exhaust the middle dimension too.

## Filtration by the other paths

By (1) it suffices in degree $e$ to show vanishing for $C_\ell$ there and for $H_{\ell+1}$ in degree $e-1$. Iterate. There are at most fifteen singleton paths with two even endpoints. Thus $e\ge\ell-15$. Starting from $\ell=17$ and $e\le6$ gives only $\ell=17,18,19$. The fixed number $\ell+e$ stays constant in this recursion.

Write $X$ for the fifteen odd even-even singleton variables and $\Xi$ for their ordered product. A missing variable in $\Xi$ is represented by its exterior derivative, called a hole as in the [one-hole calculation](twenty.md). Write $m$ for the number missing. Use $B_i=s_i I+U_i$ for the four mixed singleton coordinates in spatial direction $i$, with $U_i$ traceless. Write $D$ for the skew matrix of even-even doubletons and $\Theta$ for the odd-odd singleton. Mark all paths except $X,B,D$. In particular $\Theta$ is marked. For a marked path of length $k$ assign costs $k-2,k-1,k$ for even-even, mixed and odd-odd ends respectively. Write $u$ for the total cost. Direct endpoint counting gives
$$
                       e+15-\ell=m+u .                              \tag{2}
$$
Thus $m+u\le4$ in all source equations here.

A joining or lowering increases the left side of (2) by one and removes at most one $X$. So $u$ never decreases. Take the least $u$ first. At fixed $u$ the leading lowering is exactly exterior multiplication by
$$
            l_v=\langle\chi^i,(2s_i I+\operatorname{ad} U_i)v\rangle,
$$
where $\chi^i$ is the hole variable in traceless coordinates, $v$ is the traceless matrix corresponding to the symmetric lowering, and the evaluation uses the trace pairing. The repeated index pairs the dual spatial directions on the holes with the five jet directions of the mixed columns. The formula follows from the [two-by-two matrix calculation](twenty.md#the-four-distributions-of-the-extra-letters). In the leading quotient one divides by the three $l_v$.

Here is the justification that this associated quotient has no hidden leading relations. On the polynomial ring of the $B_i$ the three $l_v$ are independent off codimension at least eight by the [independence test](twenty.md#a-polynomial-lift-of-the-one-hole-equation). Resolve their exterior ideal by the differential $l_\alpha\wedge\partial_{z_\alpha}$ in three auxiliary commuting variables, pairing dual basis labels. At positive auxiliary degree this complex is exact in all required exterior degrees through five. On the open of independence it is the polynomial de Rham complex in three variables, tensored with the complementary exterior factors. Local primitives glue in these degrees. Indeed at fixed sum of auxiliary and exterior degrees, descend in exterior degree to resolve the differences of primitives. This uses only vanishing of positive structure-sheaf cohomology in degrees at most five on the open, which follows from the codimension bound by local cohomology of a polynomial ring. Global sections extend across the complement. Additional polynomial or exterior coefficients preserve the argument. In particular, a polynomial expression zero in the exterior quotient on a dense open is already zero in the polynomial quotient in these degrees. Its section is zero on the whole independent locus and the same resolution lifts the expression globally.

Suppose a sum of full lowerings has cancellations before its first nonzero filtered part. At the lowest cancelling level its coefficients, encoded linearly in $z$, are closed for the leading auxiliary differential. Remove a primitive of auxiliary degree two using the **full** lowerings on these coefficients. This leaves the original sum unchanged because the lowerings anticommute. Iteration gives the asserted associated quotient. All choices can be made in fixed torus degrees and ordinary group types by projection.

At fixed $u$, a joining increasing $m$ merges $X$ with $B$ or with a marked path having a tail. In the second case it decreases the number of odd ends on the marked paths. Indeed it removes one such end and the result is a longer path. Process the larger numbers first. The diagonal differential on each distribution of marks is
$$
                d=\sum_{\substack{\alpha=1,2,3\\\mathrm{traceless\ basis}}}
                    \chi^{i,\alpha} D_{ij}
                          \frac{\partial}{\partial U_j^\alpha}
$$
up to a common nonzero scalar. The label $\alpha$ in this formula pairs the component of the hole vector with the coordinate derivative, so the formula is independent of basis. The spatial slots pair the dual holes and derivatives against $D$. This operator preserves the exterior quotient since $d l_v=0$. The [frame test](frame.md) proves exactness on these distributions, using one additional off-diagonal joining at $u=1$. Each time a leading component is a boundary in the exterior quotient its primitive lifts by any representatives, projected to the required ordinary group types, and subtracting its full boundary moves to later filtration terms. These are finite filtrations.
