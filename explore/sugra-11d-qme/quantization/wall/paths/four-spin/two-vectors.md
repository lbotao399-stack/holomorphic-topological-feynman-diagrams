# Two vector arguments of the actual ninth wall

After the [one-vector subtraction](one-vector.md), the four-spinor part $C$ satisfies
$$
       C_0=C_1=0,\qquad d_g^{\rm spin} C_2=0,\qquad
                  d_X C_2+d_g^{\rm spin} C_3=0 .
$$
The lower pair is zero through four vectors. The degree-sixteen gauge class of $C_2$ is a transport two-cocycle. Take a representative relative to the linear fields. Indeed the split linear algebra $\mathfrak{sl}_5$ has no first or second cohomology on the finite-dimensional coefficient modules in the filtration by nonlinear arguments. The invariant relative projection computes the degree-two group. A change on the gauge page is lifted by gauge cocycles and subtracted as a full wall boundary. Any remaining gauge boundaries on linear arguments can then be removed by gauge primitives at two vectors. This keeps $C_0,C_1$ zero.

## The two comparison maps

Denote by $K_j$ the kernel of the alternating bracket on $j$ quadratics, with $K_1=L_2$ all quadratic divergence-free fields. On $K_j$ the leading restriction of a relative differential is alternating action of quadratics. Terms involving a cubic from a bracket vanish by definition. The restriction is equivariant for the spinor permutations as in the [restriction complex](sections-pair.md#the-restriction-complex).

For the comparison cone of [bundle evaluation](bundle.md#comparison-in-degree-eighteen), the degree-$18-j$ gauge cohomology has **no** equivariant coefficient on $K_j$ for $j=2,3,4$. Indeed the [cone proof](transport.md#the-passive-coefficient) proves vanishing of relative degree $j$ on each linear type with nonlinear action set to zero. At total vector weight $j$ there are only quadratics, and the passive cohomology is exactly the pairing with $K_j$. There is no outgoing term of this weight. In particular at three vectors this conclusion uses the triple exception $(12,9,9,6,6)$ in that proof. Taking the linear-equivariant Hom from a bracket kernel is exact at these fixed weights.

Consequently the evaluation on degree-sixteen gauge cohomology is onto on $K_2$ and injective on $K_3$. Lift the restriction of $C_2$ to $G$ on $K_2$ with values in the shifted derived group $\mathbb H^{16}$. The actual closure equation on $C_3$ and the injection give
$$
        \left.\big(\mathcal L_XG(Y,Z)+\mathcal L_YG(Z,X)
                          +\mathcal L_ZG(X,Y)\big)\right|_{K_3}=0.
$$
Here $\mathcal L$ is transport and $X,Y,Z$ are quadratic. No lift of the actual three-vector cochain is assumed.

## Solving the restriction

Use the two terms of the [gauge sequence](descent.md#the-section-of-the-gauge-cohomology-sheaf)
$$
 0\longrightarrow H^1(\mathcal H^{16})\longrightarrow\mathbb H^{16}
            \longrightarrow H^0(\mathcal H^{17})\longrightarrow0 .
$$
The [second-cohomology calculation on sections](sections-pair.md) removes the projection of $G$ on the right. This includes the [rank-four test](stabilizer.md) and admits the [separate fourth-trace proof](fourth-trace.md#application-at-two-vectors) for three or more fourth traces. Lift the resulting one-vector restriction equivariantly and subtract its alternating action. Its further differential on $K_3$ is zero. The remaining restriction now lies in the left term, and the [even lattice calculation](lattice-pair.md) removes it there. Both steps can use the [extension theorem](third-bracket.md#extension-and-detection), which computes the relative group using these restrictions.

Project back to the actual fields. Detection by $K_2$ in the same theorem yields a relative transport primitive on the gauge page. Represent it by a one-vector gauge cocycle and subtract its full differential, then remove the remaining two-vector gauge boundary. Both changes start at four spinors, the first is gauge closed and the second does not reach the one-vector degree. The [simultaneous changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine) keep the lower equations and replace the subsequent insertions by the corresponding wall derivatives. In the [two contact identities](jacobi.md#an-arbitrary-four-spinor-input) use zero for the four-to-two term through two vectors. Neither contraction can lower the count, and the bracket source there is zero.
