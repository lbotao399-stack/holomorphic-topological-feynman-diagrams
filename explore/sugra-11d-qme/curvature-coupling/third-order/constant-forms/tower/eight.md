# The borderline at eight inputs

Both formulas and the inclusion map in the [tower theorem](README.md) hold also at $n=8$ for every $D\ge2$. Write $W$ for the covectors as there. We use three separate facts about this borderline.

## 1. The puncture still vanishes in degree eight

In [the degree bound](README.md#degree-bound) at $d=8$, equality requires $a=j=0$. A possible planar chain must use both translations, all three linear fields, all four quadratic fields and $D-3$ cubic fields, with nothing else. In particular $3\le D\le8$. The first three groups give determinant lines for the planar special-linear group. The remaining exterior power is
$$
 \Lambda^{D-3}\operatorname{Sym}^4 P .
$$
Only powers zero and five have invariants by the [weight calculation](../uniform.md#rank-at-least-two). At either endpoint the top exterior monomial has nonzero Chevalley–Eilenberg boundary. For $D=3$ bracket the Hamiltonians $p^3,q^3$, obtaining $9p^2q^2$. For $D=8$ bracket $p^4,q^4$, obtaining $16p^3q^3$. In each case the inserted Hamiltonian lies outside the wedge and no other pair has the same two omitted slots. The sole candidate therefore disappears on passing to planar homology.

Consequently the unrestricted total chain calculation of Sections 2–4, including localization at the origin, applies at $n=8$. In particular its homology is dual to the direct sum on the first line of (1). It remains to compare that total chain calculation with the Ward complex at this boundary of the [uniform lifting range](../uniform.md).

## 2. Horizontal comparison, and the first exception

Use Section 1 of the theorem. For $d=9$ the horizontal exactness at $s>0$ is unchanged. At $d=8$ the only possible failures at $s>0$ have
$$
 (D,s,\ell)=(3,1,9),\qquad(8,6,14).
$$
Here $\ell=8+s$, and the position in the Tate complex is $-1-s$. At zero auxiliary power $s=0$ we have the required identifications in lengths eight and nine. In outgoing length seven we only need injectivity from the dual Ward symbols to the horizontal kernel. This follows from the surjectivity of the ten-operator product onto the joint kernel, namely the degree-zero case in the uniform theorem. Indeed once a total cycle is represented at $s=0$, its vanishing differential there implies the Ward-chain cycle condition by this injection.

Thus there is always an injection from the dual of $H^8(B)_{5D}$ into the computed total homology. For injectivity, a primitive on the total chain side is reduced to $s=0$ using only the diagonal $d=9$. For $D=3$ the computed total homology itself is zero, by
$$
 H^{13}(E)_5=0,\qquad H^{10}(E)_{10}=0
$$
from [weight five](../../../second-order/README.md) and [weight ten](../../../weight-ten/README.md). There is therefore no need to remove the first horizontal exception individually. Outside $D=3,8$ the ordinary surjectivity argument applies.

## 3. The second exception cannot lead a cycle

Suppose $D=8$. After elimination of the higher terms, a finite total cycle with a last term at $s=6$ has leading term $\lambda(x)$ of length $\ell=14$, killed by translations and $L_x$. Since the next term of the same total cycle must cancel its differential, $\partial\lambda(x)$ is in the image of $L_x$. We show that the leading term is a horizontal boundary.

At fixed length fourteen use the translation resolution **before** conjugation, omitting the length-decreasing differential $\partial$. The remaining operator is
$$
 L_x+\sum_i\tau_i L_{t_i}+\sum_i v^i\partial_{\tau_i}.
$$
It preserves length and squares to zero. The translation resolution identifies horizontal homology with its homology by the same bounded exterior filtration as in Section 2. In degree eight any nonzero class restricts nontrivially to the punctured auxiliary space. In fact the supported Čech row at the origin would require $8=14+c-j$, impossible for $c\ge0$, $j\le5$. This argument uses freeness of the restored terms and applies without the second conjugation.

Now work on that punctured space. Filter by auxiliary degree minus exterior degree, as in Section 3. The first step takes the Koszul homology of $v^i\partial_{\tau_i}$ and retains the exterior powers of the plane on the rank-two orbit. The next differential is $L_x$. Its homology consists of the **chains** on the planar Hamiltonian algebra, before taking their bracket differential. These two steps are intrinsic. The extra term $\tau_i L_{t_i}$ raises exterior degree and can only give later differentials. In the spectral sequence of sheaves the final local homology thus has a filtration by subquotients of these planar chains. On this homogeneous orbit the filtration is equivariant. The degree calculation in Section 3 applies to the subquotients since the block diagonal stabilizer and character torus are reductive. Therefore the only possible contribution at $d=8$ is again $a=j=0$ and the full fourteenfold wedge.

More explicitly, a global class given by $\lambda(x)$ is detected by its value at $x=dp\wedge dq$ in $L_x$-homology. To see this first use the spectral sequence from local homology to hyperhomology. Positive base degrees give no invariants in total degree eight by the same bound. Then on local homology the least exterior component has degree zero. Its coefficient map is restriction to $v=0$ at $\tau=0$, followed by $L_x$-homology. Indeed boundaries have zero image there, and the first two local differentials just computed give this very map on that component. Later differentials cannot enter exterior degree zero. The kernel is filtered by the positive exterior degrees, which also have no invariant sections in the required degree. Finally the evaluation at one nonzero decomposable point detects an invariant section by transitivity.

A nonzero horizontal class represented by $\lambda(x)$ must consequently specialize to a nonzero multiple of the full fourteenfold wedge. The ordinary chain differential induced on $L_x$-homology is the planar bracket differential, since the planar fields represent the single-letter homology and form a Lie subalgebra. By Section 1 that wedge has nonzero boundary. This contradicts $\partial\lambda(x)$ being $L_x$-exact, which remains true after specialization because the next term is polynomial.

Thus the last term at $s=6$ can be eliminated after all. The reduction to $s=0$ and the transgression in Section 5 of the theorem now apply. This resolves the arity-eight comparison without assuming that either exceptional Tate group itself vanishes.
