# The reflection-odd pure coefficient at order nine

Consider the reflection-odd integrated restriction to $\mathfrak{so}_{16}$ of a pure gauge and transport cocycle of total degree twenty-two, with $45+h$ derivatives at vector count $h$. We give a finite bound on the point transport coefficients. This calculation is independent of the two-spinor kernel.

## Removing the mixed singleton

Use the [sign-character resolution](../odd.md) with one even head and one odd tail. Its first strand has transposed generator $(16+t,1^t)$ at homological degree $t$. The next strand needs at least twenty-four effective gauge letters before taking splitting cohomology. To include closed currents, apply the [two-copy construction](../higher/cycles.md) to the sign-character module. The projective commutator proof works since the derivative degree is at least eight, strictly greater than four. In particular the first complex there has free translation cohomology with the spatial types of the no-cycle quotient.

The [translation lift](../higher/translation.md) works with just one mixed pair. Indeed in the [exterior realization](../pair.md#the-exterior-algebra-and-its-signs) omit the colour sum and take a single odd $x_i$ and even $y_i$ per auxiliary label. Use coinvariants for the odd lowering $L$ replacing a head by a tail, at excess of heads over tails sixteen. The mixed cap and insertion still satisfy the two anticommutation identities and preserve these coinvariants. They therefore give the same lifted translation once the cap is identified with the linear resolution differential.

To check this normalization, at every positive $t$ the actual arrow is nonzero by minimality and exactness, between these two consecutive shapes by the generator degrees. Pieri gives multiplicity one. The mixed cap on the highest vector
$$
                         x_1\cdots x_{16+t}y_1^t
$$
using a symmetric entry between labels $1$ and $16+t$ gives a nonzero multiple of $x_1\cdots x_{15+t}y_1^{t-1}$, already highest. Here the highest condition is the kernel of the replacement of a tail by a head, adjoint to $L$. Thus one can normalize the generators recursively to make every arrow the cap. No identification of the increasing operator with a separate resolution map is required. The augmentation kills every insertion since it raises the resolution degree. The first strand comparison through degree twenty-two holds by the same exterior-cycle filtration and lifting at translation degree zero used in the [range argument](../higher/translation.md#range-of-the-comparison).

Use the filtration by $t$ plus twice the translation exterior degree. As in the cited argument the first joining differential and multiplication by the mixed singleton followed by translation contraction compute the bound after gauge splitting. Resolve $L$ with one commuting variable of chain degree $k$. Its positive homology vanishes since its anticommutator with the opposite matrix unit is the positive total number of endpoints. Before taking the lowering differential, the translation Koszul complex removes the five commuting mixed singleton entries exactly. The coefficient in chain degree $k$ has half head excess $8+k$, and the tested no-cycle gauge degree is $Q=8+e-k$, where $e$ is the excess over one letter per path.

## A six-dimensional calculation

Let $E$ be the five first-jet directions, $V=E\oplus\mathbb C$, and write $X$ for the five odd head-head singletons. Divide by their top product, retaining exterior omissions in $E^*$ and a determinant of $E$. The remaining paths have length at least two. For $p=3,5$ their generator spaces are two copies of $\Lambda^p V$, as follows.

| Path parity | $\Lambda^p E$ | $\Lambda^{p-1}E$ times the extra direction |
|---|---|---|
| odd | head-head | mixed |
| even | mixed | tail-tail |

Filter by the number of factors belonging to $p=5$, taking fewer first. A nonzero joining between two paths of length at least two produces a path of length four or five and increases this count. The remaining differential joins $X$ with one tail and wedges its letter onto the path. On the second column of generator spaces this replaces the extra direction by a spatial direction, leaving the first column unchanged in the sense of zero differential. Both arrows are nonzero. On a mixed even-length path there is one tail orientation. The two orientations on the equal odd pair of a tail-tail path add by the graded skew projection. The lowering replaces the odd copy by the even copy and kills the even copy. Its two arrows are also nonzero by the endpoint symmetries. Since the two differentials anticommute, scaling the path spaces gives the ordinary column action of $\operatorname{Hom}(\mathbb C,E)$ together with the identity from the odd copy to the even one. The exterior omissions supply the corresponding Chevalley–Eilenberg generators. On $X$ the lowering gives zero because the mixed singleton was removed.

Take lowering homology first. At fixed positive total number of longer paths its complex on the coefficients is polynomial de Rham, with exterior generators sent to commuting generators. The opposite replacement gives contraction by the total path number, so all positive chain degrees vanish. At degree zero use the quotient by the lowering image. If $b,c$ are the numbers of factors at $p=3,5$, and $D$ counts the factors in the odd copies, the character of this quotient is
$$
 \sum_{\substack{0\le i\le b,\ 0\le j\le c\\
                 i+j\ge D\ \mathrm{exterior\ factors}}}
 (-1)^{i+j-D}
  \Lambda^i(\Lambda^3 V)\otimes\Lambda^j(\Lambda^5 V)
    \otimes\operatorname{Sym}^{b-i}(\Lambda^3 V)
    \otimes\operatorname{Sym}^{c-j}(\Lambda^5 V) .
$$
The formula denotes the alternating sum of characters. It preserves the full $GL(V)$ action.

Write $a$ for the number of omissions and $T$ for the number of extra-direction labels in the table. Then
$$
  5-a+D-T=8,\qquad Q=8+2b+4c-T,\qquad D\le b+c.
$$
Thus $Q\ge14$ and $b+3c+a\le Q-11$. Apply the [column Kostant calculation](../spin-nine/README.md#a-six-dimensional-skew-matrix). For a six-row type $\lambda$ the shuffle omits row $6-a$, and $\lambda_{6-a}=T$. Restoring the determinant, the five rows are
$$
                \lambda_i+1-\mathbf1_{i>6-a},\qquad i\ne6-a.
$$
The [character calculation](pure.py) uses Newton's identities in the exterior and symmetric powers. Multiplication by the $d$th Adams operation on $\Lambda^p V$ adds $d$ in $p$ distinct rows followed by Weyl straightening. This follows by multiplying the numerator alternant by the elementary symmetric polynomial in the $d$th powers. Thus all counts are integral. In particular at $Q=14,15$ the respective possible generator types are
$$
 \begin{array}{c|cc}
 14 &(4,3,3,3,1)&(4,4,2,2,2)\\
 15 &(4,4,3,3,2)&(5,5,2,2,2).
 \end{array}
$$

## Transport support

Eliminate translations on the first factor in the two-copy construction. The [generator-degree filtration](../eleven/#passing-from-point-rows-to-transport-coefficients) gives a tensor of one of the calculated types $w$ with linear action only. The two-form and four-form currents have full Lie derivative. For $s,r$ such currents take $Q=22-h-2s-4r$. Represent each current by a potential, so its momentum contributes one horizontal strip and the remaining exterior factor has length one or three. For positive $h$ test one vector of order one or two. Move the upper polarization labels to the target. After removing all unrestricted strips, put $J=\max(0,5-h-s-r+\mathbf1_{h>0})$. The first $J$ rows must reach length at least nine. A necessary condition is
$$
       \sum_{\substack{1\le i\le J\\\mathrm{spatial\ rows}}}
                    \max(0,9-w_i)
           \le s+r\min(J,3)+2\mathbf1_{h>0} .
$$
For zero vectors use this same inequality without a vector insertion. The [complete list](pure.log) has no four-form currents. At $Q=16$ the width is at most five and only six vectors remain, covered by the [six-vector theorem](../eleven-six/). The width-four type at $Q=15$ occurs only at five vectors with one current and seven vectors without. These are excluded by the [five-vector](../seven-transport/five.md) and [seven-vector](../seven-transport/two.md) results.

The remaining possibilities at $Q=14$ have the two displayed types and $(h,s)=(2,3),(4,2),(6,1),(8,0)$. At $Q=15$ the remaining type is $(5,5,2,2,2)$ and $(h,s)=(3,2),(5,1),(7,0)$. In both lists the determinant exponent after dualizing the tensor is $h+2s-3$.

For $h+s=5$ the single quadratic insertion vanishes. Indeed the four other momenta may be taken as the first four coordinate covectors. Every potential must supply the fifth covector, the upper labels must be horizontal, and the quadratic must be $Y=(z^5)^2 e_j$ for a horizontal $j$. A linear insertion is impossible. With two quadratic insertions the three remaining momenta miss two directions. The $s+4$ potential and quadratic indices cannot reach the required $2(s+2)$ labels in these directions. The same argument with two linear fields implies zero contraction on every linear field by invariance and perfectness. For distinct horizontal $i,l$ avoiding $j$, the quadratic
$$
                       X=z^i z^l e_l-\tfrac12(z^i)^2e_i
$$
commutes with $Y$. Apply [the shear argument](../seven-transport/five.md#the-two-contractions) to the pair. In $\mathcal L_Y\iota_X$ the shear of row $j$ fixes the inserted field and all potential and horizontal polarizations, leaving too few fifth indices. The vector and potential corrections are zero. In $\mathcal L_X\iota_Y$ the triangular diagonal is nonzero. If row $i$ is a potential, the diagonal has just its square term $-\mu_i(\mu_i-1)/2$, since the fixed fifth covector pairs trivially with horizontal outputs. Here $\mu_i$ is at least the determinant exponent. Thus the single insertion is zero. Together with [generation](../README.md#the-three-terms-in-total-degree-twenty-one) this removes the cases $h+s=5$.

Run the support test with
~~~sh
python3 -IB pure.py | cmp - pure.log
~~~
