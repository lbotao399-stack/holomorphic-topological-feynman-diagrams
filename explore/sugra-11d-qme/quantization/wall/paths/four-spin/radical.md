# The leading singleton on the three-head family

Keep the four ordered Dirac factors, with the two rotation spins of the [exterior model](top.md#the-two-direction-quotient). For a traceless orthogonal tensor of column heights $u,v$ write
$$
     p=(u+v)/2,\quad b=(u-v)/2,\quad a=8-p,
                \qquad 0\le b\le p\le8 .
$$
The two spins are $a,b$. The three-head family at resolution degree $2+t$ in the [orthogonal resolution](finite.md#the-first-relation), counting the free presentation as degree zero, has transposed shape
$$
                 (18+t,17-u,v+1,1^t).
$$
For fixed $t$ retain the component of the fresh skew action taking $b$ to $b-1$. This requires $b\ge1$. Put $m=8-b$, so the middle two rows are $1+m+a,1+m-a$. Denote the middle head space by $R$ and the fundamental space for the first rotation spin by $W$, both of dimension two.

After choosing the nonzero scalar on each irreducible generator the projected insertion is multiplication by
$$
      \operatorname{Sym}^2 R\otimes\operatorname{Sym}^2 W
      \subset \operatorname{Sym}^2(R\otimes W)
$$
between polynomial degrees $2m$ and $2m+2$ in $R\otimes W$, with a common determinant factor on $R$. This describes all three choices $a'=a-1,a,a+1$ that satisfy the spin-one tensor rule. The second spin contributes the unique lowering contraction $b\otimes1\to b-1$. The scalar choices are simultaneous over all $a,b$ at fixed $t$.

## Nonvanishing

Work before the gauge specialization, with the two fresh vector labels alternating. A skew input is their exterior product. The matrix entries of the skew action are linear over the Gram polynomial ring on the labels. Lift the action to the minimal free resolutions, with the alternating fresh pair in the source. Equivariant lifts exist by projectivity and complete reducibility in each polynomial degree. The map on generators modulo the positive Gram ideal is independent of the lift by the homotopy uniqueness of projective lifts.

On the three-head family at $b-1$ the number of endpoint positions is exactly two greater than at $b$. Therefore these maps have no Gram coefficient. After transposition the fresh pair is symmetric and gives a horizontal two-strip. Only the middle two rows change. The respective additions for $a'=a+1,a,a-1$ are $(2,0),(1,1),(0,2)$, of Pieri multiplicity one whenever allowed. The equal-spin arrow requires $a>0$.

We verify that every scalar is nonzero. On the free exterior presentation write $T$ for the empty pair, $C$ for its mixed trace, $X$ for multiplication by a fresh singleton, $H=[C,X]$ and $U=[C,H]/2$. These three operators are the three weights of the spin-one action of the first rotation group. For example one can take $X$ with both species labels two. Its commutators then contract one or both fresh labels with old first-species entries. This follows directly by differentiating the two exterior variables in the mixed trace. For $d=17-2p$ use the first relation map $C^d$ from the two-head shape $(17-v,17-u)$.

The primitive projection from exterior degree $2p$ begins
$$
                   1-\frac{TC}{d+1}+\frac{T^2 C^2}{2(d+1)(d+2)}.
$$
Modulo an empty pair in the target the projected $U,H,X$ actions on this primitive have the following lifts on the first relation:
$$
\begin{array}{c|c|c}
 p' & \text{projected action on the free term} & \text{lift on the first relation}\\ \hline
 p-1 & U+HC/(d+1)+XC^2/((d+1)(d+2)) & X/((d+1)(d+2))\\
 p   & H+2XC/(d+1) & (2XC-(d-1)H)/(d+1)\\
 p+1 & X & XC^2-(d-2)HC+(d-2)(d-1)U
\end{array}
$$
Indeed use $[T,H]=2X$, $[T,U]=H$, $[C,U]=0$. Composing the middle column on the right with $C^d$ equals composing the last column on the left with $C^{17-2p'}$. The projections to the chosen second spin commute with the cap. On the two lowest exterior components the first spin coefficients are nonzero. The spin-one tensor product pairs the lowest weight of spin $a$ with relative weights $-1,0,1$ to the lowest weights of spins $a+1,a,a-1$, respectively. This can also be checked by taking zero, one or two alternating contractions in the binary symmetric powers.

At $t=0$ the outgoing resolution arrow to the first relation is nonzero by exactness and minimality. Its polynomial coefficients on the irreducible generator span the first-relation generator. Indeed their span is nonzero and stable under all changes of the old labels. In the displayed lifts test the terms with the largest number of fresh–old Gram pairings, respectively zero, one and two. They come only from $X,H,U$, with nonzero prefactors in every allowed case. The old Gram coefficients just considered are isolated by taking exactly these fresh pairings. In the first-relation spin $b$ take a highest tensor with $2b$ first-head entries outside the determinant pairs. Choose the fresh singleton with both heads two. For $H$ contract a designated one of these first-head entries, and for $U$ contract two. Such entries exist since $b\ge1$. In the three cases the remaining symmetric factors have respectively $2b,2b-1,2b-2$ first heads and $2,1,0$ fresh second heads. Projection onto spin $b-1$ is nonzero, by taking respectively two, one or zero alternating contractions. This test may be done on distinct old and fresh labels. Alternation of the fresh labels before transposition gives the two distinct Gram assignments in the last test, with their prescribed signs. Thus the lifted first-relation arrow composed with the incoming resolution map is nonzero. Commutativity of the lifted diagram proves the assertion at $t=0$.

For $t>0$ the source arrow can only go to the preceding member of this family. Indeed the effective minimum number of paths minus resolution degree in a family with two or more sign changes after the first is at least $16$, while here it is $16-b$. At the preceding degree such a target has at least as many positions as the source, forbidden by minimality. The nonzero linear coefficients of the outgoing arrow again span the previous generator. The induction applies since the preceding lifted three-head arrow has no Gram coefficients. There is no additional target family at the same degree in the lifted map. For $b-1>0$ this follows from size. For $b-1=0$ the two-change shapes at the same degree have shorter first row. In fact a change at positions $2,3+r$ has first row $18+r$ and degree $3+r$, and two changed positions after the second have first row $19+r$ and degree $5+r+j$ with $j\ge0$. Neither can contain the source first row $18+t$ at degree $2+t$. More changes have greater minimum size. This proves nonvanishing for all $t$.

## Restriction to the middle two heads

Use ordinary labels after transposition. In the endpoint Schur space first take maximal first-head count $18+t$, then exactly $t$ entries outside the first three heads. Branching leaves
$$
     \det R\otimes S_{(m+a,m-a)} R
$$
with the exterior $t$-column on the other heads. Equivalently one may use one odd tail label for this column. The fresh pair is taken in $R$. These projections preserve the nonzero Pieri map. To see this, include the target into the source tensored with the fresh pair and take a highest vector. Its first-head count already saturates the bound. The maximum total first-three count in the target is exactly the maximum in the source plus two, so the fresh pair uses none of the tail. The middle component with both fresh labels in $R$ is nonzero: the coefficient of highest source weight cannot vanish. Otherwise the terms with smallest total lowering in the source would be killed by every raising operator on that factor, a contradiction. The two added boxes are in the middle rows. This proves the restriction, and the ordinary two-head projection there has multiplicity one. For compositions on this restriction the count projections commute with adjoining the fresh labels in $R$.

Include the first rotation multiplicity $S_{(m+a,m-a)} W$. Summing over $a=0,\ldots,m$ gives exactly $\det R\otimes\operatorname{Sym}^{2m}(R\otimes W)$ by Cauchy. Ordinary multiplication has all the indicated nonzero Pieri components. Indeed in the symmetric tensor construction its restriction to the two symmetric fresh labels on each side pairs the identical multiplicity-one branching lines on the two factors. On real orthonormal bases the pairing is the identity there. The lifted maps therefore differ from multiplication by nonzero scalars on the allowed edges. It remains to check simultaneous normalization.

## Two successive insertions

The projected maps dropping $b$ twice commute for two independent fresh skew pairs. Before projecting, the Clifford actions lie in the quadratic Clifford Lie algebra on the defining orthogonal space tensored with the four axes. Their commutator lies in the same Lie algebra. Under the second rotation it has spin at most one, since the defining four axes are a product of the two fundamental spinors. Thus no commutator reaches $b-2$. This argument uses all symmetric traceless axis actions, obtained by rotating the diagonal actions, so both rotation spin-one parameters are unrestricted. Passing to generators modulo the positive Gram ideal preserves the identity by uniqueness of the induced maps. Only the intervening spin $b-1$ can contribute. Its repeated lowering is the same nonzero symmetric contraction in the two parameters of that rotation. Transposition exchanges two pairs of labels by an even permutation.

Here is a verification that commutativity fixes all relative products of scalars. Fix initial spin $a$ and final spin $c$ after two steps. In either $R$ or $W$ the intermediate spin $j$ runs through the spin-one tensor rule twice. The two spaces of possibilities are the same. In this basis the two-step coefficient for ordinary multiplication is diagonal between the two rotation calculations, with every allowed diagonal entry nonzero. For the actual action this diagonal is multiplied entrywise by the product of its two edge scalars through $j$. Both matrices are invariant under simultaneous exchange of the two fresh spin-one factors on both sides. Dividing by the invertible ordinary matrix shows that the diagonal of products commutes with the exchange matrix on a single side.

In dimension greater than one this exchange matrix connects all intermediate spins. Indeed the dimension is at most three. A disconnected matrix would have a singleton block, so the line of some intermediate spin $j$ would be an eigenline of the exchange. On that line coupling $a$ to either fresh factor would have squared angular momentum $j(j+1)$. The Casimir identity then gives the squared angular momentum of the two fresh factors as
$$
                   a(a+1)+4+c(c+1)-2j(j+1).
$$
For $c=a$ and $j=a-1,a,a+1$ these values are $4+4a,4,-4a$ and none is $0,2,6$ when $a\ge1$. For $c=a+1$ the two values are $6+2a,2-2a$ at $a\ge1$. For $c=a-1$ they are $4+2a,4-2a$ at $a\ge2$. In these last two cases zero cannot occur as a coupled spin since $c\ne a$, and neither value is $2$ or $6$. Other cases have only one intermediate spin. Thus all two-step products on a common pair of endpoints are equal.

Finally normalize the arrow from $(m,a)=(0,0)$ to $(1,1)$ and choose the scale at $(1,0)$ to agree on $(2,1)$. Normalize all remaining targets in increasing $m$. For $m\ge2$ the predecessors of any spin $c$ at $m+1$ with more than one predecessor have a common predecessor at $m-1$: use $c$ when $1\le c\le m-1$, and $m-1$ when $c=m$. The two-step identity gives the same required scale for every incoming edge. This proves the simultaneous multiplication rule.
