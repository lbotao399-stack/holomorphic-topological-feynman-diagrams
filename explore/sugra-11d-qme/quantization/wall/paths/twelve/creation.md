# A new mark from two unmarked variables

At determinant twelve the [only remaining scalar term](rectangular.md#ranks) occurs at cost four in the group of two marks with $k-c=3$. Its suppression uses the next cost equation. Write $W=E\oplus H$ with $E$ spatial of dimension five and $H$ the three traceless colour directions. Write $N$ for the coefficient of the two marks, with their original permutation symmetry. The unmarked variables form
$$
       \Lambda^2 W=\Lambda^2 E\oplus(E\otimes H)\oplus\Lambda^2 H ,
$$
the even-even doubleton $D$, traceless mixed singleton $U$ and lowering variable $z$. The acting abelian algebra is $\operatorname{Hom}(H,E)$. Use its ordinary cochains with the previous spatial determinant and colour invariant projections throughout.

The unmarked representation in the possible source is
$$
       S_\lambda W\subset\operatorname{Sym}^{37}\Lambda^2 W,
       \qquad \lambda=(10,10,9,9,9,9,9,9).
$$
The cochain degree of this rectangular problem is six. We show that the cost-five equation detects the entire degree-six cohomology of $S_\lambda W\otimes N$ in the required character.

## The extra cost-one factor

Let $M$ contain one additional mark with $k-c=2$. It has an odd-odd singleton, a mixed doubleton and an even-even triple. Let $M_0$ retain the singleton, the traceless part of the doubleton and the triple. There are exact sequences of rectangular modules
$$
 \begin{aligned}
  0&\longrightarrow\Lambda^4 E\longrightarrow\Lambda^4W
                   \longrightarrow M_0\longrightarrow0,\\
  0&\longrightarrow M_0\longrightarrow M
                   \longrightarrow\Lambda^2 E\longrightarrow0 .
 \end{aligned}                                                    \tag{1}
$$
Indeed the three terms of $M_0$ are respectively
$$
       E\otimes\Lambda^3H,\qquad
       \Lambda^2 E\otimes\Lambda^2 H,\qquad
       \Lambda^3 E\otimes H .
$$
Use the trace pairing and the invariant volume of $H$ for the colour identifications. Each step of the rectangular action inserts the new spatial direction on the exterior word. On colour the first step is the unique nonzero map from the three traceless directions to the traceless doubleton. The second is the alternating product of two traceless directions. This follows directly from the [replacement matrices](../eleven-scalar/#the-complex-at-fixed-cost). For example on the odd pair $(2,3)$, numbering even ends $0,1$ and odd ends $2,3$, the three replacements give $2(1,2),(0,2)-(1,3),2(0,3)$. Applying the middle replacement to $(1,2)$ gives the even pair $(1,1)$. Thus both steps are nonzero. Their scalar factors can be absorbed consecutively in the three identifications. The quotient in the second sequence is the scalar part of the doubleton, whose action lands in $M_0$.

## The component of the differential

Project the terms increasing cost by one to the multiset $(2,3,3)$ of the $k-c$. On an input with two $3$'s this component preserves the old marks and makes one new mark from unmarked variables. A join of two old marks decreases their number, and a join on one old mark cannot increase it. A lowering on an old mark also preserves the number. The only possible terms are consequently
$$
       D U\longrightarrow B_3,\qquad
       U U,\ D z\longrightarrow T_2,\qquad
       U z\longrightarrow\Theta ,
$$
where $B_3,T_2,\Theta$ denote the triple, doubleton and singleton of $M$. These are contractions of two symmetric algebra factors, including the derivative in the lowering variables. The two old marks have even total parity individually. The total exterior sign is common on each cochain degree. The doubleton produced is traceless. For $U U$ its two spatial labels are alternating and the two $U$'s commute, so its colour lies in $\Lambda^2 H$. The $D z$ colour is also traceless.

After extracting the two factors this is a nonzero multiple of
$$
    \operatorname{Sym}^2(\Lambda^2 W)
      \xrightarrow{\ \wedge\ }\Lambda^4 W
      \longrightarrow M_0 .                                      \tag{2}
$$
To check this without assuming relative coefficients, the component anticommutes with the cost-preserving differential by the square identity. The ordinary tensor map therefore intertwines the rectangular action. This identity holds after removing the trace column since [joining a trace singleton to a path](../higher/translation.md#removing-one-column) gives two opposite terms. Equivalently take the coefficient of one exterior omission in the square on two unmarked variables. The $D U$ map has a unique colour factor and wedges the spatial labels. It is nonzero by joining an even pair $(0,1)$ with the traceless mixed pair $(0,3)$ on distinct spatial directions. Only the contraction of $1$ with $3$ contributes and the resulting pair $(0,0)$ is allowed on a triple. Normalize (2) by this entry. The difference now vanishes on $D U$ and $D D$. On $U U$ and $D z$ its value must be killed by all rectangular operations since they send the inputs into $D U$. The common kernel on the traceless doubleton is zero by the alternating product and exterior multiplication in five directions. The same reasoning on $U z$ uses the zero common kernel on the singleton. This proves (2).

## The injection before the quotients

The extraction and wedge alone give the $GL(W)$ map
$$
 \operatorname{Sym}^{37}\Lambda^2 W
       \longrightarrow \operatorname{Sym}^{35}\Lambda^2 W\otimes\Lambda^4 W .
$$
It is nonzero on $S_\lambda W$. In the skew generators $p_{ij}$ take its highest vector $p_{12}\operatorname{Pf}(p)^9$. The coefficient of the wedge of basis vectors in directions $3,4,5,6$ is obtained by
$$
     \partial_{34}\partial_{56}-\partial_{35}\partial_{46}
                  +\partial_{36}\partial_{45}
$$
where $\partial_{ij}$ differentiates in $p_{ij}$. Evaluate at $p_{12}=p_{34}=p_{56}=p_{78}=1$ with every other independent entry zero. The three signed terms give
$$
                      9^2+9+9=99 .
$$
Indeed the Pfaffian on these four directions has factors $p_{34}p_{56}-p_{35}p_{46}+p_{36}p_{45}$. The input occurs once by the paired-row decomposition. Complete reducibility gives a split injection on the indicated summand. The splitting commutes with the rectangular action and still splits after tensoring by $N$ and taking cohomology.

By the vertical Pieri rule the only paired target partitions obtained on removing four boxes have paired lengths
$$
                      (10,9,8,8),\qquad(9,9,9,8).
$$
Indeed each of two whole pairs must lose one box per row. Take $P$ to be either of these two Schur modules on $W$.

## Passing to the actual mark

Tensor (1) by $P\otimes N$. For the first quotient it suffices to show degree-six vanishing with spectator $\Lambda^4 E$. For the second inclusion it suffices to show degree-five vanishing with spectator $\Lambda^2 E$. In each case take the rectangular differential on $P$ first. The [enumeration](paths.py) uses two labels in the three possible types
$$
                 (k,c)=(2,-1),(3,0),(4,1)
$$
with their actual symmetries. The [ranks](ranks.log) are
$$
\begin{array}{c|rr|rr}
 \text{paired lengths} &
 \multicolumn{2}{c|}{m=6,\ \Lambda^4 E}&
 \multicolumn{2}{c}{m=5,\ \Lambda^2 E}\\
 &\text{dimension}&\text{outgoing}&\text{dimension}&\text{outgoing}\\ \hline
 (10,9,8,8)&0&0&1&1\\
 (9,9,9,8)&0&0&3&3 .
\end{array}
$$
The one-box differential already suffices. Thus both maps in (1) used in the direction $\Lambda^4W\to M_0\to M$ are injective on the specified cohomology. The second uses the absence of the preceding quotient group. Together with the split injection this proves detection by the component (2).

Finally, subtract the boundaries at lower costs and in every other cost-four group by the [rectangular ranks](rectangular.md#ranks). The cost-five equation for $(2,3,3)$ now makes the image of the possible cost-four class a boundary. The injection forces that class to vanish. All higher middle costs were already exhausted. This proves the required scalar vanishing before returning through the endpoint sequences.
