# The scalar equation on the projective line

With four spinors, eighteen positive skew arguments and forty-five spatial derivatives, every actual gauge cocycle at determinant nine is cohomologous to one of relative spinor order at most **nine**. Here the gauge differential includes all positive Taylor actions on the spinors. No vector equation is needed for this bound. In particular it covers the orders 24 down to 10 left after the [mixed calculation](mixed.md).

Work initially with four ordered Dirac spinors. Use the two rotations in the [exterior model](top.md#the-two-direction-quotient) in dimension sixteen. Use the momentum of the fourth spinor to eliminate total derivatives. Write $Q$ for the number of skew arguments, $l$ for the total order of the other three spinor momenta, $i$ for a resolution degree and $q=Q-i$. All final assertions on scalar coefficients use the spatial rectangle $(9,9,9,9,9)$.

## The bundle of formal coefficients

Use the Gram polynomial ring on auxiliary vector labels, as in the [orthogonal resolution](../spin-kernel.md#resolving-the-covariants). Let $P_p$ be the free module with exterior degree $2p$ in the labelled vectors with the two creation species. Thus for label space $U$ and species plane $Z$ the generators are
$$
                       \Lambda^{2p}(U\otimes Z).
$$
Polarize the labels, take each skew pair and impose the required jet symmetries at the end. Then $P_p$ consists of diagrams with $p$ nonempty open paths and arbitrary closed traces. No empty pair occurs. The mixed trace $C$ contracts two creation labels by the alternating species pairing times their Gram entry. Give $P_p$ weight $2p-16$. The torus and the lowering $C$ act as the lower triangular subgroup of the first rotation group $SL_2$. We only need the lowering on this module. Multiplication by the empty pair need not preserve it.

Each of the four skew actions preserves the sum of these free modules, allowing two fresh labels for its input. In fact the simultaneous action is substitution on old vector labels. In the traceless part the three first-rotation weights act by
$$
                      X,\qquad [C,X],\qquad [C,[C,X]]/2 ,
$$
where $X$ appends a singleton in the prescribed symmetric species pair. The zero-weight operation uses one Gram pairing and the lowering operation uses two. These formulas give the Borel covariance and the four commuting Lie actions before evaluation. To verify the identities use the ordinary Clifford model in all sufficiently large even dimensions. None of the operations in the identities uses the empty pair or a dimension loop. The scalar shift in the torus generator disappears in commutators. Independence of labelled metric contractions in the stable range proves the formal identities. At dimension sixteen ordinary evaluation intertwines the Borel action with the one on the actual exterior model.

Take the bundle associated to this lower triangular action on the projective line of the first rotation, tensor by $\mathcal O(-2)$ and take derived sections shifted by one. Here a weight $k$ gives $\mathcal O(k)$, since the lower triangular group stabilizes the second coordinate line of weight $-1$. The quotients by path number give $\mathcal O(2p-18)$. In a frame $g$ of the first rotation use the Clifford action with the four axes rotated by $g^{-1}$. This transforms by the prescribed Borel action on changing the frame. The gauge differential on this bundle consists of positive splitting and the four skew actions times the [positive translations](../spin-ten/comparison.md#a-lift-on-all-gauge-orders) on the respective spinor momenta. On eliminating the fourth momentum the fourth translation difference vanishes. The action is square zero by the representation identities. One may equivalently start with the first three actions alone on the three independent variables. No momentum derivative acts on the frame.

Here is a two-term model for the derived sections. Use regular functions on $SL_2$ tensored with the coefficient and take total right weights $2$ and $0$ **before** the twist. From the first space to the second use
$$
                          R_f+C ,
$$
where $R_f$ differentiates $g\exp(tf)$ at $t=0$ for the elementary lower matrix $f$. Indeed the frame projection is affine. On the fibers take torus invariants and the two-term cochains of the additive lower subgroup. Locally trivializing the frame bundle makes this the polynomial de Rham complex in one variable, after the triangular change by the coefficient action. Its only local cohomology is the associated sheaf in degree zero. The shift makes section degree $c=0,1$ contribute $i=1-c$. The rotated actions commute with $R_f+C$ since differentiating the inverse frame cancels the commutator with $C$. Use the ordinary total-complex signs between this arrow and the gauge differential.

Evaluation, followed by multiplication on the actual coefficient by $g$, takes the bundle to a constant coefficient tensored with $\mathcal O(-2)$. The right derivative then has no $C$ term. Project the second space to the constant matrix coefficient, killing the first space. This represents $H^1(\mathcal O(-2))$ and gives a chain map to the actual gauge complex.

## The two surviving rows

First reduce the two-term arrow alone. By the matrix-coefficient decomposition of regular functions, the right representation of spin $a$ comes with the dual left representation. Only integral $a$ can occur at the required weights. In the right string use vectors $v_j$ of weight $2a-2j$, with $R_f v_j=(j+1)v_{j+1}$ and $v_{2a+1}=0$. The source and target at index $j$ are respectively
$$
                        P_{9-a+j},\qquad P_{8-a+j}
                 \qquad (0\le j\le2a).
$$
Negative indices are zero. Cancel all isomorphisms from $j$ to $j+1$. The remaining rows, with the full left spin $a$, are
$$
 \begin{array}{c|c|c}
       i&\text{module}&\text{range}\\ \hline
       0&P_{8-a}&0\le a\le8\\
       1&P_{9+a}&a\ge0 .
 \end{array}
$$
For $Y\in P_{9+a}$ a lift of the surviving source is
$$
       \sum_{\substack{0\le j\le 2a\\\text{right string}}}
           (-1)^{2a-j}\frac{j!}{(2a)!}\,v_j\otimes C^{2a-j}Y .
$$
Every target with $j>0$ cancels. The remaining map is $C^{2a+1}/(2a)!$ to $P_{8-a}$, zero when the latter is absent. On the target row the evaluation is the primitive projection times a nonzero coefficient. Indeed at weight $-2a$ the projection to first spin $a$ is exactly the lowest string component. The invariant pairing of two opposite matrix coefficients of that spin gives $1/(2a+1)$ up to choice of the dual basis, and vanishes between different spins.

The [first two terms of the actual resolution](finite.md#the-first-relation) have precisely this description, with a restriction on the species spin $b$ in row one. At $p=8-a$ the physical columns are $p+b,p-b$ with $0\le b\le p$. At $p'=9+a=17-p$ the corresponding first relation has transposed rows $p'+b,p'-b$. Its arrow is a nonzero multiple of $C^{2a+1}$ by the [cap calculation](finite.md#the-cap-on-the-first-relation). Thus row zero is common and in row one the additional generators are exactly
$$
                              p'+b\ge18 .                         \tag{1}
$$
This includes the entire row when $a>8$. The map to row zero vanishes on these additional generators by species spin.

Transfer the remaining differential through the cancelled pairs. The contractions preserve label degree, are Gram-linear and commute with splitting, since $C$ is a natural contraction. One can perform cancellation coefficientwise, expanding in the number of fresh skew arguments. Only finitely many can enter at fixed spatial weight. The term with $s>0$ fresh arguments raises $i$ by $s-1$, lowers $l$ by at least $s$ and adds at most $2s$ generator boxes. The one-letter term modulo Gram factors is ordinary multiplication by the singleton on the creation species. In row one its first rotation coefficient is multiplication by the binary quadratic of that axis. Indeed the input right coefficient has lowest weight $-2a$ and the multiplier has lowest weight $-2$. Their product lies in spin $a+1$ with lowest weight $-2a-2$. In particular this computation uses the entire row one before imposing (1).

## Comparison in degree eighteen

Use the minimal free resolution of the actual orthogonal coefficient and lift the four skew actions as in the [projective construction](../spin-ten/comparison.md#a-lift-on-all-gauge-orders). In that argument use four copies, with strict diagonal substitution and three complementary directions. Alternatively after eliminating the fourth momentum use just three independent copies. Compose the transferred inclusion of the two rows with evaluation. This map to the actual coefficient lifts to a chain map to the minimal resolution.

For detail, the zero-letter part is a comparison of free complexes with the given map on degree zero. Choose the lift in degree zero by the primitive presentation. In degree one the computed power of $C$ lifts by the first relation, and (1) can be sent to zero. For each $s>0$ solve the intertwining equation on $s$ alternating fresh letters. Its error commutes with the free differentials by the equations at smaller $s$. On passing to the actual target it is zero, using the given evaluated chain map. In fact the latter has no higher terms, since the added homotopy in the two-term complex lands in section degree zero which evaluation kills. The error has homological shift $s-1$. On the free generators of degree zero lift it one step in the target by exactness, and on the generators of degree one lift after subtracting the already solved part on their differential. Take equivariant projections as in the projective construction. All comparisons commute with old-letter splitting by naturality. The factors on fresh inputs are the translation differences, with products on split letters given by the translation identity. Hence the $s$-letter comparison raises $i$ by $s$ and costs at least $s$ momentum derivatives. The resolution augmentation itself is a quasi-isomorphism by filtering by the number of skew arguments.

Take the mapping cone with the resolved actual complex unshifted and the two-row complex shifted by one. For a generator with transposed diagram $\nu$ use on both sides the filtration by
$$
                              l+|\nu|/2-i ,
$$
using the original $i$ before the cone shift. A free differential with $k$ Gram factors changes this index by $1-k$. A differential with $s$ fresh letters costing $d$ momentum derivatives changes it by at most $1-d$. The corresponding comparison changes it by at most $-d$. Thus in the associated complex only splitting, linear Gram arrows, first-order singleton insertion and the constant comparison remain.

This comparison identifies row zero and the allowed part of row one, up to invertible scalars. Equivalently the constant map on generators in degree one is forced by the first-relation arrow and minimality, since the kernel of that arrow lies in the positive Gram ideal times the first-relation module. Its image is the subcomplex of actual resolution degrees zero and one. Its kernel consists of (1). The cone therefore has a subquotient calculation with just

* the resolved actual complex modulo the first two rows,
* the additional part (1) shifted by one.

Indeed quotient first by the cone on the map to its image. That cone is quasi-isomorphic to the kernel shifted by one. No splitting of the differential across these parts is required.

In both tests filter next by $l+i$, so splitting is taken first. The [path calculation](../README.md#the-open-paths) gives exterior first-jet words and arbitrary jets of the two closed currents $D,C_4$. The next differential is linear joining and the first-order singleton insertion, since both lower $l+i$ by one. Filter this page by the number of closed factors. A new closure increases that number. All pre-existing closed factors are spectators. For the first test the [higher resolution calculation](currents.md) gives zero in degree eighteen in every such layer. This includes the [two-tail family](double.md) and the [three-head insertion](radical.md). For the second test the source is in original degree nineteen with $i=1$, hence $Q=20$. The [excessive species calculation](extras.md) gives zero there. In particular this last test needs twenty letters even though the original question has eighteen.

The filtrations are finite in each fixed weight. This proves vanishing of the cone in degree eighteen, hence **surjectivity** from the derived sections to the actual gauge cohomology at this degree. It neither assumes nor requires injectivity one degree higher.

## The relative order on the bundle

Return to the original two-term section complex, before cancelling any right string. Filter by $l+i$. The first differential is gauge splitting. On its cohomology the next differential is $R_f+C$ together with the first Taylor part of the **full** rotated skew action. Both parts lower $l+i$ by one. At this step $q+l+i=Q+l$ is constant. Filter this differential by $p+l$. The trace $C$ lowers it, as does each first Taylor operation using a Gram pairing. The associated complex therefore computes derived sections of the lines $\mathcal O(2p-18)$ with just the singleton creation differential.

After the [three-axis change](tail.md#three-independent-momentum-directions) let $X_j$ be the three independent exterior columns of singletons, $p_j$ the three momentum variables in those axes and $F_j$ the binary quadratics. The differential is
$$
                       \sum_{\substack{1\le j\le3\\\text{axes}}}
                          F_j\,X_j\cdot\partial_{p_j}.
$$
Compute the cohomology sheaves first. Away from the six simple roots the surviving summand has $l=0$. At each root only one axis can remain. In positive degree its differential is a parameter times the ordinary exact Koszul differential $\delta$. The [local calculation](local.md#local-calculation) gives the image of $\delta$ modulo the parameter, of spatial type
$$
                        (l+1,1^{n-1}),\qquad n\ge1
$$
for $n$ singletons. Thus $l\le8$. The cohomology sheaves have section degrees zero and one only. In total degree eighteen all possible contributions therefore satisfy
$$
                         l+i=l+1-c\le9 .
$$
The fixed $Q+l$ on this page makes this bound valid for the indicated filtration degree of the section complex. There is no assertion of exactness of a fiber obtained by setting a quadratic to zero.

Consequently the lift can be reduced by boundaries to $l+i\le9$. Evaluation to the actual complex uses only $c=1$, hence $i=0$ and $l\le9$. Restrict back to positive chiralities and alternate. Replacing the eliminated momentum by the negative sum of the others and of the spectator momenta never increases $l$. Lift the primitive by the actual invariant projections and subtract its [full wall boundary](../../eleven.md#a-closed-pair-in-all-grades-at-nine). Its vector and higher-spinor components and the changes of the two higher defects are retained.

The [local transport test](local.md) alone does not prove that this remaining scalar is removable. That would require control of the outgoing vector equation under the comparison or a direct source calculation.

Run `bash bundle.sh` for the finite tests. The higher-family and excess calculations are due to the independent reviewer `mt_scale_review`, the three-head normalization and an independent check of the two rows to `mt_five_review`.
