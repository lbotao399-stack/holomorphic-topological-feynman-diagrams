# The three positive-frame tests of the eleventh residual

Assume a solved [strict Ward prefix](../uniform.md) through order ten at unit cubic coupling, with the [common relative first four corrections](../frame-insertion.md#one-choice-at-order-four). For the actual eleventh residual, the three tests carrying a positive frame degree in [the order-eleven bound](eleven-pencil.md) vanish. Thus the only remaining tests on this open are the two frame-free normal cycles at index four, now paired with planar degree twelve and weight thirty. We do not assume a solution at order eleven or establish existence of the preceding prefix here.

## Projecting the nonlinear frame equation

Absorb the powers of $14\,155\,776\pi^{10}$ in the coefficients $S_j$ by writing everything in powers of $\lambda$. On the integrated complex use the [moving group substitution](../frame-insertion.md#projection-to-a-group-degree), writing group forms on the right. Denote the shifted graded Lie bracket on interactions by $[-,-]$, so variations of the action are odd. Let $D$ be the linearization at the prefix plus the group differential and let $U$ be the difference of the moved and unmoved corrections. This difference starts at order five. It has no group-degree-zero term by invariance. The relative conditions give zero shift at the first four corrections, including $J$, since its varied insertion vanishes and the remaining functional is homogeneous of positive arity.

If $R_{11}$ is the residual with its power stripped, the difference of the defects gives
$$
              DU+\tfrac12[U,U]=\lambda^{11}(R_{11}^g-R_{11})
                                        \pmod{\lambda^{12}}.       \tag{1}
$$
Indeed moving a higher vertex is simply substitution on its external vector fields. Insertions on classical vertices cancel by [subdivision](../../curvature-coupling/fourth-order/subdivision.md), with the other vertices held fixed. This argument is multilinear in all their remaining external flags, so it also handles several insertions by marking one classical insertion first. The classical tree action includes the group differential. Terms containing two differences in a positive-loop contact start at order thirteen. This explains why only the bracket occurs quadratically in (1).

We need a linear equation for either primitive frame degree $f=3,7$. Use a contraction $K$ of left-invariant group forms onto the bi-invariant representatives with projection $\Pi$. It can be obtained from the compact form by Hodge decomposition, with $\Pi K=0$ and $K$ zero on one-forms since the differential on constants is zero. Use the tensor-product sign. The bulk linearization acts on the coefficient factor alone, so $DK+KD=1-\Pi$. Put $V=KU$ and set
$$
                 W=U-DV+[V,U]-\tfrac12[V,DV].
$$
The terms of orders five and six of $W$ equal the bi-invariant projections of those of $U$ by $DU=O(\lambda^{10})$. Moreover
$$
                 DW+\tfrac12[W,W]=DU+\tfrac12[U,U]
                                             \pmod{\lambda^{12}} .
$$
In fact $D^2$ is zero through order ten. Differentiating the two displayed brackets of $V$ requires the derivation rule only through order one, where it is Jacobi. Terms with $[V,DU]$ are above the cutoff. The terms $[DV,U]$ and $[DV,DV]/2$ cancel those from the change of $[U,U]/2$.

Only products of orders five and five or five and six contribute to $[W,W]$ here. No two positive group cohomology degrees sum to three or seven. Use harmonic projection in these degrees and write $P_j$ for the resulting coefficient of $W$ and $L$ for the projection of $R_{11}$. Through order nine $P_j=\Delta_f S_j$, since the bracket correction begins at ten and $\Pi DV=0$. In particular $P_5=0$ for $f=7$ by [the six-input theorem](../frame-insertion.md#four-and-six-inputs). We have
$$
       \widehat D \sum_{j=j_0}^{10}\lambda^j P_j
                  =\lambda^{11}L\pmod{\lambda^{12}},
                 \qquad j_0=5\ (f=3),\quad j_0=6\ (f=7),           \tag{2}
$$
where the last coefficient is taken modulo $Q$-boundaries. Here $\widehat D$ initially denotes the integrated linearization. The polynomial operations on group forms and the correction brackets preserve the differentiated-vector complex. They need not preserve the Ward identities on the $P_j$.

Use the [grounded lift](../grounded-contact.md) to put (2) on absolute cochains supported at $F(0)=0$. At order $j$ put $T=2j-3$. The required ordinary degree of $P_j$ is $T+11-f$ and that of $L$ is $31-f$. The integrated lengths are at least eight. The puncture vanishes in each required $P_j$ degree by [the same lifting checks as at nine and ten](physical-higher.md#the-four-projected-equations): at $T=7,11$ use $9-T+\{0,7,9,16\}$, at $T=9,13$ the plane groups vanish, and at $T>12$ the degrees used are above eighteen. The final comparison is an isomorphism. This proves the simultaneous lift by matching each primitive and then its difference class, preserving (2).

## A bound on the number of normal derivatives

We strengthen [the transfer by regular operators](plane-transfer.md#transfer-by-regular-operators). For a positive-order monomial on the reduced slice whose normal index change is $\Delta R$, the number of differentiations in $M,z,U,\Xi$ is **at most $\Delta R$**.

Use the cost $C$ of [the ambient fields](plane-transfer.md#a-filtration-on-every-ambient-field), and let $s$ count derivatives in the soft coordinates of that calculation. Before transfer every positive-order term satisfies
$$
                             \Delta C\ge1+2s.                      \tag{3}
$$
With hard external waves, the cost at a root flag for a soft normal form, normal vector or plane-area coefficient is at least $2,3,4$ respectively, compared with the coordinate costs $0,1,2$. These are precisely the potential, normal-vector and remaining potential flags in the exterior bases. Thus the incidence inequality (4) there gains two units per such derivative. With soft outputs only, an order-$j$ term differentiating in $d$ letters has $\Delta C\ge4j+1-d$. Since $d\le1+2\lfloor j/3\rfloor$ for $j>0$, one has $4j\ge3d$ and (3) follows.

The regular split coordinates and their inverse preserve the cost filtration and at minimum cost preserve the soft algebra. Every coordinate has parity equal to its cost modulo two. In the chain rule a new soft derivative produced by a block of hard derivatives alone therefore costs at least two extra units: the term of minimum cost in that soft coordinate has no hard dependence. Each other block producing a soft derivative already contains an old soft derivative. This proves (3) in split coordinates as well.

The linear pairs in the splitting are separately soft or hard by plane equivariance. The pair homotopy lowers cost by one and preserves the number of soft derivative symbols. Compositions add the cost bounds and use at most the sum of the derivative counts. The split classical differential acts separately on the soft algebra and the hard algebra, increasing cost by one. For the soft part of its commutator with any operator, a derivative on a soft coefficient of the classical differential uses a soft derivative before introducing one, while the terms with no such contraction cancel at the highest differential order. Thus the classical commutator preserves the asserted bound with one additional cost unit. The successive regular conjugations in the transfer now preserve (3) inductively. They may also be taken equivariant under the normal stabilizer by using invariant splittings on the linear modules. The reduced relation $\Delta C=1+2\Delta R$ proves the bound. It applies on all the normal jets, before testing a cohomology class.

## Removing the first two projected coefficients

Use the [fixed completed slices](physical-pencil.md#a-fixed-slice-with-only-three-supports) at $N=2$ for $f=3$ and $N=2,3$ for $f=7$. Let $a$ count scalar linear normal ghosts and $h$ nonlinear vector ghosts. After the three shift residues the plane weight and degree on a closed projected coefficient are
$$
                   w=2(T-R),\qquad n=5-f+2R-h-a .
$$
By (3) we only need $R\le5$ for $f=3$ and $R\le8$ for $f=7$. The first two orders, including their common lift, are precisely the pair in [the ninth and tenth order calculation](physical-higher.md#local-rows-and-the-first-coefficient). Thus the first coefficient is locally exact. Subtract its full differential with all higher terms as in that calculation. The next coefficient is now closed. Its remaining possibilities, from [the degree list](physical-eleven.log), are
$$
             R=T-4,\quad (n,w,h+a)=(7,8,5),\ (10,8,2)
$$
at $T=9,11$ respectively for $f=3,7$. The first row is zero by [the seven-letter argument](physical-higher.md#removing-the-seven-letter-plane-row-of-the-second-coefficient).

For the second row, repeat that argument with the **physical plane** subgroup $SL_2$ in place of the normal subgroup. More explicitly the global degree-three operation on the first coefficient vanishes by (2) of that argument, including its supported-kernel check. Acting on the first two orders together with the degree-three operation therefore gives a pair represented by zero followed by a global closed term $Y$. Locally, the plane subgroup coefficient of the second closed term equals the restriction of $Y$ up to $V_J$ applied to a closed local class of degree four less than the original first coefficient. This follows by subtracting an exact pair for $Q+\lambda V_J$. The plane subgroup preserves the three supports and the point of completion. Its degree-three operation is the restriction of the ambient primitive with nonzero coefficient by the quadratic Chern polynomial.

The projection of $Y$ needed here has $R=T-4,n=7$. Its component at $a=0$ is zero by [the normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight). The signed form count after $H$ is $T-2R-1=7-T<0$ with puncture combination $3(T-R-1)=9>0$. At $N=3$ an $a=1$ component is zero by the [normal moving-frame argument](physical-pencil.md#the-first-term-is-locally-exact). There is no other scalar linear degree with $h+a=2$. The ambiguity has no antecedent at or below this index by [the degree check](physical-eleven.log), and a larger index cannot enter by (3). At weight eight the plane subgroup detects the degree-ten group from degree seven by [the plane frame map](toric.md#two-consequences-of-the-moving-frame). Hence this second row vanishes as well.

These first two coefficients may now be removed in the completed equations. One can remove the first on the whole slice. For the second the degree lists in [the earlier calculation](physical-higher.md#local-rows-and-the-first-coefficient) have only the two displayed rows even without the index cutoff. The removals are by the full differential and change the final coefficient by a $Q$-boundary. In particular they can be performed before applying any further group operation.

## The degree-ten frame component

Start with $f=7$. After the two removals, (2) begins at order eight. Apply the degree-three operation of the plane subgroup directly to these local equations. Only the linearized terms through order three occur. They commute with the moving operation, with $Q$ including the group differential. For the tree terms this is the varied relative insertion property. For the positive-loop term the proof of [subdivision](../../curvature-coupling/fourth-order/subdivision.md#the-tensor-contraction-and-the-sum) holds on the grounded operator: compensate the marked momentum at the distinguished vertex, whose uncontracted factors are left untouched. The splitting differential already consumes the linear momentum, so the edge sum is the same before evaluating any other currents. This also follows by testing on a polynomial coefficient at that vertex as in [the unintegrated identity](../grounded-contact.md#why-polynomial-tests-give-an-operator-identity). The operation extends to the completion by finite differentiation at each group degree.

The resulting output tests precisely the product of the frame primitives of degrees seven and three, by [composition of frame changes](doubles.md#removing-the-larger-frame-degrees). The new input formula has $f=10$. For $T=13,15,17$ the [plane degree check](physical-eleven.log) through index eight leaves only
$$
                         T=15,\quad R=8,\quad (n,w,h+a)=(9,14,2).
$$
Transfer by the [normal index filtration](plane-transfer.md#the-normal-index-and-the-coefficientwise-plane-operator). Free cohomology terms at all smaller indices are absent, so those indices can be removed first. At index eight set $z=0$ in the associated graded. The differential is the normal differential plus the plane differential, whose positive-order operators increase $n$ by one and leave the normal factors unchanged. The order-nine free term above would have to reach $n=9,w=22,h=3$. A word of $l$ positive operators has at most $l-1$ homotopies, each decreasing $n$ by at most one. It cannot preserve $n$. Equivalently every surviving word keeps at most two nonlinear vector ghosts. This proves vanishing on both charts.

## The degree-three frame component

For $f=3$ the remaining local free terms through $R=5$ are
$$
 \begin{array}{c|c|c|c|c}
 T&R&n&w&h+a\\ \hline
 11&4&9&14&1\\
 15&4&9&22&1
 \end{array}
$$
by [the same enumeration](physical-eleven.log). The target at $N=2$ has $R=5$, $n=11$, $w=28$, $h=2$, $a=0$. Thus only terms raising the index by one can enter. We keep the entire formal neighborhood of the double root.

In the normal block use $\sigma Z$ as traceless coordinate in place of $Z$ in [the block chart](doubles.md#a-chart-through-the-double-root), an invertible formal change since $\sigma(0)\ne0$. Let $J$ here count all normal letters, including this traceless coordinate, $z,U,\Xi$. The ordinary normal differential raises $J$ by one. The scalar part of the linear pencil acts trivially on the positive modes, and the traceless part acts linearly. All other normal terms of [the fixed differential](physical-pencil.md#a-fixed-slice-with-only-three-supports) are quadratic. Hence normal cohomology may be represented homogeneously in $J$ and the contracting homotopy lowers $J$ by one.

Both input rows have $h=1$, $a=0$. On invariants their ordinary normal cohomology splits into the groups of $\ker H$ in exterior degrees one and two by $\delta,H$, which preserve $J$. These groups vanish at $J\le3$. To check this, reduce first modulo the quadratic block invariant. For exterior degree $j$ and nonlinear length $\ell$ a highest vector of charge $q$ has $J=\ell+q$, by the [equivariant polynomial description](doubles.md#equivariant-coefficients-at-the-collision). The nonempty spaces through $J=3$ at $R=4$ have the following [rational ranks](physical-eleven.py).
$$
\begin{array}{c|c|c|c|c}
 j&J&\text{dimension}&\text{incoming}&\text{outgoing}\\ \hline
 1&2&1&0&1\\
 2&3&2&1&1
\end{array}
$$
These are the nilpotent differentials, with the raising action stacked as in [the local ranks](eleven-pencil.md#local-elementary-divisors). Multiplication by the quadratic invariant increases $J$ by two, so the same vanishing before reduction follows by induction from the exact sequence of multiplication. Thus each source representative can be taken with $J\ge4$.

For the target apply $H$ at $z=0$ to reach exterior degree three in $\ker H$. Its unique detecting summand has $J=4$: it occurs at grade $J-3=1$ in [the special calculation](eleven-pencil.md#local-elementary-divisors), and reduction modulo the parameter is injective on this simple torsion summand. It suffices to prove the output has no such coefficient.

For a reduced operator increasing the index by one, (3) permits at most one normal derivative. At least one nonlinear normal letter is required in its coefficient. Equality $\Delta J=0$ would therefore require one normal derivative and one nonlinear normal letter. At index $i$ the auxiliary normal $SL_2$ representation of a nonlinear mode has binary degree $2i+2$. At index zero both the traceless coordinate and the linear ghost have binary degree two. An index increase by one would intertwine this representation with binary degree $2i+4$, impossible since the plane inputs and outputs are trivial under this group. Thus
$$
                             \Delta R=1\quad\Longrightarrow\quad
                             \Delta J\ge1 .                        \tag{4}
$$
At fixed index, the positive operators have no normal derivatives. Their terms depending on the normal letters increase $J$ by at least two, since the only allowed letters there are $z$ and the traceless coordinate, neither containing a scalar. The terms of $J$ increment zero act on the plane alone.

Finally split the undeformed plane complex and the normal complex separately. In the tensor product take the sum of the plane homotopy and the normal homotopy multiplied by the plane representative projection, with tensor signs. The normal homotopy $K$ has $K^2=0$ and annihilates the inclusion of normal representatives, while projection annihilates $K$. Such splittings exist degree by degree in $J$, with the same continuous convention as [the earlier transfer](physical-higher.md#transfer-through-the-grounded-two-loop-operator). Solving recursively leaves words of positive operators separated by homotopies on free representatives. The operators and homotopies preserve or increase $R$. Any contributing word therefore has exactly one operator as in (4). If $l$ of its positive operators involve the normal letters, at most $l-1$ normal homotopies occur in a nonzero term. Indeed all intervening pure plane operations commute with those homotopies up to the tensor sign, so consecutive normal homotopies with no normal action between them give zero, as do normal homotopies beyond the outermost normal actions.

Every such output has
$$
                      J\ge4+1+2(l-1)-(l-1)>4 .
$$
The application of $H$ does not change this count. This excludes the remaining positive-frame component. At index four the two frame-free tests require a separate argument.

Run `python3 -IB physical-eleven.py | cmp - physical-eleven.log` for the [degree lists, low ranks and inequalities](physical-eleven.log).
