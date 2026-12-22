# The three-vector kernel at eighteen gauge letters

In the [order-seven model](../full-seven.md#lifting-the-actual-cocycle) take the span of substitutions of one bracket in the seventeen-letter component. Divide by the [substituted seventeen-letter relation](../descents/README.md). Evaluation into actual adjoint $E_8$ tensors is injective on this quotient for **all 288 ordinary eighteen-letter types of height at most eight**. Consequently on the kernel of this evaluation at determinant order eight,
$$
                             H^3(d_X)=0.
$$
This is the first kernel step of the [eighth-order lift](../minimal/README.md#relation-quotients-and-remaining-tests). It uses the bracket span only. Every product here has at most seventeen initial slots, so neither the eighteen-slot generators nor products starting with eighteen slots enter the proof.

## A height bound from a single coordinate

Take integrated positive scalar and divergence-free vector jets with $40+h$ derivatives at vector degree $h$. In degrees $0\le h\le3$ and on $q\ge15+h$ scalar slots, an ordinary colour of height greater than eight gives zero transport cohomology. We use the transpose of the colour diagram for the kinematic symmetry.

Prove this by induction on $h$. Choose a corner deletion preserving height at least nine, possible since $q>9$. Restriction to permutations of the other $q-1$ letters detects any nonzero irreducible copy in this branching summand. The [positive scalar exact sequence](../isotropy.md#restoring-positivity) permits arbitrary derivatives on the last scalar. Indeed the only possible kernel on cohomology comes from degree $h-1$ on the deleted type and vanishes by induction, or by nonnegative degree at $h=0$. The [translation bound](../current.md#integration-and-gradient-shifts) applies since $5(8+h)>5+5h$. Integrate by parts off that scalar.

At the point take a highest polynomial in the remaining scalar labels. Its first scalar has multiplicity $r\ge9$, the first row length of the transposed deletion. Restrict to its nonzero gradient. The omitted locus has codimension five and the polynomial cochain terms are free over the five gradient coordinates. Thus support cohomology starts in degree five and restriction is injective. Use this function as the coordinate $x$ in a unit-volume frame, by the [moving-frame argument](../scalar-one.md#reduction-to-the-stabilizer). On a gradient chart supplement it by four linear coordinates and correct the Jacobian by integration in the last one. The base is an affine tower over punctured five-space, with de Rham cohomology only in degrees zero and nine. The stabilizer of $x$ is connected, with linear part an extension of $\mathrm{SL}_4$ by a vector group and higher part prounipotent. Its action on its cohomology with the residual jets is trivial by insertion. The filtration by base form degree therefore injects the cohomology through degree three into stabilizer cohomology at this frame.

Take pullback by $\operatorname{diag}(s^4,s^{-1},s^{-1},s^{-1},s^{-1})$. The distinguished scalar supplies $4r$ units of weight. Each remaining derivative has weight at least $-1$. A stabilizer vector has no upper $x$ component, so its upper index contributes $+1$. The net weight is at least
$$
                   4r-(40+h-r)+h=5r-40>0 .
$$
Equivalently compensate the pullback on the fixed scalar by scaling its label by $s^{-4}$. The residual stabilizer cochain would have to have weight $-4r$, below its lower bound $r-40$. There is no invariant class. All the arguments are on homogeneous polynomial cochains. Splitting ordinary colour types before substituting jets commutes with transport and integration.

## The formal trace kernel

Write $L$ for free Lie on the ordinary letters, $M_\lambda=(S_\lambda L)_L$ and $C_j=M_{(j)}$. The [character check](check.py) removes 83 types covered by the [scalar](../support/), [one-vector](../h1/), [tetrahedron](../old18/) and [two-vector](../two18/) comparisons. On the other 205 types use the [orthogonal restriction](../old18/README.md#removing-the-orthogonal-kernel). A relation maps after reflection averaging to an element of the formal skew-trace kernel $K$ of cyclic degree at most sixteen. Indeed even cyclic degrees are preserved by Lie substitution, and at most seventeen initial slots are available.

Of the 37 copies in $K$, the [orthogonal comparison](../kernel/README.md#the-comparison-complex) gives zero from the independent-row kernel $P$, thirty from the odd seventeen-letter generators and seven detected by doubled rotations at degree eighteen. The **top** tests in the [receipt](replay.log) remove the last seven. The remaining thirty have neither $(8,8)$ nor $(10,6)$ signature, since a single bracket on two symmetric powers has third row at most one. Nor does $M_{(8,4,4)}$ have either signature, by the three initial rows. All other terms of degree sixteen have an external metric, except the double octic. The [five columns](diag.txt) separate the latter in its diagonal quotient on $(10,4,2,2),(9,5,2,2),(8,6,2,2)$ by the [two octic signatures](../h1/README.md#the-formal-cyclic-projections).

Test $K$ together with the mixed tetrahedron $M_{(8,4,4)}$ on $(8,4,4)$, replacing this signature by $(6,6,4)$ for
$$
 (7,5,5,1),\ (7,5,4,1,1),\ (6,5,5,1,1),\
 (7,4,4,1,1,1),\ (6,5,4,1,1,1),\ (6,4,4,1,1,1,1).
$$
At each type only one three-block signature is used. Any additional top tests vanish on both the remaining kernel and the tetrahedron. Every other remaining source at degree sixteen has an external metric, excluded by either signature. The [joint ranks](replay.log) on $K$ and the tetrahedron give
$$
                 37+114-142=9
$$
as an upper bound on the multiplicity of the space of pairs satisfying these tests. An actual relation gives such a pair, its formal image and its mixed tetrahedron coefficient. We show below that zero pair implies zero relation before quotienting. The nine copies of $M_{(7,5,5)}$ already give relations in the bracket span with [independent projections](../descents/README.md#ranks-after-substitution) into $M_{(8,4,4)}$. Hence they exhaust the kernel.

## The second tetrahedron signature

The $(8,4,4)$ coefficient was [tested on commuting rotations](../old18/README.md#the-tetrahedron-coefficient). For the $(6,6,4)$ coefficient use the [same mixed tetrahedron](../seventeen/mixed.md#the-polynomial) and take $[t^2]F(X+tY,Y,Z)$. The determinant is unchanged. Writing $a,b,c$ for the three root evaluations on $X$ and $d,e,f$ for those on $Y$, the remaining factor becomes
$$
              [t^2]\,(a+td)^2(b+te)(c+tf)
                    =d^2bc+2adbf+2adec+a^2ef.
$$
Take disjoint supports on $x,y,z$ rotation axes and average over reflection. Only pure traces on each support survive. The degrees in the support sizes are at most $3,3,2$, respectively. Zero support gives zero. At positive support sizes use the product of the linear-coefficient weights $(-1)^{j-1}\binom mj/j$ in variable degree $m$. All grid points fit on eight axes. Reflect in an unused axis when possible, otherwise average over both signs of the last axis. With doubled roots and common $1/4$ omitted, the [coefficient of $xyz$](coeff.py) is $755$ modulo $1009$. This proves a nonzero three-block projection.

In three variables $S_{(8,4,4)}$ is $\det^4\otimes\operatorname{Sym}^4$. By the Cauchy formula the weight $(6,6,4)$ has multiplicity one, symmetric in the first two blocks. The [spin calculation](spin.cpp) uses the [previous transpose and signed matching rules](../old18/README.md#the-spin-tests) with
$$
              \det(X,Y,Z)^4\ell(X)^2\ell(Y)^2
$$
on those blocks, where $\ell$ is a linear form. Contract coefficients with the factorials of the coordinate counts. Unmerged ordinary labels above three have zero tetrahedron coordinates. Merged skew labels have their own coordinates. Using just one of the two three-block signatures in each joint test permits an arbitrary common nonzero tetrahedron scale.

## Vanishing of the coefficient with zero pair

The formal trace expansion now vanishes exactly, and the double octic and mixed tetrahedron coefficients are zero. Use [descending cyclic degrees](../seventeen/README.md#order-of-the-cyclic-projections).

At degree sixteen remove $C_{14}$ with one metric on $(14,2)$, then $M_{(10,4)}$ with one metric on $(10,4,2),(8,6,2)$ by the [two-row tests through sixteen letters](../sixteen/README.md#products-and-two-row-projections). Next remove $M_{(5,5,5)}$ with one metric on $(6,4,4,2)$. Its inner factor has fifteen or sixteen letters and separates by the [distinguished triple and its first brackets](../sixteen/README.md#the-new-three-rows). The external metric has length three or two respectively. It cannot enter the earlier tests, since at its initial fifteen letters one bracket at total cyclic degree fourteen leaves at least seven symmetric singletons in any eight-block or larger block, exceeding five columns.

Now take $C_{12}$ and $M_{(6,6)}$ with two metrics on $(12,2,2)$ and on $(6,6,2,2),(4,4,4,2,2)$ respectively. At degree fourteen take the single $C_{14}$ and then $M_{(10,4)}$ on $(10,4),(8,6)$. Use the [supplementary test](../sixpairs/) on $(10,2)$ after removing the single $C_{12}$. Indeed $C_{12}$ at fourteen letters has no $(10,4)$, and $C_{10}$ at twelve has no $(6,6)$. Thus the former projection is unaffected by the two-row factor and the latter test by a metric times $M_{(6,6)}$. The [calculation of the lower coefficient](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing) applies unchanged. At cyclic degree twelve the three-row generator has only three excess letters at its initial length, too few to leave at most five symmetric singleton slots in a ten-block or a twelve-block. Hence none of these tests receives a contribution from it.

Remove the bare $M_{(5,5,5)}$ on $(6,4,4)$ by the [three-bracket tests](../triples/). This precedes any supplementary test on $(4,4,4,2)$ because the three-row generator can itself contain an internal metric. Next take $C_{12}$ and $M_{(6,6)}$ each with a metric, retaining this metric on the single twelve and the two sixes or three fours. At degree twelve the bare $M_{(6,6)}$ separates by these same [six-pair projections](../sixpairs/). For the two sixes with metrics only internal lengths through sixteen are needed. All the high-factor projections used with external metrics contain no metrics themselves. Thus multiplication by the symmetric algebra of formal metric blocks preserves the injections.

At each degree finish with $C_8$ with metrics, then pure metrics, by the [nonvanishing highest single traces](../../../../type-i/exceptional/fourth.md#restriction-to-sixteen-dimensional-rotations). The same argument covers the lower degrees, proving the assertion on the zero pair.

## Replay

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. The [octic columns](diag.txt) use the [two-block convention](../cyclic19/README.md#columns-and-functionals). In the [spin columns](spin.txt) the tags **joint** and **six** use $(8,4,4)$ and $(6,6,4)$ respectively in the [spin convention](../old18/README.md#the-spin-tests). Every pivot modulo $1009$ gives a characteristic-zero lower bound. The two-row and three-row replays are in [sixpairs](../sixpairs/) and [triples](../triples/).
