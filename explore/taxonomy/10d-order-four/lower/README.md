# The four-input term on the fivefold realizes the full four-loop period span

Use the [bare operator and left derivatives](../ward.md), stripping the common loop factor. Count the input ghosts acted on separately from the holomorphic derivatives on their jets. At every prescribed total number of holomorphic derivatives **at least one**, the full four-input matrix elements of $Q_4$ on rational data span exactly
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
This holds for the defining trace pairing on $\mathfrak{gl}_N$ and $\mathfrak{sl}_N$ for each $N\ge17$, even with one fixed list of thirteen waves and fixed input colours. It is equality of rational spans of real numbers. No arithmetic independence involving $\zeta(5)$ is needed.

The [prior subdivision result](../../../circuit-general/high-four/lifts/README.md) gives the upper bound term by term. The [five-input term](../README.md) only uses rational numbers. The issue here is survival after all graph, colour, exterior and jet assignments at the next derivative order. In the family below the sum on **undifferentiated** inputs vanishes even though an individual surviving kernel equals $-1/438939648000000$.

## Matrix elements

Use the four ordered input components $\operatorname{tr}(D_j c)$ with $D_0,D_1,D_2,D_3$ successive units around the directed cycle on $1,2,3,4$ in that order. The thirteen output waves have colours $S_0,\ldots,S_{12}$ around the directed cycle on $5,6,\ldots,17$. A directed step from $a$ to $b$ means the unit $E_{ab}$. Extract the coefficient of their odd parameters in the displayed order at the origin. Each output wave has holomorphic momentum the coordinate covector indexed by its entry in
$$
 (1,2,3,\ 1,2,3,\ 1,2,3,\ 2,4,5,1).
$$
Any surviving input would have zero trace pairing with every output, including after holomorphic differentiation. The five-input symbol cannot act. Thus the result tests the complete operator.

Apply one holomorphic derivative to the **first** input only. In the table the entry is $A+B\zeta(3)+C\zeta(5)$, where $\zeta(s)=\sum_{k\ge1}k^{-s}$.

| Coordinate | $A$ | $B$ | $C$ | Sign |
|---|---:|---:|---:|---:|
| 1 | $-559129039746324599/2669224919961600000000$ | $-1383301903/2469035520000$ | $83510681/98075577600$ | $-$ |
| 2 | $-58982010301177991/333653114995200000000$ | $-583693003/1234517760000$ | $35237861/49037788800$ | $+$ |
| 3 | $-6029755383669539/42368649523200000000$ | $-11602729/30481920000$ | $700463/1210809600$ | $+$ |
| 4 | $-10463413123103/5931610933248000000$ | $-64717/13716864000$ | $3907/544864320$ | $+$ |
| 5 | $-10463413128251/5931610933248000000$ | $-64717/13716864000$ | $3907/544864320$ | $-$ |

Moving the derivative to input $j$ multiplies the row by $(-1)^j$. Every three rows give an invertible matrix. For example, the last three give determinant
$$
 -\frac{17}{184005781068070099353600000000000}.
$$
Consequently a rational linear combination of the input derivatives isolates each of $1,\zeta(3),\zeta(5)$. The signs follow from the [rational Euler bounds](../../../circuit-general/high-four/lifts/README.md#recovering-all-170-cancellations) with 160 terms.

One more derivative in direction five, summed over the four input positions, inserts the sum of the fifth components of the original spoke currents. By conservation this is one, the total fifth output momentum. Iteration preserves each displayed value as a rational combination at any larger prescribed jet length. In the other direction the [four-loop scalar theorem](../../../circuit-general/k5-boundary/four_dimensions.md#the-four-loop-cores-and-sharpness) and the current expansion below bound all rational matrix elements at this order.

## Why one ring gives the entire double cycle

More generally take $n\ge2$ input colours in one directed cycle and $3n+1$ output colours in a disjoint directed cycle for $Q_n$, with $N\ge4n+1$. A contribution must use all inputs. The connected interaction graph has one cycle by the [edge count](../ward.md#orientation-and-the-normal-word). Every component attached as a tree to that cycle reduces to a nested bracket. The remaining cycle contracts to a trace of adjoint actions applied to these brackets and to the other single letters on the cycle. Indeed in the flag order incoming, external branch, outgoing, contracting the first index of $\operatorname{tr}(X[Y,Z])$ by the inverse trace gives the matrix of $\operatorname{ad}_Y$. The central line contributes zero to the adjoint trace and a bracket, so restricting to traceless matrices gives the same calculation.

Expand each action into left multiplication minus right multiplication. Their trace on matrices gives a defining trace in forward order times a defining trace in reverse order, with one minus per right multiplication. A closed product on either directed support requires that full directed cycle. A product mixing the supports vanishes. Hence there must be exactly two nonempty traces, one of each sort. A branch bracket gives an indivisible block in one trace. Any attached tree would have a leaf with two free flags. These must be one input and one output. Two spokes to the same root violate simplicity and two outputs would leave valence one in the augmented graph. Thus every attached tree is excluded.

Number the remaining $4n+1$ ring vertices from zero. Each carries one external letter. Between consecutive spokes a path of length $l$ gives a cycle with $l+2$ edges, so $l\ge4$. Hence exactly one gap is five, all others four. Take spokes at $4j$ for $0\le j<n$. This graph satisfies sparsity. After removing hanging edges, a proper part of the rim consists of paths. A path joining $k\ge2$ retained spokes has at least $4(k-1)+k=5(k-1)+1$ edges with its spokes and contributes $k-1$ cycles. A full rim with $k\ge1$ spokes has $4n+1+k\ge5k+1$ edges. The rim alone also suffices. The unique long gap leaves rooted automorphism order two.

Fix forward rim orientation and orient every spoke toward the insertion. Take outputs in forward order starting at label $s$ and inputs at spoke $j$ in order $r-j$ modulo $n$. Reflection gives the other orientation, exchanging which trace uses right multiplication. The contributions agree by relabelling, cancelling the divisor two. Explicitly the vertex permutation $i\mapsto4n-4-i$ modulo $4n+1$ is even. All $4n+1$ rim orientations reverse, contributing a minus to the kernel. The reversed list of flags at each vertex interchanges incoming and outgoing, giving $4n+1$ signs each in the exterior and colour factors, while reversing the internal pairs gives one further minus. Equivalently the reflected signed kernel changes sign, the trace changes sign and the middle-slot reversal changes the output and input permutation together by the even vertex permutation. For $n=2$ a length-two input trace is invariant under reversing its order, but the output trace still distinguishes the two orientations.

### Orientation

Use as chords the first rim edge of each gap. In the [tail-positive convention](../../../../code/htk/CONVENTIONS.md) the signed grounded minor is $(-1)^n$. Indeed swap those rim edges with the appended spokes at the same tails. The first $4n+1$ edges now give a tree ordered by tail with determinant one, since its outgoing arrows all lead to the root.

At $r=s=0$, moving the rim pairs first has even parity. The closing tail crosses $4n+2$ remaining flags. Moving the inputs past the remaining outputs costs $3n(n+1)/2+n$ transpositions and ordering the reversed inputs with label zero first adds $(n-1)(n-2)/2$. Thus the slot sign is $(-1)^{n+1}$. The normal multiplier $(-1)^{5n+1}$ cancels it. The left derivatives on the input list contribute $(-1)^{\binom n2}$. The right trace gives $(-1)^n$ and passing from the cotree wedge to the coordinate-major voltage cofactor gives another $(-1)^n$. With the signed grounded minor and cyclic shifts, the complete sign multiplying that cofactor in the indicated chord basis is
$$
 (-1)^{n(n+1)/2+(n-1)r+ns}.
$$

### Original currents and jet assignment

For arbitrary output momenta, let $Y_j$ be the first current of gap $j$. Each rim segment then carries $Y_j$ plus all output momenta passed in its gap, starting with zero increment. The current $z_j$ entering the insertion is the last current of gap $j-1$ minus $Y_j$. The four-loop [implementation](wheel_word.py) uses these formulas. At general $n$ the cycle matrix $C$ has column $e_j$ for every rim edge of gap $j$ and $e_{j-1}-e_j$ for spoke $j$, with cyclic indices and $e_j$ the coordinate basis of the cycle space. Write $y^0$ for the edge currents obtained by setting all $Y_j=0$ in these affine formulas. For positive edge times $t$, put
$$
 M=C\operatorname{diag}(t)C^{\mathsf T},\qquad U=\det M,\qquad
 Y=-M^{-1} C\operatorname{diag}(t)y^0,\qquad y=y^0+C^{\mathsf T}Y.
$$
The coordinate-major cofactor density in this basis, with respect to the radial-first projective volume, is
$$
 \frac{1}{U^5\sum_e t_e}\,
 \det\begin{bmatrix}1\\ (C_{je}y_e^a)_{a,j}\end{bmatrix}_{e}.
$$
Sum it with the sign just found, for all $0\le s<3n+1$ and $0\le r<n$, multiplying by every prescribed component of $z_{r-j}$ for the jet word on input $j$. Currents in a product use the **same** times throughout. In particular the undifferentiated term vanishes for even $n$ by the input rotation.

At four loops there are 104 colour assignments before the reflection quotient. In the determinant, subtracting consecutive columns at a bivalent vertex of gap $j$ gives a column with entries the external momentum tensored with $e_j$, by conservation. For the displayed waves each gap must contain exactly one 1 and one 2. Repetition gives equal difference columns. The shifts permitting the first condition are $0,10$ and for the second $0,2,3,6,9,12$. Thus $s=0$ alone survives. All four choices of $r$ remain, giving the numerator multiplier $z_0^a-z_1^a+z_2^a-z_3^a$ in coordinate $a$. No sign from an independent choice of cycle basis is left over.

## Exact integration and general bounds for the operator and square

For a tight graph of loop number $l$ write the density as $P/U^{5+l}$, before marks. The [linear minor](../../../nonSP/verify/k4_periods/current_minor.py) gives $P$ homogeneous of degree $l^2-1$. Alternatively, for a purely finite reduction, express every current as a spanning-tree average over $U$ and omit the first column of the voltage cofactor instead of adjoining the row of ones. Its polynomial numerator before division by $t_0$ vanishes at $t_0=0$ by the radial relation, hence divides exactly. This second procedure works with the higher pole $5+5l$ and requires no cancellation of powers of $U$.

For any proper nonempty edge set of cycle rank $h$, uniformly shrinking that set gives $U$ of order $h$ by the tree formula. Currents stay bounded as averages of fixed tree flows. Omitting an edge outside the set in the cofactor proves that the polynomial numerator at pole $q$ has order at least $(q-5)h$ there. Since the other positive times and all ratios within the set can vary in open sets, every monomial has that bound separately. The subset edge count is at least $5h+1$. Thus the sum of its scalar powers, one plus the exponent on each edge, strictly exceeds $qh$. These strict inequalities imply absolute convergence by ordering all times and using nested ratios, with the minimum tree-complement degree simultaneously attained on every prefix by a greedy forest. Each extra current multiplies the numerator by a sum over tree complements and increases the pole by one, preserving the inequalities. Zero-loop factors are evaluations with one edge.

For the displayed moment the original pole is nine and the marked pole ten. For a monomial $\prod_e t_e^{b_e}$ in the marked numerator, combine each rim gap into a single edge of scalar power $\alpha=\sum_{e\text{ in gap}}(1+b_e)$. The accompanying simplex factor is $\prod_{e\text{ in gap}}b_e!/(\alpha-1)!$. The spoke powers are $1+b_e$. Apply the [integer wheel formula](../../../nonSP/verify/full_ward/README.md) at these eight powers, whose sum is forty. Its [exact implementation](../../../circuit-general/cores/wheel.py) uses residues on the integer lattice. This yields the five triples above.

For **arbitrary colours** with rational structure constants and rational inverse pairing the order-$n$ part of $Q_n$ has values in
$$
 \mathbb Q + \sum_{j=2}^{n-1}\mathbb Q\,\zeta(2j-1),\qquad n\ge2 .
$$
Indeed the interaction graph is unicyclic, now allowing attached trees. In each scalar integral peel the off-cycle trees, starting at the leaves. Each nontrivial branch must connect to the insertion or its stem would be a bridge. Every peeled branch therefore reduces to one effective spoke by series and parallel eliminations. A series pair of scalar powers $a,b$ becomes $a+b$ with factor $\mathrm B(a,b)$, where $\mathrm B(u,v)=(u-1)!(v-1)!/(u+v-1)!$ at positive integers. A parallel pair becomes $a+b-q$ with factor $\mathrm B(q-a,q-b)$ by using the parallel resistance and resistance fraction. Convergence ensures positive integer arguments and positive remaining powers at each proper reduction. A terminal parallel pair uses the same beta integral with the common scale removed. After combining spokes at common vertices and suppressing rim vertices without spokes, the result is series-parallel or a wheel with at most $n$ spokes. A single contact vertex would be a cut vertex and is excluded by tightness. The wheel formula gives the asserted bound.

For the **square** the order-$(n-1)$ part of $(Q^2)_n$ has values in
$$
 \mathbb Q + \sum_{j=2}^{n-2}\mathbb Q\,\zeta(2j-1),\qquad n\ge2 .
$$
Use the [joined-graph Stokes identity](../ward.md#faces-away-from-the-insertion) before specializing the number of spokes. At $n-1$ spokes the joined interactions have two cycles. The zero-loop collision cancels by Jacobi. A collision away from the insertion consuming one loop gives the six-slot tensor with a unicyclic interaction quotient of loop number $n-1$. The same reduction works at the higher-valence vertex, combining any number of incident branches into parallel connections to the root. A collision consuming two loops is itself series-parallel, since a simple minimum-degree-three terminal would require at least three loops. Its quotient has tree interactions. This second case is rational. Original currents entering a collapsed vertex only insert polynomials into the quotient integral, which the bound already includes.

In particular **every coefficient on rational data of $(Q^2)_4$ of operator order at least two** lies in $\mathbb Q+\mathbb Q\zeta(3)$. The only additional case is order two, with three interaction cycles. After the Jacobi cancellation the inside and outside loop numbers are $1+3,2+2,3+1$. Each two-loop or one-loop integral is rational and a three-loop terminal can only be series-parallel or the tetrahedral wheel, by the minimum-degree bound. No product of two nonrational factors is needed. This argument does not address the one-input coefficient of the square. Nor does it assert any linear independence of real periods.

## The square on one input

The [separate calculation](single/README.md) treats a family on a single
ghost at all jet lengths, with eleven output waves for every $N\ge7$.
It evaluates the sum by a signed reduction to 50 parents.
[Independent check](../../../../notes/reviews/2026-12-13-lower-single.md).

At [three inputs](three/README.md) the original operator attains
the entire four-loop rational and odd-zeta span at every total
jet order for ranks at least fifteen. A [direct calculation](../../../../notes/reviews/2026-12-13-three-ghost.md)
checks all eighteen contributions.
The [two-input calculation](two/README.md) with mixed traces
gives the same span for ranks at least thirteen.
The [independent sum](../../../../notes/reviews/2026-12-13-two-ghost.md)
uses 7,555 prism orbits.

The [period span by number of inputs](bare/README.md)
includes the mixed four-input trace at zero derivatives.
A [dual wheel computation](../../../../notes/reviews/2026-12-13-bare-ghost.md)
checks both leaf orders independently.

## Reproduction

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~

The [check](check.py) reconstructs all 4,526 rooted four-input classes from the [census](../../../circuit-general/high-four/census/README.md). Only graph 8656 has all seventeen interactions on the cycle. It checks all indicated left-derivative signs through $n=12$ and compares 78 full Jacobians from the grounded equations with the cyclic selection rule and oriented numerator. The 196 bare monomials are multiplied by routed spoke numerators on the original 21 edges. The [receipt](check.json) lists counts before reduction, after gap integration and after grouping by wheel histogram, as well as all ten minors. For arbitrary finite jet words in the disjoint directed family use `wheel_word.coefficient` with zero-based component lists. Dense momenta and longer words can give large polynomials.
