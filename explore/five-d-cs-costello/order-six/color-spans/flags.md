# Exact source relations from nested cuts

The [first replay](README.md) leaves a difference of 44 between the number of nonzero requests and the certified sum of graphwise dimensions. Here all 44 relations are proved pointwise. The sum of dimensions over the 4,135 targets is **37,765**. For the four color coefficients together, **37,762** of the original placements suffice. This is the minimum under rational changes of weights on the already selected representatives, separately on each target, using pointwise equality. Changes of integration variables and identities between integrated periods are outside this minimum.

| Target indices | Number | Placements each | Dimension each | Needed for the four coefficients |
|---|---:|---:|---:|---:|
| 70, 105, 145, 201, 211, 215, 302, 344, 350, 352, 392 | 11 | 8 | 5 | 5 |
| 270, 272, 278, 825, 853, 2463, 4212 | 7 | 8 | 7 | 7 |
| 418 | 1 | 2 | 1 | 1 |
| 419, 4095, 4319 | 3 | 4 | 3 | 2 |
| All other targets combined | 4,113 | 37,651 total | 37,651 total | 37,651 total |

## A block bound for a flag of cuts

Use the cycle matrix $C$, metric $M$, and currents of [the original calculation](README.md). Write $H$ for the twelve one-forms $C\operatorname{diag}(y^a)\,dt$ and $K$ for their common kernel. We will restrict the antisymmetric matrix of two-forms
$$
  \Omega=dM\,M^{-1}\wedge dM
$$
to $K$. The following tests use either two collinear marked sources, generically nonzero in sum, or one zero source. For each test the replay checks that $H$ has full row rank and that the cut currents specified below span two dimensions. Checking at one exact point modulo a prime suffices here. It proves that the indicated minors are nonzero rational functions on the corresponding irreducible source locus. We can work on the dense open set where the tests hold, then extend polynomial identities.

Take a strictly increasing sequence of connected induced vertex sets, ending with the entire graph. Each proper set $S$ has connected complement and satisfies one of the following conditions.

* It contains two marked sources that are collinear, allowing one to be zero, and has two boundary edges.
* It contains just the zero marked source and has three boundary edges.

The internal cycle spaces have strictly increasing positive dimensions $h_S$. Each proper set has $3h_S+1$ internal edges by summing the degrees. This count holds also for the entire graph, with 19 edges and six cycles. Let $H_S$ denote the restriction of the holomorphic equations to cycles internal to $S$. These $2h_S$ rows are independent since they belong to a basis of rows of $H$ and have support only on the internal edges. The internal variations satisfying them have dimension $h_S+1$.

Use the resistance inner product on cycles at the fixed point. For each $S$ the orthogonal complement of its internal cycles consists of cycles whose restrictions to $S$ are harmonic flows for their boundary currents. In fact internal cycles give exactly the ambiguity for fixed boundary values. Orient all three boundary edges inward in the three-edge case. Their currents sum to zero. In the two-edge case orient them around a crossing loop. The outside cycle flows on these edges are equal. As in the first proof, take orthogonal frames only at the point. All differentials act on the edge lengths in a fixed frame.

Two facts are needed for each proper $S$.

1. For a variation satisfying $H_S=0$, the entries of $dM$ between internal cycles and their orthogonal complement vanish.
2. Every such internal variation can be extended by varying only the boundary resistances, giving a tangent in $K$ with $dM$ supported on the internal cycle block of $S$.

For two edges take a nonzero linear functional annihilating the two internal sources. On the two boundary edges its current has a common value, necessarily nonzero by the two-dimensional cut-current test. On internal edges the resulting flow is that same scalar times the harmonic unit crossing flow. The internal holomorphic equations therefore give the first fact. Every outside cycle restricts inside to a multiple of this unit crossing flow. The remaining holomorphic conditions thus reduce to two equations on the two boundary variations, with invertible cut-current matrix. After solving them the transverse equation says exactly that the variation of the unit crossing norm, including both boundary edges, vanishes. This gives the second fact.

For three edges fix an orthogonal lift of each of the two independent boundary flows. Both source currents inside $S$ are combinations of these flows with invertible coefficient matrix, since the single internal source is zero. This proves the first fact. In boundary coordinates with rows $(1,0),(0,1),(-1,-1)$, the three outer products of the rows span the symmetric two-by-two matrices. The three boundary variations can therefore cancel the entire change of metric on the harmonic boundary flows. This simultaneously kills the remaining holomorphic equations, since the internal and boundary source currents lie in the same two-dimensional space. This proves the second fact.

Choose one orthogonal cycle frame adapted to all levels. By the first fact $dM$ on $K$ is block diagonal, one block for each successive orthogonal difference of cycle spaces. For consecutive levels $S\subset T$, let the new block have size $b=h_T-h_S$. The image of $dM$ on that block has dimension at most $b$. Indeed it depends only on variations internal to $T$ satisfying $H_T=0$, a space of dimension $h_T+1$. By the second fact, all $h_S+1$ independent internal variations of $S$ extend to variations with zero image on the new block. Restricting these extensions to $T$ preserves independence and the equations. This argument also applies if a boundary edge of $S$ leaves $T$, since no internal cycle of $T$ uses that edge.

For the first block of size $b$, the immediate bound on image dimension is $b+1$. Subtract one if a nonzero vertical variation is available within the first level. For a zero source the two adjacent resistances can be varied oppositely, since the current continues unchanged. For two adjacent collinear sources, orient the three consecutive edges along their path. Keep the sum of the resistances fixed and cancel the variation of the current-weighted voltage. This imposes at most two independent equations on three variations because the two current jumps are collinear. In both cases the variation kills $H$ and $dM$. The verifier checks that all required edges are internal.

In each block let $s$ be this upper bound on image dimension. The image includes the block metric itself by radial variation. Each entry of the block of $\Omega$ kills that radial direction, so it uses at most $s-1$ independent directions. A product of Pfaffian entries in this block with disjoint matrix indices therefore uses at most
$$
  \min\!\left(\left\lfloor b/2\right\rfloor,
               \left\lfloor(s-1)/2\right\rfloor\right)
$$
two-forms before vanishing. Sum these integers over the blocks and call the result $r$. At the special source, any product of more than $r$ Pfaffian entries with pairwise disjoint indices vanishes on $K$.

The original density now vanishes to order at least $3-r$ on that source locus. To see this, expand the exterior product of the twelve holomorphic forms in the momentum perturbation, keeping $\Omega$ fixed. A term with $k$ replaced rows leaves $12-k$ independent original rows. Their common kernel is $K$ with $k$ extra directions. In the Pfaffian product of three two-forms, at least $3-k$ factors evaluate wholly on $K$. Equivalently, expand each two-form into its restriction to $K$ and terms using at least one of the $k$ extra covectors. Whenever $3-k>r$ all terms vanish. This argument works for arbitrary perturbations, including both components of a zero source.

## From orders to exact linear relations

For each graph order the slots $i,j,k,l$ with the two marks of the first double-marked chain first. A bracket denotes the determinant of two momentum columns. Set
$$
 x=[p_i,p_j],\qquad y=[p_i,p_k],\qquad z=[p_j,p_k],
 \qquad [p_k,p_l]=y+z.
$$
The six-loop scalar density at any resistance point is a homogeneous polynomial of degree six in $x,y,z$ after removing the common source-independent factors. Indeed a source frame change multiplies the holomorphic wedge by the sixth power of its determinant. On $x\ne0$ use $p_i,p_j$ as a basis, so $p_k$ has coordinates $(-z/x,y/x)$. The only possible denominator is a power of $x$. Using either of the other two pairs instead gives denominators only in $y$ or $z$. The three brackets vary independently, so these denominators cancel.

Apply the block bound to the two pair-collinearity loci and then to the four zero-source loci, in the indicated slot order. The orders certified in the same group order as the table above are

| Targets | $x=0$ | $y+z=0$ | $p_i=0$ | $p_j=0$ | $p_k=0$ | $p_l=0$ |
|---|---:|---:|---:|---:|---:|---:|
| First eleven | 2 | 2 | 2 | 2 | 2 | 2 |
| Next seven | 1 | 1 | 1 | 1 | 3 | 3 |
| 418 | 3 | 3 | 3 | 3 | 3 | 3 |
| 419, 4095, 4319 | 2 | 2 | 2 | 2 | 3 | 3 |

For example on graph 418 at $x=0$ the internal cycle dimensions are $1,3,5,6$. Every block has size at most two and the first level has a vertical variation. Thus $r=0$. At $y+z=0$ the dimensions are $2,4,5,6$, again with a vertical variation. Consequently the entire polynomial is a scalar function of the resistances times $x^3(y+z)^3$. The [independent two-chain argument](double.md) also proves the first eleven pairs of double divisors.

For orders $e,f$ on the first two loci, write the polynomial as $x^e(y+z)^f$ times a linear combination of $x^a y^b z^c$ with $a+b+c=6-e-f$. At the first three zero-source loci the pairs of vanishing coordinates are $(x,y),(x,z),(y,z)$, respectively. The verifier enforces the corresponding orders by discarding monomials with insufficient sums of exponents, including the applicable prefactor. At $p_l=0$ use $y=-x+u,z=x+v$ and set all residual coefficients of $u^d v^t$ with $d+t$ below the required order minus $f$ to zero. These coordinate tests are valid at generic points where two remaining sources form a basis.

Evaluate the allowed polynomial space on the surviving detector placements. Rational row reduction gives the dimensions in the table as upper bounds, equal to the independently certified lower bounds in [counts.json](counts.json). Thus the row spaces are exact. In [flags.json](flags.json), column $j$ of each echelon matrix expresses placement $j$ as a linear combination of the listed pivot placements in their given order. The verification includes all $44\cdot12=528$ resulting relation tests at the finite-field points.

Finally, for each of the 22 targets take the allowed evaluation matrix and multiply it by the four-column rational weight matrix. Enumerate independent column subsets of the evaluation matrix by increasing size until their span contains all four products. This gives the minimal support on the original placements since any dependent support can be reduced. On the other 4,113 targets the original columns are already independent and every weight row is nonzero. The resulting stream has **96,573** nonzero rational coefficients. These pointwise identities pass through integration by linearity. No period evaluation is inferred.

## Replay

Run from this directory after the [cut replay](README.md).

```sh
python -B flags.py /tmp/htf-cut.jsonl --emit /tmp/htf-sparse.jsonl
```

[flags.py](flags.py) verifies the stream hash, constructs the cut flags from the original edges, checks the rank witnesses, solves the polynomial constraints, compares [flags.json](flags.json) and optionally emits the sparse weighted requests. Each output line retains the original target index, slot order and powers of the color rank.
