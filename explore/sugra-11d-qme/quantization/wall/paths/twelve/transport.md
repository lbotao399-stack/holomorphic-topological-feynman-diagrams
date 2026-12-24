# Vector transport at determinant twelve

Let $E$ be the five-dimensional space of first derivatives. Eliminate translations on the first coefficient $H^Q(G)$ of the [two-copy comparison](README.md#the-54-transport-tests) and [filter by generator degree](../eleven/#passing-from-point-rows-to-transport-coefficients). A generator of type $w$ leaves a point calculation with coefficient $S_w E$ and the currents. Only the linear vector fields act on the generator. The currents still transform by their full Lie derivatives. For a passive coefficient of total type $v$ the required signed vector weight is
$$
                 \lambda=(12-v_5,12-v_4,12-v_3,12-v_2,12-v_1).
$$
One may filter the currents by derivative degree as well to obtain necessary conditions from passive cohomology.

## One further row of the marked-vector calculation

Use the [Euler insertion](../spin-ten/upper/#marking-a-vector) for the strict vector algebra $\mathfrak n$ of Taylor orders at least two. In vector degree $j$ write $K_j^*=H^j(\mathfrak n)_j$ for the row of excess $j$, and $L_m$ for divergence-free fields of order $m$. For excess greater than $j$, the marked quadratic test on an order-$m$ argument has terms
$$
 K_{j-2}^*\otimes L_{m+1}^*
       \longrightarrow K_{j-1}^*\otimes L_m^*
       \longrightarrow K_j^*\otimes L_{m-1}^*,\qquad m\ge3.
$$
For an unmarked type $\nu$ one needs $\nu_i\ge\lambda_{i+1}$, $\nu_1\le\lambda_1+1$ and $m\le\lambda_1+1-\nu_5$. The cochain multiplicity comes from a one-box removal followed by a horizontal strip of length $m$, subtracting the trace strip of length $m-1$.

The [reconstruction](build.py) uses the same rational products and reduction modulo $1009$. The [enumeration](transport.py) adds the single width $\lambda_1=19-j$ to each earlier test in degrees two through five. At each step the unmarked cohomology is confined to the quadratic row by the preceding degree. The [recorded ranks](ranks.log) count one highest multiplicity space per weight.

| $j$ | $\lambda_1$ | Weights | Incoming | Middle | Outgoing | Remaining |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 17 | 11 | 1 | 13 | 12 | 0 |
| 3 | 16 | 51 | 12 | 126 | 114 | 0 |
| 4 | 15 | 157 | 114 | 1038 | 924 | 0 |
| 5 | 14 | 341 | 924 | 6766 | 5840 | 2 |

Keep $(14,-1,-1,-1,-2)$ and $(14,1,-1,-1,-1)$ as possible degree-five types in addition to the [earlier bounds](../spin-ten/upper/#six-vectors) and [lower widths](../four-spin/fifth.md). In particular every degree-five type of width at most fourteen has third entry at most three. At excess above five the second entry is at most two and the fourth entry at most one.

## Six through eight vectors

The strict degree-six group vanishes in each of the following ranges. The numbers refer to the same marked test at excess above six.

| First row at most | Further condition | Weights | Middle | Outgoing |
|---:|---|---:|---:|---:|
| 12 | $\lambda_5\ge2$ | 0 | 0 | 0 |
| 12 | $\lambda_4\ge3$ | 85 | 152 | 152 |
| 13 | $\lambda_3\ge5$ | 45 | 45 | 45 |

Indeed all three conditions exclude the higher unmarked rows by interlacing. At excess six the [quadratic products](build.py) give no $K_6^*$ with these weights. For example, in the first range only $(2,2,2,2,-3)$ in $K_5^*$ has fourth entry at least two. A one-box removal preserving that fourth entry must use the last row. Every retained horizontal strip occurs also in the trace, so no multiplicity remains.

Marking once more gives vanishing at seven for $\lambda_1\le11$, $\lambda_5\ge3$ by the second range. For $\lambda_1\le12$, $\lambda_5\ge4$, mark twice and use the third-entry bound in degree five. For $\lambda_1\le12$, $\lambda_4\ge5$, use the third range above. Thus at eight one has vanishing for $\lambda_1\le11$, $\lambda_5\ge5$. We use only $\lambda_5\ge5$ at width eleven and the [previous four-row bound](../spin-ten/upper/#seven-vectors) at width ten.

For each $Q\le25$ take the [translated generator bound](../eleven-scalar/hooks.md#highest-coefficients-with-a-spectator). Before the marks use the paired skew lengths and spatial shuffle of that calculation, then add one vertical strip per exterior mark, retaining the order and symmetry of the odd-odd singletons by a single strip. The omission budget is at most $Q-19\le6$, so the first of the five selected positions, numbered from zero, is at most one. Hence the largest paired length is bounded by the chosen width. Discard types of size less than $Q$, since every gauge jet has positive order. Use also the generator bounds at [nineteen](../nineteen.md), [twenty](../eleven-cycle/#the-translation-generators-of-gauge-degree-twenty) and [twenty-one](../eleven-six/#gauge-degree-twenty-one-without-a-current).

Every current of exterior degree $k=2,4$ adds a column of size $k-1$ and a nonempty horizontal strip by the potential presentation. The width of any coefficient is at most $12+h$, since the vector polarizations contribute at most $h$ boxes on the target side. At $h\ge6$ the [enumeration](transport.py) keeps the following upper bounds on generator types before adding the currents.

| $h$ | $Q$ | Currents | Generator types |
|---:|---:|---|---:|
| 8 | 21 | None | 121 |
| 8 | 19 | 2 | 5 |
| 7 | 22 | None | 460 |
| 7 | 20 | 2 | 11 |
| 6 | 23 | None | 1274 |
| 6 | 21 | 2 | 121 |
| 6 | 19 | 2, 2 | 5 |
| 6 | 19 | 4 | 5 |

Each strict weight needs $|\lambda|\ge h$ and negative entries of total absolute size at most $h$. Every remaining type is excluded by the new ranges or the [previous ones](../spin-ten/upper/#six-vectors). At six the older condition $\lambda_2\ge5$ is used only when the positive entries sum to at least thirteen, excluding the quadratic row. At eight without a current $\lambda_5\ge5$ follows from generator width at most seven. With one current the first entry is at most nine and the fourth at least six. For the absolute calculation also test the smaller strict degrees obtained by subtracting $3,5,7,8$ from $h$, using the exterior linear-field cohomology in degrees $3,5,7,9$. None of the accompanying weights occur. This proves vanishing also on subquotients of the linear coefficients.

## Up to five vectors

For a strict degree at most five use the quadratic products, the two lists of higher rows and degree one given by the dual quadratics. Include scalar linear cohomology as above. From each complementary type remove the current strips. Intersect with the preliminary generator bound where $Q\le25$.

* With only copies of one two-form and no vectors, a point invariant is determined by constant jets. Indeed on the rank-four open [straighten the form](../../projection.md#six-current-pairs-and-four-distinguished-scalar-arguments), composing with the inverse linear part to keep the marked tensor fixed. This leaves precisely the necessary paired-row test on the symmetric powers of $\Lambda^2 E$. Density gives the result on polynomial coefficients. For a single four-form, use the volume to identify it with a divergence-free vector and straighten that vector where nonzero, again keeping the volume and composing with the inverse linear part.
* At one and two vectors the remaining cases with at least two copies of the two-form and no other current have generator width below twelve. Decompose a tensor of that type inside the exterior product of its columns. The [rank-four contraction](../marked-scaling.md#point-assertion) gives zero since for $a$ vertical ghosts and $b$ vertical indices the base weight $120+10a-10b$ is positive. There are at most eleven columns. The complement has codimension three.
* For one two-form at $h=1,2,3$, retain the action of a quadratic on this label, using the [single-label differential](../../../odd/sextic/#the-quadratic-action) on $K_j^*\otimes T_m$ at the weight complementary to the generator. Here $T_m$ is a closed two-form with $m-1$ extra derivatives. At three vectors a scalar contribution times linear cohomology is already absent. The ranks are below. Test the surviving generator types by the same rectangular calculation as for terms without a current.

| $h$ | Incoming | Middle | Outgoing | Remaining types |
|---:|---:|---:|---:|---:|
| 1 | 11 | 136 | 122 | 3 |
| 2 | 65 | 443 | 376 | 2 |
| 3 | 0 | 61 | 60 | 1 |

All other current cases are tested by the preliminary bound followed, if necessary, by the rectangular calculation. In particular at one vector and one four-form the ten surviving candidates have $Q=24$. The [next calculation](rectangular.md) takes the union of generator types for each $Q$.
