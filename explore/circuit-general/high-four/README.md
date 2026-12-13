# Four loops in complex dimensions four and five

**Theorem.** For a pure holomorphic admissible graph at four loops in either dimension, a prescribed set of vertices is the support of balanced rational sources with **nonzero integrated bare kernel if and only if it contains every bivalent vertex**. Here support is exact, so every listed source must be nonzero. The same assignment works for the following stronger statement. Choose any supported vertex and any ordered list of holomorphic components of any length. For some ordered choice of incident edges the corresponding product of original current components integrates nontrivially against the kernel. Edges can repeat.

| Up to isomorphism | Fourfold | Fivefold |
|---|---:|---:|
| Graphs with an exact nonzero bare value | 1,798 | 10,605 |
| Allowed source supports | 66,375 | 451,124 |
| Distinguished cubic insertions | 8,753 | 85,138 |
| Positive bare witnesses in canonical orientation | 924 | 5,330 |
| Negative bare witnesses in canonical orientation | 874 | 5,275 |

The [census and rooted conventions](census/README.md) count the 17 skeletons, all their admissible decorations and their automorphisms. The [period calculation](lifts/README.md) evaluates one nonzero rational-source example on **every graph**. The values are linear combinations over the rationals of $1,\zeta(3),\zeta(5)$, where $\zeta$ is the Riemann zeta function. [Independent intervals](../../../notes/reviews/2026-12-13-lifts.md) separate **11,797 distinct absolute values**. No linear independence of these constants is assumed.

## Proof

Omitting a bivalent source forces the two incident currents to agree up to orientation. The currents then depend on the two positive resistances only through their sum. The top Jacobian vanishes even after multiplication by any polynomial in the currents.

Conversely, start from the nonzero integral at the minimum support. The first list has 170 cancellations, all resolved by [additional source choices](lifts/supplement.jsonl). To add any subset of the branch vertices, give each $x$ in the first component and zero in the others. Subtract their sum at the last bivalent vertex. The integral is a polynomial in $x$ of degree at most four, since only four cycle rows change. At $x=0$ its absolute value exceeds $10^{-17}$.

For completeness, at $x=0,1,2,3,4$ the absolute value of any one current is bounded by the sum of the absolute values of the inputs in its component, by the spanning-tree formula. This is at most 128 for the listed sources including the perturbation. On the positive projective simplex the density is the signed Jacobian of the currents on four independent chords. At any regular point those currents and incidence determine all the edge currents. Their voltage equations have a one-dimensional nullspace and thus determine the positive resistance ray uniquely. Change of variables on the regular locus bounds the absolute integral by $256^{4D}$ in dimension $D$. The critical locus contributes zero. The sum of the absolute coefficient norms of the five Lagrange basis polynomials at the indicated nodes is $31$. Hence
$$
 |K(2^{-256})-K(0)|\le 31\cdot256^{20}2^{-256}<10^{-17}.
$$
Here $K(x)$ is the bare integral. This gives a single rational choice on every support.

Apply the matrix with entries $j^{a-1}$, rows $j=2,\ldots,D+1$, columns $a=1,\ldots,D$. Its determinant is nonzero by the Vandermonde formula. The bare integral acquires its fourth power. The [support replay](../../../notes/reviews/2026-12-13-all-supports.md) checks that each original supported row now has only nonzero integer components before perturbation. The compensation changes each by at most $6\cdot 2^{-256}$, while the additional rows have every component equal to $2^{-256}$.

At any supported vertex $v$, the signed sum of incident currents in any component equals the nonzero source in that component. Multiplying these identities in the prescribed order and integrating gives the corresponding product of source components times the nonzero bare value. At least one ordered choice of edges has nonzero integral. This works simultaneously for all lengths. It also proves generic nonvanishing for each fixed word length and component list with the edges allowed to vary, by polynomiality.

This is a result for individual oriented kernels. The root in the cubic convention can carry the incoming momentum and every other bivalent vertex has an output. Cancellations after summing colors, superfield factors or assignments require their separate physical calculation. In particular the [63 cubic superfield trees](../../taxonomy/8d-order-four/REPORT.md) already have a stronger theory-specific evaluation. Graphs with defects require different hypotheses.

[Independent count](../../../notes/reviews/2026-12-13-high-four.md) · [Cofactors and current transport](../../../notes/reviews/2026-12-13-lifts.md) · [Direct target checks](../../../notes/reviews/2026-12-13-four-periods.md) · [Primitive inequalities and periods](../../../notes/reviews/2026-12-13-primitive.md)
