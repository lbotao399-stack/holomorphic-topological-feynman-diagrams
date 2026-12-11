# Independent review: both original subdivided K3,4 segment currents

The reviewed calculation is
[`first-current/`](../../explore/circuit-general/subdivided-bipartite/first-current/).
It integrates the two original insertions on 07 and 73 for every balanced
source of the thirteen-edge graph. The whole thirteen-edge first-current
tensor is a separate calculation. This review awards no score by itself.

## Original density and source dependence

The inserted core current restores precisely the missing holomorphic leg
03 in the original virtual-column density. The real leg remains absent.
Consequently the same 108 signed complementary-tree pairs occur. Their
15 by 30 coefficient matrix is factored exactly at rank six: the product
is checked against the complete matrix, so no summand is discarded.

The restored density is symmetric in the first two free terminal sources
and alternating in the three unmarked satellite sources. Enumerating
degree-six exponents with these symmetries gives exactly seventeen
representatives. Every representative, including a possible zero, is
integrated. The full permutation sums recover all source coefficients.

The split-edge formulas keep the original internal source. The currents
are the core current minus `(1-x) lambda_7` on 07 and the core current
plus `x lambda_7` on 73. The core source at vertex 3 becomes
`lambda_3 + x lambda_7`. Integrating each power of the split fraction
gives the displayed binomial coefficients divided by `k+1`.
The additional first-segment subtraction has the independent integral
`1/((k+1)(k+2))`. Thus the difference of the integrated insertions is
exactly `lambda_7` times the complete original bare kernel.

At each of two rational resistance vectors, a grounded inverse of the
original graph checks all seventeen restored-density coefficients.
The thirteen-edge original Jacobian checks the full density sign and
the segment-current formula. All 182 original source-response entries
are retained. In particular, the split source is not set to zero.

## Complete exact replay

The main session independently ran the default replay to completion.
It regenerated both archived source polynomials and every coefficient
record byte-for-byte. Each original segment has 246 degree-seven
monomials in each of the two channels, pi cubed and pi to the fifth.
The seventeen coefficients agree between the ordinary and raised
terminal-dimension integrations, with respectively 49,084 and 68,869
exact side moments. The review receipt hashes the source, archives and
fresh replay log. A second fresh replay expands all 108 tree pairs
literally for four coefficient rows and uses the inherited Fraction-based
derivative and moment sums; all four reproduce both archived channels.
An independent symbolic expansion also checks all seventeen symmetric
rows displayed in the README against the complete core polynomial.

The raised route multiplies by the exact terminal determinant divided
by itself and changes the side derivatives and dimension together.
The original Gaussian normalization is consequently unchanged.
Positive conductances bound a current by the finite spanning-tree
current average, preserving the bare integral's absolute convergence.
The subsequent finite terminal sums use the common cutoff and
finite-part cancellations proved for the original bare integral.

For the balanced source `(-4,1,0,2,-1,0,1,1)`, the complete results are

\[
\begin{aligned}
K_{07}&=\frac{1114142881}{170270100}\pi^3
       -\frac{73690897}{111196800}\pi^5,\\
K_{73}&=\frac{646114016}{127702575}\pi^3
       -\frac{399096487}{778377600}\pi^5.
\end{aligned}
\]

These values are evaluations of the complete archived polynomials.
They are not used to infer their coefficients. The other eleven
first-current insertions, other primitive six-loop cores, and the
five-dimensional sixth-order anomaly coefficient are not certified
by this two-segment calculation.
