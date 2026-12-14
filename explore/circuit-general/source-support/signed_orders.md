# Euler sums for five more six-loop cores

Use the original edge orders in the [six-loop list](../../../notes/reviews/2026-12-13-source-support-weight.json).
The five graphs below are nonplanar. For every strictly convergent
positive integer scalar at integer level, the period belongs to the
rational span of alternating Euler sums through the indicated weight.
Here these sums include ordinary multiple zeta values and the rational
constant. Equivalently use iterated integrals between zero and one
with letters $0,1,-1$, regularizing endpoints by shuffles. Weight
counts letters, adding weights across products. The same bounds
hold with arbitrary finite products of original edge currents and
balanced rational sources under the [termwise convergence and series
and parallel hypotheses](orders.md).

| Case | Edges | Spanning trees | Scales with both signs | Scales with $-2,-1$ | Weight at most |
|---:|---:|---:|---:|---:|---:|
| 4 | 11 | 225 | 2 | 0 | 7 |
| 14 | 12 | 385 | 2 | 0 | 9 |
| 15 | 12 | 400 | 3 | 0 | 9 |
| 32 | 13 | 671 | 4 | 1 | 9 |
| 42 | 13 | 605 | 3 | 1 | 9 |

These graphs all lie outside the 53 covered by the [two earlier
tests](orders.md). Including these five gives 58 of 76 by those
tests and this one together. This count does not incorporate separate
methods for individual cores. No necessity of alternating sums is
asserted.

## A sufficient condition on common scales

Start with a single compatibility reduction in a fixed order as
in the [ordered proof](orders.md#one-ordered-reduction-per-graph).
Use the last edge as unit scale. At each integration take **all**
nonzero finite roots and group their leading coefficients by the
full difference of leading exponent vectors in the remaining
variables. The limits are nested in the integration order.

For these examples every group is contained in one of
$$
            \{-1,1\},\quad\{-2,-1\},\quad\{1,2\}.
$$
The [exact calculations](signed_orders.json) record the valuation,
coefficient and multiplicity at every step, using the full
compatibility graph for that order. No pair is discarded in the
coefficient test on grounds of incompatibility.

To prove sufficiency use the [contour rotation and shuffle
factorization](orders.md#the-endpoint-alphabet-separates-by-scale)
following [Panzer, Sections 3.3 and 3.6](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf).
There is no change to the rotation estimate. The absolute factor
two does not change an argument. In each surviving word the nonzero
letters have equal valuation and hence a common rotation. Divide
out that phase, reversing the sign also in the negative same-sign
case. This changes the two endpoint tangent logarithms by rational
multiples of $i\pi$. The resulting punctures are contained either
in $0,1,-1,\infty$ or in $0,1,2,\infty$. In the second case
translate by $-1$. The initial tangent then lies at $-1$, the final
one at infinity, and the translation has derivative one in local
coordinates at both ends.

Split the resulting path using real intervals and tangent detours
at punctures. Such intervals together with small loops generate
the paths up to homotopy, by cutting along the punctured real
circle and contracting in each hemisphere. Reflect negative
intervals and invert intervals beyond one, which preserves the
alphabet and gives integrals from zero to one. Tangential terms
contribute powers of $i\pi$ of the same weight. Shuffle
regularization, path reversal and composition preserve total
weight. The original integrals are real, so taking real parts
and using $\pi^2=6\zeta(2)$ proves the assertion on constants.

Every order begins with a trivalent star. The [two-sided degree
argument](orders.md#a-residue-improvement-on-either-side-of-the-middle-degree)
only uses rational coefficients of the logarithms, independently
of the endpoint alphabet. After the three star integrations at
most one logarithm remains. This bounds weight by the number of
edges minus three. The top residues vanish for 4 after exterior
inversion and for 32 and 42 directly, saving one more in each.

The [independent reduction](../../../notes/reviews/2026-12-13-signed-orders.md)
uses integral cycle minors, a second implementation of the
compatibility graph and base-eight valuations.

~~~sh
python3 -B signed_orders.py | cmp - signed_orders.json
~~~
