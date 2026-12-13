# Independent test for the historical twistor values

The [verifier](verify_20261213_historical.py) constructs its inputs from
the original graph enumeration, historical source seed and individual
value archives. It computes the signs, both orders and ranks before
reading the combined table or separation certificate. The final
[receipt](2026-12-13-historical.json) requires 555 distinct original
indices. A partial run cannot create that receipt. This review concerns
the original balanced injections only.

## Physical graphs, zeros and period support

The independent vertex search from the [route review](2026-12-13-routes.md)
determines the minimum number of sourced star eliminations. The ordinary
treewidth test suppresses degree-two vertices, filling in their neighbor
edge, and removes leaves. These moves preserve the property of having
treewidth at most two by the minor bound and the reverse construction
with a bag of size at most three. If the procedure gets stuck, the
remaining graph has minimum degree at least three. The successful
degree-three elimination search gives the matching upper bound.
Every graph starts with a cycle.

The verifier checks all 16 original currents against all twelve
divergence equations in each of three coordinates for the 113 rational
archives. It also checks the full sources, payload hashes, coefficient
counts, heights and strict modulus products of the packed arrays. This is
a consistency check of the deposited integrations. It does not repeat
the finite-field reconstruction of every array.

For the density test differentiate the original grounded incidence
solution at positive integer resistances. Full rank fifteen is an exact
nonzero-density witness. The integrals are separately tested by the
interval calculation below. For the remaining graphs, let $C$ be a
five-column basis of divergence-free flows from the integer incidence
nullspace and $y$ any particular flow with the required sources.

* On twenty graphs the equations $C^{\mathsf T}\operatorname{diag}(v)C=0$
  and $C^{\mathsf T}\operatorname{diag}(v)y=0$ admit a nonzero
  resistance shift $v$. All affine conserved flows satisfy the
  corresponding homogeneous voltage variation. The shift is independent
  of radial scaling by positive definiteness of the cycle Gram matrix.
* On 43 and 66 the test finds parallel paths with collinear nontrivial
  bivalent sources. Equal voltage drops force the determinant of the
  two first currents and a nonzero source to vanish. The two edge rows
  of $C$ have rank two, so the determinant is a nonzero polynomial on
  unrestricted conserved flows. Thus the physical current map cannot be
  locally open.

Both cases kill the original density. These tests regenerate the zero set
without using the historical density certificates.

## Independent ordering

For $s=3,5,7$ the verifier bounds $\zeta(s)$ by rational Euler–Maclaurin
summation starting at $N=48$. For Bernoulli numbers $B_j$ put

$$
c_k=\frac{\binom{s+k-2}{k-1}}{kN^{s+k-1}}.
$$

The center of the enclosure is

$$
\sum_{n=1}^{N-1} n^{-s}+\frac{N^{1-s}}{s-1}
+\frac{1}{2N^s}+\sum_{j=1}^{22} B_{2j}c_{2j}.
$$

The absolute remainder is bounded by
$c_{44}\sum_{j=0}^{44}\binom{44}{j}|B_j|$.
Indeed the sum bounds the periodic Bernoulli polynomial on the unit
interval, and the integral of the absolute 44th derivative of $x^{-s}$
from $N$ to infinity divided by $44!$ is $c_{44}$.

For a second calculation use 176 terms of the Euler transform of the
alternating series. The $k$th forward difference with positive sign
is the integral of $(1-u)^k(-\log u)^{s-1}/(s-1)!$ on $[0,1]$,
hence between zero and one. Summing the geometric weights gives a tail
at most $2^{-176}/(1-2^{1-s})$ for $\zeta(s)$. Both enclosures must
give the same signed and absolute orders. Every nonzero Euler–Maclaurin
interval must lie in its published rational interval. Strict separation
of adjacent intervals proves all pairwise comparisons.

## Criterion for every subset of the historical coefficient rows

Write each nonzero rational coefficient vector in the order
$1,\zeta(3),\zeta(5),\zeta(7)$. Put $d$ equal to one plus the graph's
minimum sourced-star count. The verifier checks that precisely the
first $d$ entries are nonzero. This support pattern concerns the
specified original sources. It need not persist after a source changes.

**Criterion.** Sort any selected nonzero rows by these integers
$d_1\le\cdots\le d_m$. They are independent over the rationals exactly
when $d_j\ge j$ for every $1\le j\le m$. In particular, any four
rows meeting this condition recover all four period generators by
rational combinations of the original values. No inference of arithmetic
independence of real zeta values is involved.

**Proof and finite verification.** Necessity follows from the first
$j$ rows having at most $d_j$ columns. For sufficiency it is enough to
test square selections with maximum $d=m$ because a smaller admissible
selection can be extended by unused rows of maximum $d$.
Only one rational-only row is needed for the independence tests since
any two are proportional and cannot both occur in an admissible set.

If exactly one selected row has $d=m$, expand on its nonzero last entry
and use induction. Otherwise fix any two such rows. In dimension two
the code tests their determinant. In dimension three it tests the
determinant with every other available row. In dimension four order
the coordinates $x,y,z,t$ so that the two fixed rows have a nonzero
minor $\Delta$ in columns $x,y$. For another row $v$, let $X_v,Y_v$
be the three-row minors, with $v$ last, in columns $x,y,z$ and $x,y,t$
respectively. For two remaining rows $v,w$, elimination gives

$$
\Delta\det\begin{pmatrix}
\text{first row}\\ \text{second row}\\ v\\ w
\end{pmatrix}_{x,y,z,t}= X_vY_w-Y_vX_w .
$$

For each fixed pair every resulting pair $(X_v,Y_v)$ must be nonzero.
After clearing denominators, dividing by the common divisor and choosing
positive first nonzero entry, all pairs must be distinct. These exact
integer tests cover every admissible choice of two other rows. This
completes the verification.

For a complete passing census the multiplicities for $d=1,2,3,4$ are
$109,196,167,61$. Let these counts be $n_d$. For each size $m$ sum
$\prod_{d=1}^4\binom{n_d}{a_d}$ over nonnegative counts with
$\sum_d a_d=m$ and $\sum_{d\le j}a_d\le j$ for all four $j$.
The required independent-subset counts are

| Size | Independent subsets |
|---:|---:|
| 1 | 533 |
| 2 | 135,892 |
| 3 | 19,070,338 |
| 4 | 926,849,433 |

The four-row denominator is $\binom{533}{4}=3,325,048,545$.
The square tests require 19,110 two-row and 5,017,682 three-row
determinant comparisons. The 1,830 fixed pairs in dimension four
give 774,090 normalized minor pairs.

## Scope and replay

Full historical credit here concerns the 555 individual values and
the resulting classification. It excludes the previously credited
all-current containment and deformed dipole. The remaining five-loop
kernels, arbitrary-source tensors and insertion sectors retain their
existing criteria.

Run from the repository root with python-flint and SymPy.

```sh
python notes/reviews/verify_20261213_historical.py
```
