# Scope and endpoint checks for the four completed six-point families

I checked the proofs, support enumerators, and rational solvers for
[the six-point calculation](../../explore/five-d-cs-costello/order-six/bipartite/README.md),
including the [spoke](../../explore/five-d-cs-costello/order-six/bipartite/spoke.md)
and [bond](../../explore/five-d-cs-costello/order-six/bipartite/bond.md)
boundaries. The separate [source replay](2026-12-13-bipartite-source.md)
uses their positive-bond values. This note reviews the proof of that
step and the archived checks. It does not repeat the large eliminations.

With the [recorded ordering of doubled powers](../../explore/five-d-cs-costello/order-six/bipartite/reduce.py),
the rim consists of $01,12,23,03$. Its powers are odd. Other powers are
positive even except at the indicated zeros, up to square symmetries and
interchange of 4 and 5.

| Zeros | Least permitted rim power | Labelled count | Orbits | Generators after dividing by $\sqrt\pi$ |
|---|---:|---:|---:|---|
| None | $-3$ | 643,990 | 42,807 | $1,\pi^2,\pi^4,Z,K$ |
| $02$ | $-3$ | 107,204 | 6,945 | $1,\pi^2,\pi^4$ |
| $04$ or $04,25$ | $-5$ | 1,401,172 | 88,326 | $1,\pi^2,\pi^4,Z,K$ |
| $45$ | $-5$ | 322,108 | 20,811 | $\pi^2,\pi^4$ |
| Total | | 2,474,474 | 158,889 | |

Here $Z=\zeta(3)-2\pi^2\log(2)/21$ and
$K=4\beta(4)+\pi^2\beta(2)/6$, with $\beta$ the Dirichlet beta
function. The generators describe equality of rational spans.
The five-generator statements use rational matrix inversion and give
no independence assertion about the five real numbers.

## Support and boundaries

Adding the four rim vertex equations and subtracting those of 4 and 5
fixes $p_{45}$ as the sum on the first six edges minus 26. At rim
vertex $i$ the sum $p_{i4}+p_{i5}$ is now prescribed, and the four
powers to 4 have a prescribed sum. Three choices suffice. With $04$
absent one can instead choose $14,24$ and allow zero on $25$ alone
among the opposite spokes. Reversal at 0 preserves both possible
patterns. This explains the ranges and symmetry reductions in
[the interior census](../../explore/five-d-cs-costello/order-six/bipartite/census.py)
and [the spoke census](../../explore/five-d-cs-costello/order-six/bipartite/spoke.py).
For the last family fix $45=0$ first, which also forces one diagonal
after choosing the other. The enumerated keys agree with the unknowns
of the rational systems. Distinct images, rather than a factor sixteen
on every orbit, count the labelled rows.

The lower cutoffs matter. For example the strictly admissible interior
tuple
$$
 (-17,11,-1,11,12,12,10,10,2,2,10,10,2,2,2)
$$
has incidence sums 26, largest entry 12 and largest triangle sum 24.
In fact $-17$ is the lowest possible interior rim entry without the
imposed cutoff. The four spokes at 2 and 3 sum to
$26+p_{01}-p_{23}-p_{45}\ge8$, whereas
$p_{45}\le p_{01}+p_{23}+20$ by bounding the remaining four entries
among the first six. Adding these bounds gives $p_{01}\ge p_{45}-19$.
Thus the table does not exhaust unrestricted signed interiors.

The divergence at $x$ with centre $y$ and infinity $j$ has vanishing
boundary flux at $y$ and infinity by the original edge bounds.
Every other finite neighbour with a nonzero power has that power
increased by two in a retained relation, hence had power below 11.
A zero gives no differentiated term. These tests apply before
identifying isomorphic shifts. In the spoke system $y,j$ avoid 0 and
4, so $04$ remains absent. The two-vacancy pattern $04,15$ on the
right hand sides is distinct from the opposite pair $04,25$ among
the unknowns. In the former the selected mixed calculation uses only
positive $01$. The [spoke receipt](../../explore/five-d-cs-costello/order-six/bipartite/spoke.json)
counts 44,133 boundary orbits, including 1,836 odd and 7,067 mixed
triangle deletions. A three-valent vertex has all incident exponents
positive by its sum and the other two bounds. Deletion preserves the
sums, and on five points the strict edge test implies its complementary
triangle test. In particular the $02,15,35$ exception is covered by
deletion, without a four-point reflection at a three-valent vertex.

## Radial thresholds

For a positive mixed rim of length $l=3$ or 4 use the ordinary
powers $\beta_i$ and the inverse Mellin notation of
[the one-integral-power proof](../../explore/five-d-cs-costello/order-six/unaligned/one.md).
The strict strip test handles zero at harmonic degree zero and
improves with degree. At the other endpoint put
$m=\sum_{i<l-1}(13/2-\beta_i)$, the length of each rational pole
list, and $h=13-2\beta_{l-1}$. Each inverse kernel has endpoint
power $h/2-1+m$. The generating function of the harmonic dimensions
has a pole of order twelve. The combined power is therefore
$$
 h+2m-14=13l-2\sum_i\beta_i-14\ \ge 1.
$$
Indeed the rim has no chord and the strict rim cut gives
$2\sum\beta_i<13(l-1)$ with a gap of at least two by parity.
Even at $h=1$ the final single kernel has at worst a logarithmic
angular singularity at zero log gap. Each preceding kernel has
ordinary power at most $11/2$ and is bounded there. The convolution
and the grouped endpoint integral are justified before taking
constant terms. The $l-1$ free radii, $l$ eigenvalue transforms
and contour Jacobian two leave $\Gamma(13/2)$ in the numerator
for both lengths. The mixed triangle has net power
$\pi^{-1}\pi^{3/2}$ after deletion, and the reflected square
$\pi^{-3/2}\pi^2$.

For purely odd rims set $d_i=(11-p_i)/2$ with $p_i$ the doubled
rim powers. The same cut gives $\sum d_i\ge4$ on a triangle and
$\ge3$ on a square. With $s=n+11/2$ the multiplicity, finite
Gegenbauer estimates, and $l-1$ radial differences give the bound
$$
 C s^{11-\sum_i(2d_i+1)-(l-1)}
 = C s^{12-2l-2\sum_i d_i}\le C s^{-2}
$$
at large degree, including both equality cases. At small degree a
negative odd rim power can make a single eigenvalue grow. Ordering
the log radii gives a convergent finite sum by the strict gap margins.
It agrees with the residue expression as rational functions of $s$
from large degree, so no separate bilateral transform of a growing
factor is needed. This is the [aligned rational continuation](../../explore/five-d-cs-costello/order-six/aligned/README.md)
with zero chord.

In the [diagonal calculation](../../explore/five-d-cs-costello/order-six/bipartite/direct.py)
there can be four coincident node progressions. A node occurs at most
once in each, hence a pair of radial poles has combined order at most
$4+4-1=7$. For $m$ doubled nodes the rescaling is $2^{2m-1}$,
with $2m$ linear factors and one differential. Reflection kills
odd-order tails separately on the integer and half-integer lattices.
The finite starting shifts remain. The resulting possible even orders
are two, four and six. The verified constant cancellation on the bare
square and order-six cancellation after a reflection are both needed
for the stated three-generator bound. The bond case uses two
reflections and two progressions of each parity, reducing the maximum
pole order to three. The gamma factors then yield exactly the powers
shown in the table.

These checks support the analytic mixed families within their stated
supports. They leave other signed patterns, arbitrary current
insertions, and the three nonconstant global sixth-order rank
coefficients open.
