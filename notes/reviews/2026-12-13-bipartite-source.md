# Independent check of the bipartite two-arm reduction

I checked [graphs 59–61](../../explore/five-d-cs-costello/order-six/bipartite/README.md)
from the doubled powers of the [nine-edge table](../../explore/five-d-cs-costello/order-six/six-core/two.md)
through the two signed trace tests. The [replay](2026-12-13-bipartite-source.py)
takes the retained splits and choices of differentiated vertices from
the construction. It reconstructs all multipliers, powers, negative-bond
recurrences, and matrix-unit traces independently. It uses the nonnegative-bond
six-point periods supplied by the construction. The latter solve is a
shared input, outside this particular review.

Run `python -B notes/reviews/2026-12-13-bipartite-source.py` from the
repository root for the [recorded output](2026-12-13-bipartite-source.json).
An optional single argument gives a file of the 3,405 nonnegative-bond leaves,
one JSON pair of powers and ten rational coefficients per line, allowing
reuse of a solve. Powers within each tuple follow the order in the
bipartite calculation. All arithmetic is rational.

## Position and split factors

The complement polynomial on the nine edges has 81 tree terms. Among
all 433 inputs and the 510 nonempty proper edge subsets per input, the
smallest doubled power sum on a subset minus 13 times the least number
of complement edges on it is **one**. This checks convergence before
changing variables.

With $q=13/2$ and $a_e=q-\alpha_e$ in ordinary powers, the position
integral fixes two points at distance one and uses $d^{13}x/\pi^q$ at
each free point. Let $D$ denote the two-root Laplacian minor and let
$\mathcal T$ be the tree sum in the Schwinger parameters. Eliminating the
four free points gives $D^{-q}\exp(-\mathcal T/D)$. Indeed the remaining
quadratic coefficient is the ratio of the one-root to two-root minors
by the Schur complement. The common scale has Mellin power
$\sum a_e-4q=q$, so this integration gives exactly
$\Gamma(q)\mathcal T^{-q}$. Reciprocating all Schwinger parameters
in logarithmic measure therefore gives the factor
$\prod_e\Gamma(a_e)/\Gamma(q)$ from positions back to the original
scalar.

For the split edge $27$ of ordinary power $g$, the two-propagator
integral on adding $z$ evaluates to
$$
 \frac{\Gamma(q-R)\Gamma(q-S)\Gamma(g)}
 {\Gamma(R)\Gamma(S)\Gamma(q-g)}\,|x_2-x_7|^{-2g},
 \qquad g=R+S-q .
$$
Use the **reciprocal** coefficient on replacing the old edge. For each
of the two stars with powers $b_i$ summing to $2q+A$, the variables
$t_i=x_i\sum_jx_j$ and $s_i=x_jx_k$ give equal logarithmic Jacobians
in absolute value. To check the finite sum without a multinomial
routine, start with doubled powers $2q+A-2b_i$ on $s_i$. Each of $A$
multiplications by $\sum x_j$ increments two entries by one and
decrements the remaining one by one in each of three choices. The total
multiplicity is $3^A$. Putting each power on the edge opposite its own
index and taking the quotient of final over initial gamma products
recovers every source row. Counting the powers of $\sqrt\pi$ gives
$6-3-1-1=1$ before the six-point integral. Its $\pi^{-3/2}$
normalization leaves $\pi^{-1}$. The four zero columns of the raw
ten-column result then leave a common factor $\pi$ on each original
scalar, and $\pi^3$ after the two arms.

Of the 902 routes, 264 leave the ordinary convolution strip. This
continuation only involves the two free star centers at fixed distinct
outer points. On the convex domain
$$
 R,S>0,\quad q<R+S<2q,\quad
 A<a_{26},a_{28}<q,\quad B<a_{17},a_{37}<q
$$
in real parts with both excesses fixed, the unsplit integral has
margins $A+S,B+R,q+A+B$ at infinity. In the joint region the
relative radial integration contributes at most a power $2q-2g$ of
the common radius for real powers. All local singularities have powers
below $q$. On the expanded side the four ordinary powers touching $z$
are strictly between zero and $q$, and their sum is at least $R+S$.
The remaining apparent gamma poles coming from split powers cancel by
$\Gamma(q-R+k)/\Gamma(q-R)=(q-R)\cdots(q-R+k-1)$ for integers $k\ge0$,
and likewise for $S$. All retained endpoints satisfy these strict
conditions. All excesses are at most four at each center, so an open
starting region exists about $R=S=6$ with the two remaining powers per
star equal to $(7+A)/2$ or $(7+B)/2$. Holomorphic continuation therefrom
proves the combined identity before integrating the outer labels.
The latter integration uses strict completed cuts only at the final
powers. This avoids assigning a value to a divergent isolated split.

## Moving the negative bond

For the 723 negative inputs the magnitudes $2,4,6$ occur 567, 128, 28
times. In 715 cases put $y$ at infinity and differentiate at $i$,
where $\{y,z\}=\{4,5\}$ and $u=p_{iz}$. In thirteen dimensions the
radial Laplacian sends $r^{2-u}$ to $(u-2)(u-13)r^{-u}$. Green's
identity has vanishing small-sphere terms bounded by powers
$13-u$ at $z$ and $11-p_{ij}$ at the other finite labels $j$.
The large-sphere bound is the power $p_{iy}-13$ at infinity. All
exponents have the required strict signs.

The replay applies the product rule before collecting powers.
A single second derivative gives $p_{ij}(p_{ij}-11)/|x_i-x_j|^2$
times the original product. Two gradients on different factors give
$$
 p_{ij}p_{ik}\left(\frac1{|x_i-x_j|^2}
 +\frac1{|x_i-x_k|^2}
 -\frac{|x_j-x_k|^2}{|x_i-x_j|^2|x_i-x_k|^2}\right).
$$
After lowering $p_{iz}$ by two, recompleting the missing powers
at $y$ raises $p_{45}$ by two. The first two summands reduce the
corresponding $p_{jy}$ or $p_{ky}$ by two. The last reduces $p_{iy}$
by two. These signs and shifts reproduce every selected row. For the
eight other cases the replay takes two times the divergence at $x$ of
$x-y$ multiplied by the integrand, with vertex $j$ at
infinity. The self coefficient before collecting equivalent terms is
$26-2p_{xy}-\sum_{h\ne x,y,j}p_{xh}$. The other terms raise $p_{xh}$
by two and lower $p_{yh}$ or $p_{xy}$ by two with multipliers
$+p_{xh}$ or $-p_{xh}$. Completing at $j$ and solving reproduces
all eight pivots. Every completed term in both checks passes the
two-, three-, and four-vertex cut inequalities. All routes to the
same input yield identical rational coefficient vectors.

## Ranks and strict signs

In the published column order $1,\pi^2,\zeta(3),\pi^2\log 2,K,\pi^4$,
the last five lexicographic scalar rows in reverse order, omitting
column $\pi^2\log 2$, have determinant
$$
 -217231434799703/6475712192756386368003558604800.
$$
All 433 obey twice the third coefficient plus 21 times the fourth
equal to zero. The scalar coefficient rank is five and the 18 source
rows have rank three. The ranks are over the rationals on the displayed
coefficient lists. No independence of the periods is used.

For signs I used 184 terms each of Machin's arctangent formula,
$2\operatorname{arctanh}(1/3)$, and Euler differences of the alternating
series for $\tfrac34\zeta(3),\beta(2),\beta(4)$. For the Euler sums the
first differences and their iterates lie in $[0,1]$ by integrating
$(1+a j)^{-d}$ as moments of $x^{a j}$ with probability weight
$(-\log x)^{d-1}/(d-1)!$ on the unit interval. Thus the remainder is
bounded by $2^{-184}$. For the other two series the alternating bound
or a geometric tail is smaller still. Even after multiplication and
taking the fourth power of $\pi$, the resulting error is less than
$10^{-46}$. Truncating each constant downward at that scale allows
$2\cdot 10^{-46}$ per unit absolute coefficient. All 433 scalar
integrals divided by $\pi$ exceed $1031341060879477/10^{24}$.

Direct matrix-unit multiplication on all 72 assignments reproduces the
22 original columns and both paired records. Here the single-trace test
uses $E_{12},E_{23},E_{34},E_{41}$ and the double-trace test uses
$E_{12},E_{34},E_{21},E_{43}$. The paired record takes the former at
even powers and the latter at odd powers. The original detector includes
division by 64 and the paired one division by two.

| Set | Original powers $0,2,4,6$ | Shifted powers $2,4,6$ |
|---|---|---|
| 59–61 | $-,-,-,0$ | $+,-,0$ |
| All nine after summing | $-,-,-,-$ | $+,-,-$ |

Stacking the three families in order 383, 286, 59 gives rank **five**
separately on the original detector, the shifted detector, the
original assignments and the source monomials. The replay reads the
previously integrated prism records for this comparison, placing
$\pi^4$ last. After summing the three families at each rank power,
the original four rows have rank **four** and the shifted three rows
rank **three**. For example the original rows in descending rank powers,
on $1,\pi^2,\zeta(3),K$, have determinant
$$
 \frac{162460267632607954469283169}
      {26845051154879713424564239120465920000000000000000}.
$$
The receipt gives all other witness minors and both summed tables.
This closes the two-arm subset. The 8,971 pending labels on 3,966
other graphs leave all three nonconstant global rank powers open.
