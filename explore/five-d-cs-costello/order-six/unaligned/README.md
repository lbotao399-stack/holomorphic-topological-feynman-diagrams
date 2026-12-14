# The 640 unaligned prism periods and the three original two-arm integrals

All the scalar requests of graphs **286, 287 and 288** in the
[original two-arm calculation](../six-core/two.md) have finite
evaluations. Write $\beta(s)=\sum_{j\ge0}(-1)^j/(2j+1)^s$ for
the Dirichlet beta function, and set
$$
 K=4\beta(4)+\frac{\pi^2}{6}\beta(2).
$$
Each [scalar integral](periods.jsonl) belongs to
$$
 \boxed{\displaystyle
 \pi\,\operatorname{span}_{\mathbb Q}
 \left\{1,\ \pi^2,\ \zeta(3)-\frac{2}{21}\pi^2\log 2,\ K\right\}.}
$$
The same statement with $\pi^3$ in place of $\pi$ holds for every
coefficient of the three [geometric source polynomials](evaluate.json).
Both rational coefficient matrices have rank four in these displayed
coordinates. No linear independence of the four real constants is
assumed or concluded.

The signed contribution to the original cyclic detector is strictly
negative at the powers $N^0,N^2,N^4$ and zero at $N^6$. The new
values remove two more labels from the [short paired equations](../paired-extra/shift.md)
after the [aligned evaluation](../aligned/README.md). The remaining
8,973 labels involve 3,967 graphs, including the other two-arm base
graph 59. The missing sixth-order coefficients remain open.

## Reading the exact coefficients

A scalar row contains the nine **doubled** powers of the original
integral followed by five rational entries $(r,s,t,u,v)$. Its value is
$$
 \pi(r+s\pi^2+t\zeta(3)+u\pi^2\log 2+vK).
$$
The separate logarithm column permits a direct check of $2t+21u=0$
on every row. Five rows require only the first two entries. For example
the second row, of doubled powers $(7,11,2,6,4,4,4,6,8)$, gives
$$
 \pi\left[-\frac{495612221}{71850240000}
 +\frac{3736839563}{1341204480000}\pi^2
 +\frac{221}{8250}\left(\zeta(3)-\frac{2}{21}\pi^2\log 2\right)
 -\frac{7289}{1126400}K\right].
$$

In the coefficient table a polynomial row starts with two indices
$i,j$, followed by the same five entries. Multiply its linear
combination of constants by
$$
 \pi^3 [p_0p_1]^{6-i-j}[p_3p_2]^i[p_0p_2]^j
$$
and sum over rows of the requested graph. The table of all 72
original assignments removes the common $\pi^3$. The detector
entries remove it as well and include the stated differential and
symmetry divisors. The updated finite part of the short equations
appends one more column multiplying $\pi^4$ from earlier graphs.

## Conformal completion and normalization

Take $q=13/2$. The original edges in order are
$81,76,13,17,26,27,28,36,38$. Use the two triangles $A=138,B=267$
and three rectangles $1=8172,2=1367,X=3286$ as dual vertices.
In this list the digits inside a face specify its cyclic order.
If $(a,b,c,d,e,f,g,h,i)=2\alpha$ denotes the nine input powers,
the dual graph has the following doubled powers.
$$
\begin{array}{c|rrrrrr|rrrr}
 &12&1A&1B&2A&2B&AB&1X&2X&AX&BX\\ \hline
 &d&a&f&c&b&0&g&h&i&e
\end{array}
$$
Add a vertex $Y$ and set its five incident powers by making every
vertex sum 26. This is consistent since $\sum\alpha=26$.
Use the column order displayed above and then $1Y,2Y,AY,BY,XY$.
For such a tuple $p$, define $J(p)$ by fixing any three labelled
points to $0$, a unit vector and infinity. Omit the distances to
infinity, multiply the remaining factors $|x_i-x_j|^{-p_{ij}}$,
and integrate each free point with $d^{13}x/\pi^{13/2}$. Then
$$
 I(\alpha)=\frac{\prod_e\Gamma(\alpha_e)}{\Gamma(q)}J(p).
$$
Indeed place $Y$ at infinity first. The dual spanning-tree polynomial
is the original sum of tree complements. Introducing the nine
Schwinger parameters and integrating the three free positions gives
a determinant to power $-q$ and the exponential of minus the
grounded determinant divided by that determinant. The grounded
determinant is the spanning-tree polynomial. Integrating the common
scale produces $\Gamma(q)$ and cancels the first determinant, as
in the [aligned normalization](../../../../notes/reviews/2026-12-13-aligned.md).
The gamma quotient is a positive rational times $\sqrt\pi$.

To verify the freedom of choosing the fixed points, inversion exchanges
zero and infinity by the vertex sums, and a rigid motion exchanges
zero and the unit point. To change the unit point, put a different
free point at radius $r$ and rescale all free points by $1/r$.
The sum of the doubled powers off infinity is 52. The combined
radial factor in $dr$ is $r^{3\cdot13-1-52}=r^{-14}$. Substitution
$r'=1/r$ makes this $r'^{12}dr'$ with reversed limits, the radial
Jacobian for the former unit point. The two angular integrations
are identical by rotation invariance, or by first averaging the
old unit point over the sphere with probability measure. This
proves equality with no further factor.

All rows used have every edge power below 13 and every triangle
power sum below 26. These suffice even for signed exponents.
Stereographic coordinates put the integral on the sphere since
the position volume factors cancel against the incident powers.
For a colliding set $S$ one requires internal power sum less than
$13(|S|-1)$. A cluster contains at most one of the three fixed
points, so sizes two through four suffice. The inequality for
four follows by complementing to a pair, since the two internal
sums differ by $13(2|S|-6)$. For a direct sufficiency argument
choose a minimum length spanning tree on the six points in chordal
distance and order its edges by size. Each pair distance lies
between the longest length on its tree path and five times that
length. For each dyadic size strictly below the fixed separations
by a factor greater than five, each component of shorter edges
contains at most one fixed point. Its relative volumes are bounded
by the product of the thirteenth powers of its edge lengths, using
one root per component. Decreasing all these lengths through one
more dyadic level therefore costs the positive exponent
$13(|S|-1)$ minus the internal power sum on each nontrivial component.
The ordered scale sums converge geometrically. Only finitely many
trees and orders occur.

## An acyclic integration-by-parts certificate

The key step is to change **which vertex is differentiated**. A
single recurrence reducing the edge $XY$ encounters a zero divisor
when its ordinary power is one. The following set of identities
avoids division by such a coefficient.

Choose distinct vertices $x,y,j$, fix $j$ at infinity, and keep
$x$ free. With $e_{ab}$ the unit change in the $ab$ slot, the
divergence at $x$ of $(x-y)$ times the integrand gives
$$
\begin{aligned}
0={}&(p_{xj}-p_{xy})J(p)\\
 &+\sum_{i\notin\{x,y,j\}}p_{xi}\big[
 J(p+2e_{xi}+2e_{yj}-2e_{xj}-2e_{yi})\\
 &\hspace{44mm}-J(p+2e_{xi}+2e_{yj}-2e_{xy}-2e_{ij})\big].
\end{aligned}
$$
Here a vertex in a distance expression denotes its position.
Indeed $2(x-y)\cdot(x-i)=|x-i|^2+|x-y|^2-|y-i|^2$.
The $j$ slots in the two shifted terms restore the incidence sums.
Their omitted factors are one in this chart.

For almost all other positions the boundary at $x=y$ has flux
bounded by a constant times $\rho^{13-p_{xy}}$ at radius $\rho$.
At another point $i$ with $p_{xi}\ne0$, the separate shifted
terms require $p_{xi}+2<13$, so the bound
$\rho^{12-p_{xi}}$ also tends to zero. At infinity the flux is
bounded by a constant times $R^{p_{xj}-13}$, using homogeneity.
Each surviving integral satisfies all strict inequalities above,
so the pointwise identity integrates absolutely. There is no
assumption of a cancellation between divergent periods.

The [certificate](route.txt) contains 8,305 ordered equations,
of maximum dependency depth 22. Each line has two blocks of 15
base-18 digits followed by the three zero-based indices $x,y,j$
in vertex order $1,2,A,B,X,Y$. Subtract five from each digit in
the blocks to get the tuple to be solved and the tuple $p$ at
which the divergence is applied. The solved term can be **any**
term with nonzero coefficient. The [verifier](ibp.py) reconstructs
every equation, checks strict convergence, verifies that every
dependency is an earlier row or one of the boundary cases, and
checks all 640 targets. The witness is sufficient for verification
without repeating a search. To find it, allow odd powers at least
$-5$, nonnegative even powers, the two unaligned odd entries $1A,2B$
and their four incident $Y$ edges odd, and $AB=0$. With powers
on all other even edges positive there are 153,009 convergent rows.
Relax the cost of each possible solved term to one plus the cost of
its remaining terms, starting with finite costs on the boundary
only. Keeping only dependencies of the targets gives the displayed
certificate.

## The four boundary families

Assign the first applicable case in the table. For $2X=0$ exchange
$1,2$ and $A,B$ simultaneously to use $1X=0$.

| Condition on the powers | Distinct rows | Evaluation |
|---|---:|---|
| At least one of $1B,2A,AX,BX$ zero | 5,641 | [Three-valent star](star.py) |
| $XY=0$ | 1,812 | [Reflected star calculation](mzero.md) |
| $12=0$ | 2,603 | [Two reflections](mzero.md) |
| $1X=0$ or $2X=0$ | 4,153 | [One integral rim power](one.md) |

For the first family one of $A,B$ has three incident edges, say
to $i,j,k$. For ordinary powers $\alpha_i,\alpha_j,\alpha_k$
the incident sum is $2q$ and each is below $q$, hence all are
positive. Delete this vertex, increase the opposite edge $jk$
by $q-\alpha_i$ and cyclically, and multiply by
$$
 \prod_{a=i,j,k}\frac{\Gamma(q-\alpha_a)}{\Gamma(\alpha_a)} .
$$
To derive this formula, fix $k$ at infinity and integrate the
two remaining distances using Schwinger parameters. Their common
scale gives $\Gamma(\alpha_i+\alpha_j-q)$ and the ratio integral
gives $\Gamma(q-\alpha_i)\Gamma(q-\alpha_j)/
\Gamma(2q-\alpha_i-\alpha_j)$. Restoring the input gamma factors
gives the claimed multiplier. The third power and added edges at
infinity restore the incident sums. The multiplier is a rational
times $1/\sqrt\pi$ because exactly two incident powers are strictly
half-integral.

After deleting $A$ choose the triangle $(Y,B,2)$, hub $X$, and
put 1 at infinity. After deleting $B$ use $(Y,A,1)$, hub $X$,
and put 2 at infinity. These triangles have odd doubled rim powers
$r_i$ and even doubled spokes $h_i$. Use the [angular convolution](../aligned/README.md)
with three edges and no diagonal. More explicitly, for
$d_i=(11-r_i)/2$ and $a_i=13-h_i-(r_{i-1}+r_i)/2$, the radial
nodes before division by two are
$$
 \sum_{k=0}^i a_k-d_i+2j,\qquad 0\le j\le d_i .
$$
The node starts have differences $13-h_i-r_{i-1}$, all even.
Their multiplicities are at most three. The pole orders of the
radial convolution are therefore at most five, all at integers.
The shift by a common constant on all nodes is immaterial. At
fixed degree the three strict inequalities
$2|a_i|<r_{i-1}+r_i$ ensure radial convergence, even for negative
rim powers. The [star check](star.json) includes twenty rows
with a rim power of $-3/2$.

For harmonic degree $n$ write $s=n+11/2$. Each rim eigenvalue
is bounded at large $s$ by a constant times
$s^{-2d_i-1}e^{-s|v_i|/4}$ at log-radius gap $v_i$, by the
[Euler integral estimate](mzero.md). The multiplicity has degree
eleven. The two log radii give two more inverse powers. Thus
$6-2\sum d_i\le-2$ is a summable exponent, since the triangle
bound implies $\sum d_i\ge4$. The product with the multiplicity
is even and vanishes at all positive half-integers below $11/2$.
The only surviving infinite sums have orders two and four.
The two radial normalizations and three eigenvalues give the factor
$\Gamma(q)\prod_i d_i!/\Gamma(r_i/2)$ in front of the rational
convolution. It is a rational times $1/\pi$. Including the
three-valent multiplier therefore gives
$\sqrt\pi\,(\mathbb Q+\mathbb Q\pi^2)$.

The same two channels suffice on the two reflected families.
There are [6,678 direct triangle checks](mzero.json) when $XY=0$.
For the last family the [one-rim computation](one.md) retains
five rational entries after dividing by $\sqrt\pi$.
On 421 of those inputs a different reflection gives a four-edge
ring with every doubled rim power odd. The [comparison](mixed_check.py)
uses a reflection at $X$ pairing $2,B$, or a reflection at $A$
pairing $1,Y$ followed by one at 1 pairing $2,A$. The resulting
rings are $(1,A,X,Y)$ and $(1,2,X,A)$ respectively. All 421 rows
agree exactly, including the three omitted channels, as recorded in
[the check](mixed_check.json).

## Assembly and exact signs

The [assembly](assemble.py) first evaluates each scalar by forward
substitution. Separately the [reverse pass](weights.py) propagates the
eighteen polynomial weights and the four original detector weights
from the 640 targets to the terminal rows. The 22 integrated outputs
agree in every entry. Direct signed trace tests on all original
permutations agree also with the two paired detectors before and
after the [optimal elimination](../paired-extra/shift.md).
The common gamma and share factors turn the five stored entries
of $J/\sqrt\pi$ into those of $I/\pi$ and then of the geometric
coefficient divided by $\pi^3$.

Every scalar passes an independent sign check. For $\pi$ use the
two consecutive alternating truncations with 80 and 81 terms in
$4(\arctan(1/2)+\arctan(1/3))$. Bound $\log 2$ by the first 160
terms of $\sum_{k\ge1}2^{-k}/k$ and the same sum plus $2^{-160}$.
For $\zeta(3)$ take $4/3$ times the Euler transform of the alternating
cubic series. Its differences are in $[0,1]$, being the integrals
of $(1-x)^j$ against $(\log x)^2dx/2$ on $(0,1)$. The error is
bounded by $(4/3)2^{-160}$. For $K$ use the
[angular enclosure](one_bounds.py). These rational intervals
give $I/\pi>1240172269729331/10^{24}$ on every original row
and the detector signs stated above.

## Replaying from this directory

Use Python with python-flint. The linked boundary notes give the
additional algebra and direct checks. The scripts read the original
two-arm and colour records.

~~~sh
python -B ibp.py
python -B star.py | cmp - star.json
python -B mzero_triangles.py | cmp - mzero.json
python -B one.py | cmp - one.jsonl
python -B one_beta.py
python -B one_bounds.py
python -B mixed_check.py | cmp - mixed_check.json
python -B assemble.py --scalars | cmp - periods.jsonl
python -B assemble.py | cmp - evaluate.json
~~~
