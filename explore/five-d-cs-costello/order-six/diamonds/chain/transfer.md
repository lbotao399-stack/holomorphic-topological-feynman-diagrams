# Exact integration along the chain

Use the [ordered graph](README.md) with $s$ squares. Every coefficient
of a finite product of currents, after extracting the common bracket
factor $(\delta\epsilon)^{s+1}$, is a polynomial in the sources with
coefficients in
$$
 \pi^{s+1}\operatorname{span}_{\mathbb Q}
      \{1,\pi^2,\ldots,\pi^{2s}\}.
$$
The [evaluator](chain.py) uses a left-to-right sum with at most $30^k$
boundary states for $k$ current factors, independent of the number
of squares. This bounds the state count, not the integer sizes or
the cost of individual tetrahedral evaluations.

## Series, parallel and the two-link cut

An index $a$ on a length $t$ means $t^{a-1}dt$. Series edges with
indices $a_1,\ldots,a_m$ combine by addition with factor
$\prod_j\Gamma(a_j)/\Gamma(\sum_j a_j)$. For two parallel edges of
indices $a,b$ and denominator $U^Q$, pass to effective length
$r=xy/(x+y)$ and share $z=y/(x+y)$. The old polynomial is $x+y$
times the new one, so
$$
 x^{a-1}y^{b-1}(x+y)^{-Q}dx\,dy
 =r^{a+b-Q-1}z^{Q-a-1}(1-z)^{Q-b-1}dr\,dz
$$
with positive Jacobian. Thus the merged index is $a+b-Q$ with
factor $\Gamma(Q-a)\Gamma(Q-b)/\Gamma(2Q-a-b)$.

Join two connected sides by a pair of links of indices $a,b$. If
the side to the left has internal index sum $S$ and $h$ cycles
before the cut is closed, give its new closing edge index
$f=(h+1)Q-S$. The right side receives $g=Q+a+b-f$. By the
[two-link formula](../scalar.md), replace the scalar period by
the product of these two completed periods times
$$
 \frac{\Gamma(a)\Gamma(b)\Gamma(Q)}{\Gamma(f)\Gamma(g)}.
$$
For positive powers with $0<f,g<Q$, the formula holds for nonnegative
integrals even before convergence is known, by the positive scale
substitutions. It can be iterated one cut at a time.

## No current insertions

Put $q=s+7/2$. For the bare integral take $Q=q$.
The path $t_2,t_3,t_4$ has indices $(1,s+1,1)$, merging to $s+3$.
The right path $t_6,t_7,t_8$ is identical. Each contributes
$1/((s+1)(s+2))$. The left path combines in parallel with $t_1$
of index $s+1$, giving $s+1/2$ and $3\pi/8$. Its two leads
$t_0,t_5$ give left central index $s+5/2$ and another multiplier
$\Gamma(s+1/2)/\Gamma(s+5/2)$.

The determinant on each square gives the $s+1$ lists of outer indices
$$
 (s-j+1,j+1,j+1,s-j+1)
 \quad\text{with weight }(-1)^j\binom sj,\quad 0\le j\le s .
$$
Successive cuts give a completed tetrahedron at each square $i$
with incoming edge index $g_i=q-i$ and outgoing index $f_i=3+i$.
In fact $g_1=s+5/2$, $f_i=3q-g_i-(2s+4)$ and
$g_{i+1}=q+2-f_i$, ending with $f_s=s+3$ on the right center.
The final square is traversed from $c_s,d_s$ to $a_s,b_s$, so
transpose its outer index matrix in this order of completion.

All six indices are strictly between zero and $q$. Every triangle
has sum $s+2+g_i$ or $s+2+f_i$, strictly above $q$. These are
the [strict tetrahedral inequalities](../../k4/period.md).
Thus **every monomial converges separately**, and so does the
absolute value of the bare integrand. Each completion has exactly
one half-integer index, giving a rational combination of $\pi,\pi^3$.
Each link multiplier is rational. The parallel factor gives one
further $\pi$, proving the stated bound. Compute the sum locally
by multiplying the $s$ signed tetrahedral sums and all the link,
series, parallel and [density factors](density.md).

For odd $s$ the two positive first-current integrals of
[the formulas](README.md) use exponent $s+1$ on each square and
$Q=q+1$. For $A$ insert $b t_7$ with $b=t_2+t_3+t_4$.
In the code $b$ is represented by $(s+3)t_3/(s+1)$ under the
internal simplex integral, since all other factors use only the
path total. For $B$ insert $t_1 t_3$. The successive indices are
$$
\begin{array}{c|cc}
 &g_i&f_i\\ \hline
 A&Q-i-1&4+i\\
 B&Q-i&3+i .
\end{array}
$$
The same strict inequalities hold, with adjacent outer indices
summing to $s+3$. These substitutions evaluate the first-current
formulas without enumerating any trees.

## Integer shifts from currents

A scalar current on edge $e$ has the exact tree formula
$$
 y_e=\frac1U\sum_T y_e(T)\prod_{j\notin T}t_j ,
$$
where $T$ ranges over spanning trees and $y(T)$ is the unique
flow on the tree with the prescribed injections, extended by zero.
Indeed the average satisfies the incidence equations. In the cycle
voltage sum, terms with $e\in T$ group by the two-forest $T-e$.
The factor $t_e\prod_{j\notin T}t_j$ is constant in this group.
The tree current is the signed sum of injections on one component.
The crossings of that cut in a cycle sum to zero, proving the voltage
equations as well.

For $k$ factors, choose $k$ trees independently, one per factor, and
take $Q=q+k$. Increase each original index by the number of trees
omitting that edge. Each shifted monomial is bounded pointwise by
the original monomial since $\prod_{j\notin T}t_j/U\le1$. Thus the
expansion is absolutely convergent term by term. The tree currents
themselves are bounded by the sum of absolute injections. In
particular the geometric kernel with exponential displacements is
entire in these variables by dominated convergence on compact sets.
Taylor coefficients follow by the usual negative signs and factorials.

## The local state and transitions

Process the left center, then alternate square and link pair, finishing
with the last square and the right center. At every internal boundary
there are two shared vertices. On the processed region a spanning
tree restricts to a forest with **every component meeting the boundary**.
Record separately for each tree

* whether these two vertices are already connected, and
* the first current delivered to the next region. The other is $P$
  minus this current.

At each link boundary the first value is the current on the first
link. At the initial and final center boundaries it is the negative of
$W$ or the value of $V$ respectively. Thus it is zero or a signed
sum over a subset of the four injections. Taking the complement
absorbs the sign, and both the empty and full subsets give zero.
There are at most 15 possibilities, stored as triples in the
independent sources $p_0,p_1,p_2$. With the connectivity bit this
gives at most 30 possibilities per tree.

Enumerate a subset of the at most six edges of the new part. Reject
cycles, counting a prior connection as one additional virtual edge,
and reject any component that no longer meets the next boundary.
On the rightmost part require a connected tree. For each possible
outgoing current use the incoming pair and the actual sources as
injections and the outgoing pair as withdrawals. In this flow test
use **only the new edges**, since earlier currents have already
been included as injections. On each new component the demand must
sum to zero. This condition suffices, and each selected edge current
equals the sum of the demands on its tail side after deleting it.
The other currents vanish. Multiply by any requested current on
this part for its assigned tree.

This procedure counts every tree once. A completed accepted path is
connected and acyclic by construction, and matching the currents on
both sides of every boundary gives the full tree flow. Conversely
a spanning tree fixes its local subsets, all flow data and all bits
uniquely. The virtual edge reproduces precisely the old connectivity
for testing the next subset. No pairing of internal labels is needed.

## Local integration during the sum

Let $c$ be the number of connected bits at a boundary, from $0$ to $k$.
The processed subgraph is connected before selecting the forests.
If its cycle count is $h$, the total number of omitted edges summed
over all trees is
$$
 kh+k-c ,
$$
since a forest with one or two components has one or two fewer
edges than vertices. This identity determines the shifted closing
indices using just the boundary bits. For incoming and outgoing
counts $c,d$ on square $i$ they are
$$
 g_i=Q-i-c,\qquad f_i=3+i+d .
$$
Indeed $f_i$ increases by $(h+1)k-(kh+k-d)=d$.
At the next link pair the sum of the two indices increases by the
drop in the count, since attaching both new vertices and both links
does not change $h$. The opposite closing index follows from the
two-link rule. This also gives the left central index directly,
as the parallel reduction subtracts $Q$ instead of $q$. On the
right the final center has exactly one omitted edge for each
connected bit and none for the others.

These shifted closing indices are strictly between $0,Q$.
The shifted series and parallel integrations converge by the
monomial bound above. Equivalently the two parallel branches
cannot both remain intact in any tree, and the total omitted
on their union is one or two per tree. Each individual branch
has at most one omitted edge. The resulting completed integrals
converge by the positive factorization. Local transitions that
pass the forest test extend to global spanning trees as edge
sets, since the unprocessed connected part may be joined by a
spanning tree if the bit is disconnected, or by a two-forest
separating its terminals otherwise. Thus the same inequalities
hold also during evaluation of partial sums.

All shifts are integral. The same single half-integer edge and
gamma parities prove the bound for arbitrary words.
At every step the program adds coefficient lists of identical
states and multiplies the local lists by convolution. For instance,
the insertion on the left lead with scalar injections $(1,0,0,-1)$
followed by the direct edge with $(0,1,0,-1)$ gives at $s=2$

~~~python
from fractions import Fraction
from chain import word
assert word(2, [(0, (1,0,0)), (1, (0,1,0))]) == (
    Fraction(270887,131064635520),
    Fraction(-1305379,3138418483200),
    Fraction(4003,191294078976),
)
~~~

For an actual product of source-dependent currents these triples are
the respective scalar evaluations of $p_0,p_1,p_2$. The common factor
$(\delta\epsilon)^{s+1}$ must then be restored.
