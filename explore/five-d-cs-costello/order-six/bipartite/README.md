# Bipartite two-arm periods at six loops

The [mixed ring theorem](mixed_rings.md) and its
[extension to double poles in both parity classes](mixed_both.md)
apply in all odd dimensions from three onward. The
[independent check](../../../../notes/reviews/2026-12-13-mixed-rings.md)
covers the signed angular reduction and the additional fourth-weight period.

The original graphs **59, 60 and 61** in the [two-arm reduction](../six-core/two.md)
are integrated here. Put
$$
 Z=\zeta(3)-\frac{2}{21}\pi^2\log 2,\qquad
 K=4\beta(4)+\frac{\pi^2}{6}\beta(2),\qquad
 \beta(s)=\sum_{j\ge0}\frac{(-1)^j}{(2j+1)^s}.
$$
The rational span of their **433 scalar integrals** is exactly
$$
 \boxed{\pi\operatorname{span}_{\mathbb Q}\{1,\pi^2,\pi^4,Z,K\}.}
$$
This is an equality of spaces of numbers. For the reverse inclusion
one inverts a rational five-row minor. No independence of the last
two constants is required.

A [scalar row](periods.jsonl) gives the original nine doubled Schwinger
indices and six rational coefficients. The ordered basis for the
entries, **after removing** $\pi$, is
$$
 1,\quad \pi^2,\quad\zeta(3),\quad\pi^2\log2,\quad K,\quad\pi^4 .
$$
Twice the third coefficient plus 21 times the fourth is always zero.
For example, for $(7,11,4,4,2,6,8,6,4)$ the integral equals
$$
 \pi\left[-\frac{36532433879}{58859716608000}
 +\frac{359533651}{2038431744000}\pi^2+\frac{301}{99000}Z
 -\frac{4177719}{4613734400}K+\frac7{316800}\pi^4\right].
$$
The first five rows with independent coefficient lists, reordered
lexicographically by input in the [receipt](evaluate.json), give
determinant $115799/5854159459969501069288931328$ using columns
$1,2,3,5,6$ in the displayed order.

A geometric polynomial row in that receipt starts with $i,j$. Multiply
the remaining six entries in the same basis by
$$
 \pi^3 [p_0p_1]^{6-i-j}[p_3p_2]^i[p_0p_2]^j,
$$
using two-by-two determinants of the four balanced sources. Sum the
rows for each graph. Their coefficient matrix has rational rank
three. The original cyclic detector including division by 64 is
strictly negative at $N^0,N^2,N^4$ and zero at $N^6$. At $N^2,N^4,N^6$
the increment to the [shortened paired sum](../paired-extra/shift.md)
has signs $+,-,0$. Combined with the [aligned](../aligned/README.md)
and [unaligned](../unaligned/README.md) prisms, this finishes the nine
odd-arm graphs. The shortened residual still has **8,971 assignments
on 3,966 other graphs**. No full sixth-order sum is inferred here.

## A positive star identity and its continuation

Set $q=13/2$, and write $v=2\alpha$ for the input in edge order
$81,63,16,17,26,27,28,37,38$. Place vertex 1 at zero and vertex
3 at a unit vector. The remaining four points have measure
$d^{13}x/\pi^q$. Use the ordinary position power
$a_{ij}=q-\alpha_{ij}$, i.e. the factor $|x_i-x_j|^{-2a_{ij}}$.
The scalar integral is the resulting position integral times
$\prod_e\Gamma(a_e)/\Gamma(q)$. Indeed $\sum_e a_e=5q$.
On introducing the nine Schwinger times, four Gaussian integrations
and one common scale integration give $\Gamma(q)$ times the
inverse $q$th power of the spanning-tree polynomial. The reciprocal
substitution on the times replaces tree products by complement
products, and $a_e$ by $q-a_e$ in logarithmic measure.

Write $g=a_{27}$. Split the edge $27$ into $2z,z7$ of positive
integer powers $R,S$ with $R+S=q+g$. Use a normalized position
integral at $z$ and multiply by
$$
 C=\frac{\Gamma(R)\Gamma(S)\Gamma(q-g)}
 {\Gamma(q-R)\Gamma(q-S)\Gamma(g)}.
$$
For $R,S<q$ this is the inverse of the ordinary two-point
convolution, obtained by integrating two Schwinger times in common
scale and ratio. Choose the integers so that
$$
 A=a_{26}+a_{28}+R-2q,\qquad B=a_{17}+a_{37}+S-2q
$$
are nonnegative. The excess makes both new three-point integrals
**finite sums**, even when $A+B>0$.

For one of these vertices let the three incident powers be
$b_1,b_2,b_3$ with sum $2q+A$, and the three outside points $u_i$.
Use $d_i=|u_j-u_k|$ with $\{i,j,k\}=\{1,2,3\}$. The integrated
value is
$$
 \sum_{m_1+m_2+m_3=A}\frac{A!}{\prod_i m_i!}
 \prod_{i=1}^3\frac{\Gamma(q+A-b_i-m_i)}{\Gamma(b_i)}
 d_i^{-2(q+A-b_i-m_i)}. \tag{1}
$$
In fact with $t_i=x_i\sum x_j$ and $s_i=x_jx_k$ the logarithmic
Jacobians from $x$ to $t$ and to $s$ both have absolute determinant
two. The Gaussian exponential becomes $\exp(-\sum s_i d_i^2)$, while
the weight $\prod t_i^{b_i}/(\sum t_i)^q$ becomes
$\prod x_i^{b_i}(\sum x_i)^A$. Expand the last power and use
$x_i=(s_js_k/s_i)^{1/2}$. The three ordinary gamma integrals give
(1).

For **264 of the retained splits** one of $R,S$ exceeds $q$. In
these cases apply only the combined formula $C$ times the two
finite sums integrated over $z$. To justify it, fix distinct
$1,3,6,8$ and allow real or complex parameters in the affine slice
with $A,B$ fixed. On the real slice require
$$
 0<R, S,\quad q<R+S<2q,\quad
 A<a_{26},a_{28}<q,\quad B<a_{17},a_{37}<q .
$$
The inequalities apply separately to both indicated indices.
For complex parameters impose them on the real parts. All selected
endpoints obey them. The original two-position integral has finite
collision powers below $q$, and its positive margins at infinity,
in ordinary powers, are $A+S,B+R,q+A+B$ for the two individual
and joint escapes. For the joint escape where the two positions
are much closer to each other than to the exterior points,
integrating the relative distance out to the escape radius costs
at most that radius to power $2q-2g$. This gives the same joint
test. The resulting bounds remain strict on compact subdomains.

Every final $z$ power in (1) is in $(0,q)$ in real part. The
sum of the four powers is $R+S+m_z+m'_z>q$, where the indices
$m_z,m'_z$ are those of the respective $z$-legs. Thus both sides
are holomorphic there after the gamma cancellations. Indeed,
$\Gamma(q-R+A-m_z)/\Gamma(q-R)$ is the polynomial
$\prod_{j=0}^{A-m_z-1}(q-R+j)$, and the same holds at $S$.
One may start with $R=S=6$, the two other legs at the first
vertex equal to $(2q+A-6)/2$, and analogously at the second.
All retained $A,B\le4$ so this lies in the open region where both
the convolution and (1) are ordinary positive integrals. Continuation
in the convex domain proves the combined identity. Only now integrate
over the other points, with absolute convergence checked separately
on every resulting tuple.

## Completion and negative bond powers

Relabel $(1,6,8,3,z,\infty)$ by $0,1,2,3,4,5$. Write $p_{ij}$ for
the new **doubled** powers in this order of edges
$$
 01,12,23,03,02,13,04,14,24,34,05,15,25,35,45.
$$
Assign all pairs to infinity by making every incident sum 26.
The six-point period $J(p)$ fixes three points at zero, a unit
vector and infinity and integrates the other three with the same
normalized measure. Its independence of this choice and the
sufficiency of the strict cuts
$$
 p_{ij}<13,\qquad p_{ij}+p_{ik}+p_{jk}<26
$$
are proved by [inversion and the ordered spanning-tree estimate](../unaligned/README.md#conformal-completion-and-normalization).
Every output of (1) on a retained split passes both tests.
Only the four rim powers are odd. The gamma powers before $J$
are $\pi^3$ from the original position identity, $\pi^{-3/2}$
from $C$ and $\pi^{-1/2}$ from each of the two stars. Thus the
remaining overall factor is $\sqrt\pi$ times a rational number.

The [split verifier](complete.py) retains 902 expansions. In order
$A+B=0,1,\ldots,6$ the counts of original requests are
$147,123,92,45,20,5,1$. The four rim powers are at least $-3$.
All other powers are nonnegative except possibly $p_{45}$.

Here is a finite identity for moving a **negative** $p_{45}$
toward zero. Choose $z,y$ to be $4,5$ in either order and put
$y$ at infinity. Let $i$ be an integrated rim vertex with
$u=p_{iz}\ge4$. Write $a_j=p_{ij}$ at the other three rim vertices
and require $a_j<11$. Let $s=\sum_j a_j$ and
$q'=p+2e_{45}-2e_{iz}$, where $e_{ab}$ increments a single
slot by one. Then
$$
\begin{aligned}
 (u-2)(u-13)J(p)
 ={}&\sum_j a_j(s-11)
 J(q'+2e_{ij}-2e_{jy})\\
 &-\sum_{j<k}a_ja_k
 J(q'+2e_{ij}+2e_{ik}-2e_{jk}-2e_{iy}).
\end{aligned} \tag{2}
$$
Use $\Delta_i|x_i-x_z|^{2-u}=(u-2)(u-13)|x_i-x_z|^{-u}$,
then move the Laplacian to the other three factors at $i$.
The product rule and
$2(x_i-x_j)\cdot(x_i-x_k)=|x_i-x_j|^2+|x_i-x_k|^2-|x_j-x_k|^2$
give (2). The changes at infinity only restore incident sums.
For fixed distinct other points the two Green boundary terms
vanish at $z$ since $13-u>0$, and at each $j$ since $11-a_j>0$.
At infinity their radial bound has exponent $p_{iy}-13<0$.
Every separate term with nonzero coefficient is checked against
both strict cuts before integrating the other points.

There are 723 distinct negative inputs in the chosen calculations.
Of these, 715 use (2) directly. The other eight first use a
single equation (3) below, with triples recorded in
[evaluate.json](evaluate.json). Every child then uses just (2)
until its bond is nonnegative. There are 3,405 distinct nonnegative
bond requests across the 902 expansions. Each expansion is evaluated
separately and the rational coordinates agree on all overlaps.

## The interior and a missing diagonal

For distinct $x,y,j$, fixing $j$ at infinity, use the [divergence
in $x$ of $x-y$ times the integrand](../unaligned/README.md#an-acyclic-integration-by-parts-certificate).
In the present notation it gives
$$
\begin{aligned}
0={}&(p_{xj}-p_{xy})J(p)\\
 &+\sum_{i\notin\{x,y,j\}}p_{xi}
 \big[J(p+2e_{xi}+2e_{yj}-2e_{xj}-2e_{yi})\\
 &\hspace{44mm}-J(p+2e_{xi}+2e_{yj}-2e_{xy}-2e_{ij})\big].
\end{aligned} \tag{3}
$$
The [exact verifier](reduce.py) tests the base and every nonzero
shift before merging any two terms by symmetry. In particular the
bound at a neighbour $i$ with nonzero power holds also after increasing
that power by two. There is no discarded boundary at a finite point
or infinity.

**Six-point theorem.** Among strict balanced tuples with all four
rim powers odd and at least $-3$, take positive even powers on
the other edges, optionally setting just one diagonal to zero.
The following table gives their full rational spans, dividing $J$
by $\sqrt\pi$.

| Sector | Labelled tuples | Orbits | Rational generators |
|---|---:|---:|---|
| [One diagonal zero](diagonal.txt) | 107,204 | 6,945 | $1,\pi^2,\pi^4$ |
| [No zero powers](interior.txt) | 643,990 | 42,807 | $1,\pi^2,\pi^4,Z,K$ |

For [exhaustion](census.py), choose the four rim powers and
two diagonals. These force $p_{45}=\sum_{0\le i<j<4}p_{ij}-26$
and all sums $p_{i4}+p_{i5}$ at the rim. Three choices
$p_{04},p_{14},p_{24}$ then determine every entry. Reduce by the
eight symmetries of the square and the exchange of 4 and 5. The
resulting sets agree exactly with the solved tuples.

Each line in the two linked certificates gives the fifteen base
powers plus three as hexadecimal digits, then a two-digit hexadecimal
index in the lexicographic list of the 120 ordered triples of distinct
vertices, counting from zero. One may find such rows by testing (3)
on the enumerated bases, keeping only rows with strict nonzero terms
and known boundary types, then selecting independent equations
modulo 1,000,003. No modular result is needed to verify the answer.
The verifier repeats elimination over the rationals, choosing the
largest remaining key in the order
$$
 \left(p_{02}+p_{13}+p_{45},p_{45},\max(p_{02},p_{13}),\sum p_e^2,p\right).
$$
It checks that every selected row gives a nonzero new pivot and
that every unknown gets a pivot. The inhomogeneous terms use the
following explicit formulas.

* A missing bond uses [the bond calculation](bond.md).
  A vacant spoke without a missing bond or diagonal uses
  [the spoke calculation](spoke.md). In particular the selected
  rows avoid a vacant pair $04,15$ with negative $01$ in the
  one-integral-power angular step, including its relabellings.
* For [the diagonal calculation](direct.py), if both diagonals
  are absent take the cycle $0123$ with hub 4. Otherwise set
  $02=0$ by symmetry. If a vacant spoke meets it at 0, take
  $04=0$ and remove the trivalent vertex 0 using (1) at zero
  excess. Its two odd and one even incident powers give a rational
  factor times $\pi^{-1/2}$. The triangle $123$ with hub 4 is
  odd and has even spokes. Its value lies in
  $\mathbb Q\pi+\mathbb Q\pi^3$ by the [three-point summation](../unaligned/star.py).
* In the remaining selected diagonal boundary tuples one may set
  $02=14=0$. Vertex 4 has four positive even exponents. Apply the
  [four-point reflection](../unaligned/mzero.md#one-variable-proof-of-the-reflection)
  with pairs $03,25$. All four incident exponents become odd,
  and the factor is a rational multiple of $\pi^2$. The odd
  cycle $0124$ with hub 3 has both diagonals absent.

For clarity, both four-point cases use the same
[radial convolution](../unaligned/mzero.md#why-two-pole-lattices-give-only-two-periods).
In the notation there, accumulate the nodes
$c_i-d_i,c_i-d_i+2,\ldots,c_i+d_i$, where $d_i=(11-r_i)/2$
for the doubled rim power $r_i$. Subtract the smallest node.
The convolution here keeps the unit spacing, evaluating the
rational function at $2s$ with multiplier $2^{2n-1}$ for $n$
nodes. This is the rescaling of the single integration variable
and its $2n$ linear factors. The harmonic multiplicity remains at
$s$. The exact summation in [direct.py](direct.py) checks
radial margins, decay at least inverse quadratic, all denominator
roots, half-integral pole positions, pole orders at most seven
and cancellation of every odd order separately on each lattice.
It includes the finite initial shifts of the two pole sums.
The common angular normalization has power $\pi^{-3/2}$.
In the reflected case the $\pi^6$ coefficient before reflection
vanishes. In the all-even-spoke case the constant coefficient
vanishes. Thus both yield the asserted diagonal upper bound.

After substitution the interior rows have zero constant term
in the common $\pi^{-3/2}$ convention and obey the same two-column
relation as the original scalars. The three-row and five-row
minors in the receipt give the respective reverse inclusions.
Only the three-generator span is asserted to have dimension three,
using transcendence of $\pi$.

The separate [two-vacancy theorem](signed_spoke.md) removes the odd lower cutoff for missing spokes 04 and 15. Its 25,706 orbits include all 869 with a negative angular edge. A [second calculation](../../../../notes/reviews/2026-12-13-signed-spoke.md) treats the finite parts at the new poles.

## Signs and replay

The [assembly](assemble.py) tests all the diagonal and interior
values and all 433 scalar signs by exact rational intervals.
The elementary bounds are those of the [unaligned calculation](../unaligned/README.md),
including the [fourth-root constant](../unaligned/one.md).
For the large tables their endpoints are rounded outwards to
multiples of $10^{-36}$. The lowest certified lower bounds for
$J/\sqrt\pi$ in the two rows of the theorem are respectively
$341219154984896/10^{24}$ and $217464158706049/10^{24}$.
The source coefficients are summed independently against the
three original six-term arrays and the four even detector columns.
The 72 ordered assignments recompute the physical trace weights
and both paired detector systems. The updated finite part adds
the resulting increment to the preceding unaligned table, using
the same six-column order including $\pi^4$ last.

Run in this directory with Python and python-flint.

~~~sh
python -B assemble.py --check
~~~

This recomputes both [the scalar table](periods.jsonl) and
[the graph table](evaluate.json) from the compressed equations and
the original data. Use `python -B assemble.py --rows` for just the
scalar output or `python -B assemble.py` for the graph receipt.
