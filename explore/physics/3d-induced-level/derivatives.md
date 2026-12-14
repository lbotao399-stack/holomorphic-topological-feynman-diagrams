# The fourth arrows at neutral spins six, seven and eight

Take [the spin-six theory](fourth.md) with real nonzero charges
$u,v$, $u^2\ne v^2$, zero level, no superpotential, and both
flavour charges zero. Put $c_j=\partial^jc$ using ordinary derivatives,
$U_i=(\partial\phi_i)\psi_i$ and
$$
 X=B^2U_1U_2+\tfrac13B^3(U_2-U_1)c_1,\qquad Y=c_1c_2c_3 .
$$
Let $a$ count the letters $B,\psi$ including their derivatives,
and let $R$ denote the matter and ghost grading of
[Paper II](../../../papers/II_supercharges/sec3_three.tex).

**Theorem.** At $J=6+j$, $j=0,1,2$, the only sources of the
fourth differential are the following two lines in bidegrees
$(R,a)=(2,4),(3,4)$. In units of $N_2^2$ their maps are
$$
 \begin{aligned}
 d_4[\partial^j X]
   &=-\frac{(v^4-u^4)(v^3+u^3)}{6uv}[\partial^j Y],\\
 d_4[\partial^j(Xc_0)]
   &=-\frac{(v^4-u^4)(v^3+u^3)}{6uv}[\partial^j(Yc_0)].
 \end{aligned}
$$
Both have rank one. Neither higher even nor odd orders can
change the resulting groups. For the absolute complex multiply
the following relative series by $1+x$, where $x$ counts $R$.

| Spin | $H(Q_0)$ | $E_3$ | $E_\infty$ |
|---:|---|---|---|
| 6 | $3x+20x^2+3x^3$ | $3x+19x^2+2x^3$ | $3x+18x^2+x^3$ |
| 7 | $3x+28x^2+9x^3$ | $3x+25x^2+6x^3$ | $3x+24x^2+5x^3$ |
| 8 | $3x+33x^2+26x^3$ | $3x+28x^2+21x^3$ | $3x+27x^2+20x^3$ |

The argument uses one fourth-order calculation and exact
lower-order matrices. In particular no unknown fourth-order
kernel at extra jet orders is used.

## Why differentiation propagates the actual arrow

For an oriented graph all root edges can be oriented into the
root. When $\partial$ acts on the input, the product rule gives
two kinds of terms for each Wick matching. Differentiating an
uncontracted root letter differentiates the corresponding output
letter. Differentiating a contracted letter contributes its
incoming edge current. Their sum over contracted positions is
$\sum_{v\ne\mathrm{root}}\lambda_v$ by current conservation,
exactly the derivative on the product of the interaction
survivors. This holds before integration with any other
derivatives already on the input. Hence $\partial$ commutes
with every graph operator, and $[Q_0,\partial]=0$ as well.

A constant ghost at the right is never contracted because
there is no $B$ in an abelian interaction. At zero flavour
the classical undifferentiated gauge action cancels.
The two-loop fan produces positive derivative order at
each end, and the cycle produces a positive-order ghost.
This also holds at fourth order by the [endpoint and cycle
argument](../../../notes/reviews/2026-12-13-d4fan.md).
Consequently the absolute complex splits through the required
orders as the relative complex and its right $c_0$ copy.

If $X+N_2 y$ is the corrected [spin-six representative](fourth.md#exact-descent-including-all-choices-of-lift),
then $\partial^j(X+N_2y)$ has the same lift equation at the
higher spin. Its fourth output is the corresponding derivative
of the old fourth output. Likewise one may multiply the
representative on the right by $c_0$ before differentiating.
The possible extra target terms from differentiating $c_0$
vanish at these orders. Indeed
$$
 \partial Y=c_1c_2c_4,\qquad
 \partial^2 Y=c_1c_2c_5+c_1c_3c_4,\qquad
 \partial^j(Yc_0)=(\partial^jY)c_0\quad(0\le j\le2).
$$
Each additional summand has a repeated odd ghost. Nonvanishing
on the new pages and exhaustion of possible arrows require the
separate rank checks below.

## The relevant two-loop calculations

Work in the relative complex omitting $c_0$. The [script](derivatives.py)
uses the [monomial enumeration](ilevel.py) and implements the
operators separately. Normalize $u$ to one and put $t=v/u$.
The classical and two-loop operators scale by $u,u^3$ respectively.
Use the odd derivation on ordinary jets determined by
$$
 Q_0B=-\sum_iq_i\phi_i\psi_i,\quad
 Q_0\phi_i=q_i c\phi_i,\quad Q_0\psi_i=-q_i c\psi_i,\quad
 Q_0c=0,\qquad (q_1,q_2)=(1,t).
$$

Here are the exact integrals in the two-loop replay.
In the [fan coordinates](../../../notes/reviews/2026-12-13-d4fan.md#direct-endpoint-integral)
write $s,r,S,T$ for the two interval variables and the
final two triangle variables. For endpoint sources $p,q$ the
three incoming root currents are
$$
 \begin{aligned}
 y_0&=p(1-sr-sS(1-r))+qT(1-r),\\
 y_1&=psr(1-S)+qTr,\\
 y_2&=psS+q(1-T).
 \end{aligned}
$$
These follow by splitting off the left prefix, or directly by
solving the three nodal equations. The kernel with root
derivative counts $d_0,d_1,d_2$ is $pq/3$ times the mean of
$y_0^{d_0}y_1^{d_1}y_2^{d_2}$. All means are calculated by
$$
 \mathbb E[s^i r^j S^k T^l]=
 \frac1{i+1}\frac{(3/2)_j}{(2)_j}
 \frac{(1/2)_k(1)_l}{(5/2)_{k+l}},
$$
where $(b)_h$ denotes the rising product of $h$ consecutive
terms starting at $b$.

For the cycle on vertices $0,1,2$ with spokes $13,23$, regard
vertex two as the temporary root of the fan with path $0,1,3$.
The sources are then $p,-p$ at its ends. The two incoming currents
of the original root become $p(sS+T)$ and $p(1-sS-T)$.
The edge-order permutation from this temporary fan to the sorted
cycle order is odd, changing the bare factor $-p^2/3$ back to
$+p^2/3$. Each unordered pair of root $B$ letters contributes
twice this normalized mean times $1+t^3$ and the corresponding
derivative of the surviving ghost. Both matter cycle orientations
have even Wick sign, and the two spoke assignments cancel the
reflection divisor since their moments agree by symmetry.

For the fan choose the matter path with $\phi_i$ at the tail
and $\psi_i$ at the head of each internal edge. Reversal accounts
for the other direction and cancels the divisor. Assign ordered
root positions to the three spokes. The middle one is a $B$,
the first a $B$ or $\phi_i$, and the last a $B$ or $\psi_i$.
The program counts inversions in the odd letters when moving
contracted pairs to the front, then orders the survivors with
their derivative labels. Each such term has the factor $q_i^3$.

## Uniform rank and survival tests

Use polynomial columns with coefficients in
$\mathbb Q[t,1/(t^5-t)]$. A nonzero polynomial of degree $b$
is a unit precisely if it divides $(t^5-t)^b$. This test uses
only polynomial division. All pivots used for rank or membership
are units, so the conclusions hold for every required real
charge pair. The calculation is also valid at complex ratios
with $t^5-t\ne0$. There the fourth coefficient must still be
tested separately for zeros of $t^3+1$.

For specificity, each column is carried together with its
preimage in the input basis. To eliminate entry $a$ with pivot $p$
replace its column by $p/g$ times the column minus $a/g$ times
the pivot column, where $g=\gcd(p,a)$. The multiplier $p/g$
is a unit. If needed, first use a pair with entries $a,b$ and
a Bézout identity $ha+kb=g$ to form two columns with coefficient
rows $(h,k),(-b/g,a/g)$, of determinant one. Common factors
removed from a column and its preimage are tested as units.
The resulting zero columns give a kernel basis after every
allowed specialization. Clearing the pivot rows of a vector
tests membership in the image, up to the unit rescalings just
described. Reducing a list of vectors in this way and taking its
rank computes the dimension of their span modulo the image.

The classical ranks give the following complete list for
$a\ge4$ in the relative complex. Entries are $(R,a)$ with
multiplicities.

| Spin | Classical classes with $a\ge4$ |
|---:|---|
| 6 | $(2,4)$ |
| 7 | $2(2,4)+(2,5)$ |
| 8 | $2(2,4)+2(2,5)+(2,6)+(3,4)$ |

For every source, apply $\widehat Q_2$ to a basis of classical
cycles, reduce by the target classical image, and take the rank.
The only pairs with both classical endpoints nonzero start in
$R=2$. Their ranks, with zero entries included, are

| Spin | $a=2$ | $a=3$ | $a=4$ | $a=5$ | $a=6$ |
|---:|---:|---:|---:|---:|---:|
| 6 | 0 | 1 | 0 | 0 | 0 |
| 7 | 0 | 1 | 1 | 1 | 0 |
| 8 | 0 | 1 | 1 | 2 | 1 |

In particular the last column at spin eight kills the one
class at $(3,4)$. The only remaining relative class with
$a\ge4$ is at $(2,4)$ at every spin. Membership calculations
verify directly that each $\partial^jX$ is classically closed,
has nonzero class, and has exact two-loop image. No classical
class at $(1,6)$ can enter. The resulting relative sources
therefore generate. On the target side the $a=0$ relative
complex consists of pure ghost words and has zero classical
differential. The first rank column gives zero incoming rank
for all three spins. Both ghost triples at spin eight survive
individually, with just their sum reached by the fourth arrow.
In the absolute complex the $c_0$ coefficient of
$\partial^j(Xc_0)$ is $\partial^jX$, so these additional sources
are also nonzero and exhaust the second copy. This proves the
claimed two maps. All sources of higher even orders would need
$a\ge6$ on the next page. Odd orders vanish by the graph rule.

## Independent nonzero-level check at spin six

As a check of the [level comparison](level_six.md), I kept every
$B$ and positive ghost jet in this calculation. At nonzero level
rescale $B,\psi$ simultaneously to normalize the level after
normalizing $u$. Add $c_{j+1}$ to $Q_0B_j$. On the full relative
space this differential mixes the counts $a$. Its four consecutive
ranks out of $R=0,1,2,3$ are

| Condition | Ranks | $H(Q_0(k\ne0))$ |
|---|---|---|
| $t(t^2-1)\ne0$ | $11,95,130,21$ | $3x+18x^2+x^3$ |
| $t=-1$ | $11,95,128,21$ | $3x+20x^2+3x^3$ |
| $t=0$ | $11,90,117,21$ | $8x+36x^2+14x^3$ |
| $t=1$ | $11,95,129,21$ | $3x+19x^2+2x^3$ |

Here the pivot test uses $t(t^2-1)$ in place of $t^5-t$ and
then the three excluded values are recomputed individually.
In particular the classical comparison group has no extra jump
at either $t^2+1=0$ or $t^2-t+1=0$. This accords with the
quotient computation. Replacing $c_{j+1}$ by $Q_0(k)B_j$
is an invertible triangular change of odd variables at nonzero
level. The descending filtration by total number of those new
variables and the $B_j$ is finite here. The associated differential
is the tensor sum of the matter quotient and the contractible pair
differential. On positive pair counts the reverse substitution
homotopy divided by that count contracts the latter.

## Replay

The [receipt](derivatives.json) lists series in increasing
$R$ starting at zero and high cells as $[R,a,\text{dimension}]$.
The exact checks include classical nilpotency, the two-loop
anticommutator on the relevant cells, and derivative commutation
through the required orders.

~~~sh
python3 -B derivatives.py | cmp - derivatives.json
~~~
