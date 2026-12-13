# Cubic four-input contacts with a tetrahedral reduction at every loop order

Consider the original tight cubic contact graphs on
$\mathbb C^2\times\mathbb R$ with four external inputs and zero
external topological momentum. Reduce series edges and parallel
pairs until the simple terminal graph has minimum degree at least
three. Suppose this graph is the tetrahedron. The following results
hold for every **even** loop order $L\ge4$.

* [Classification](classification.md). There are exactly $2L$
  graphs before labelling the four inputs. Each consists of one
  or two nested arms and ordinary chains on the tetrahedron.
* [Integration](integrate_towers.py). The signed geometric kernel
  on each graph at arbitrary balanced momenta is a finite determinant
  polynomial. At rational momenta it and every finite original
  holomorphic current word lie in
  $\mathbb Q\pi^{L/2}+\mathbb Q\pi^{L/2+2}$. The construction keeps
  both coefficients before color or symmetry factors.
* [Opposite pairs](opposite.md). On $2L-6$ graphs the bare
  polynomial vanishes exactly at multiples of four loops. At these
  loop orders the first nonzero insertion length is one or two,
  with two required exactly when both terminal pairs are split.
* [Separated pairs](separated.md). The other six graphs have
  nonzero bare and first-current polynomials at every even loop
  order from four. The [two exceptional signs](exceptional.md)
  follow from a voltage integral and a rectangle inequality.

Here are the numbers of graphs by the **least length of a
nonzero current word**, with length zero denoting the bare kernel.

| Loop order | Zero | One | Two |
|---|---:|---:|---:|
| $L\equiv 0\pmod 4$ | $6$ | $(3L-8)/2$ | $(L-4)/2$ |
| $L\equiv 2\pmod 4$ | $2L$ | $0$ | $0$ |

Indeed each depth pair $k>n\ge1$ with $k+n=L-3$ gives exactly
one doubly split graph. There are $(L-4)/2$ such pairs. The
one-arm cases with the other two sources on an ordinary chain
cannot have two split terminals. The length-one count follows by
subtraction. A signed sum at an injected vertex, divided by its
nonzero injection, equals one, extending a witness to every
larger length.

These are statements about individual graphs in the given family.
They do not assert noncancellation after the physical color sum.

## A nine-form independent of the number of layers

Use the [ordered chart](classification.md). The first arm is on
slot 2 and has $k\ge1$ layers. The second, when present, is on
slot 3 and has $n$ layers. Write $m=k+n=2h+1=L-3$.
Take the [normalized sources and offset variables](../base.md).
Use the tetrahedral Gram determinant $U$, the three connection
one-forms $A_i$, the curvature entries $\Omega_i$ and the six
chord-current differentials in the order used there. Put
$Z=T_2z$ and $N=UZ\Phi$. The expression $N$ is a polynomial
because the entering current denominator is $U$. When $n>0$ set
$w=-Z/(T_3r)$, and when $n=0$ set $w=1$.

The [local proof](pfaffian.md) performs the intermediate current
wedges before the Pfaffian. This replaces every two-layer contraction
on the first arm by the same $\Phi$, after extracting the share
differentials. On two arms the transverse chord equations force the
second connection to equal $w$ times the first in the remaining
wedge. All pairings then have the same relative arm factor $w^n$.
There are $m!!=m(m-2)\cdots 1$ choices for a single mixed index
and its remaining pairs, and $(m-1)m!!$ for three mixed indices
with ordered chord slots. Thus only two nine-forms are required.

In the chart omitting $dT_5$ take the coefficients of
$\sum_i A_i\wedge\Omega_i$ and $A_0\wedge A_1\wedge A_2$,
each wedged with the six chord forms. Remove the common projective
factor $T_5$. Denote the two results by
$$
 \frac{a}{U^q Z},\qquad \frac{b}{U^{q+1}Z^3}.
$$
[core.py](core.py) forms the products in the integer polynomial ring
by clearing the same five time columns as in the [six-loop calculation](../base.md).
It divides both numerators by all common powers of $U$, giving
$q=4$ on the opposite pair and $q=5$ on the separated placements.
With the square root of $U$ restored, the exact remaining density
before the local measures is
$$
 \frac{m!!}{2^{L/2}}\,\operatorname{orientation}\, w^n
 \frac{1}{U^{q+h+1/2}}
 \left(\frac{aN^h}{Z^{h+1}}+
       2h\,\frac{bN^{h-1}}{Z^{h+2}}\right).
$$
Omit the second term at $h=0$. The orientation is $+1$ on one
arm and $-1$ on two for the canonical labelling. It is calculated
from the original edge directions and ordered vertices. The
[six-loop census](../original.md) instead has a positive sign on
both families.

## Local moments and convergence

For each arm of depth $k$ and resistance $T$ use the [local factor](pfaffian.md)
with its square-root metric removed. This leaves
$$
 T^{k/2}[p,q']\,[m_1p+m_2q',p+q']^k
 \prod_{i=1}^k x_i^{(k+i-1)/2}u_i^{3/2}(1-u_i)^{(k-i-1)/2}.
$$
Here $p,q'$ are the sources on that arm, $m_1,m_2$ their tail
fractions, $u_i$ the first-path share and $x_i$ the parallel
fraction of the layer. Use depth $n$ and the last two momenta
on the second arm. At a split terminal multiply by
$-(1-u_k)/u_k$. For bare integrals the share factors integrate to
the beta values $B(5/2,j/2)$ over $j=1,\ldots,k$ with the last
layer, $j=1$, multiplied by $-1/3$ on a split. They give one
power of $\pi$ for every odd $j$. Extending a depth from $j$ to
$j+2$ gives the beta ratio $j/(j+5)$. The two arms together
supply exactly $(m+1)/2$ powers of $\pi$ since $m$ is odd. The
ordinary tails and the triangular leads use the [same rational
moments](../base.md) at any depth.

For separated placements use the two summands individually. The
first at $h=0$ and the second at $h=1$ are the six seed polynomials
checked in [separated.py](separated.py). The check tests every
monomial, including all edge and triangle inequalities by the
[cut integrator](../period.py). From one level to the next the
resistance factor $T_2$ from two new layers cancels that in the
extra $Z$. Each monomial of $N$ raises the powers by exactly one
spanning-tree complement, checked over the integers. This preserves
the strict subset inequalities because every tree omits at least the
cycle rank of each subset. The extra $z^{-1}$ lowers the transverse
power by one. The minimum lead exponent $k/2$ before the offset
increases by one and the tail difference exponent increases by two.
All combined lead exponents thus stay above $-1$ and every net tail
difference power stays nonnegative.

For opposite arms the [explicit formula](opposite.md) has difference
powers $h+1$ and lowest lead exponents $(n+1)/2,(k+1)/2$ on
the two respective arms. Its time coefficients start at depths
$(1,0)$ or $(2,1)$ according to parity. At these depths the scalar
indices on slots 2 and 3 are $(7/2,4)$ or $(4,9/2)$, respectively.
The four other indices are $1+j,1+h+1-j,1+h+1-j,1+j$ in their
relative order, for $0\le j\le h+1$. Each triangle contains one
marked slot and two other indices summing to $h+3$. The strict
bounds hold at the two starting levels $9/2,11/2$. Adding two
layers on either arm raises a monomial by one of the spanning-tree
complements in $T_3\Delta$ or $T_2\Delta$, where
$\Delta=T_0T_5-T_1T_4$. This proves termwise absolute convergence
in both parity classes.

Finally, at fixed local variables each original current is a
polynomial in the local fractions times an average of the sixteen
tetrahedral tree flows, by the [recursive lift](../currents.md).
After expanding a word of length $j$, the $j$ additional complements
preserve every strict inequality. The local fraction powers are
nonnegative integers and do not alter the gamma parities. There
is exactly one half-integral scalar edge since just one arm has
odd depth. The [scalar theorem](../period.md) supplies the pair
$\pi,\pi^3$ at every required pole. This proves the claimed span
and gives a finite calculation for each insertion. The nondegenerate
frame suffices by polynomial interpolation in the original sources.

## Exact results and replays

The [polynomial table](values.json) stores records $[i,j,a,b]$
multiplying
$$
 [p_0,p_1]^{L-i-j}[p_3,p_2]^i[p_0,p_2]^j
 \big(a\pi^{L/2}+b\pi^{L/2+2}\big).
$$
The case tuple consists of the base index, the two depths, then
two Boolean indicators for a split terminal. For example
polynomial(55,3,2,True,True) in [integrate_towers.py](integrate_towers.py)
gives the bare zero at eight loops. The [first nonzero product](opposite.json)
for that case is the longitudinal terminal current times the
transverse entering current on the first arm.

| Loops | Graphs | Nonzero bare polynomials | Numerator terms over all graphs |
|---:|---:|---:|---:|
| 4 | 8 | 6 | 4,970 |
| 6 | 12 | 12 | 21,460 |
| 8 | 16 | 6 | 66,478 |
| 10 | 20 | 20 | 169,768 |

The first two rows are checks against the existing four- and
six-loop results. The [independent calculation](../../../../../notes/reviews/2026-12-13-towers.md)
tests the higher orders using the original Gaussian form and
position integrals. Run the following from this directory with
Python, NetworkX, SymPy, NumPy and python-flint.

~~~sh
python -B integrate_towers.py
python -B classification.py
python -B pfaffian.py
python -B opposite.py
python -B opposite_check.py
python -B separated.py
python -B ../../../../../notes/reviews/2026-12-13-towers.py
~~~
