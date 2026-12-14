# Exact nine-form theta integral on the planar family

Use the [four planar labels and six transverse forms](README.md#six-transverse-waves-and-four-planar-labels).
The two strict cochains are **linearly independent** even on these
inputs. With the [unrooted heat convention](../../../../collaboration/five_theta/README.md#scope-of-the-coefficient),
the full two-loop term and the cubic curvature term restrict to
$$
  -\frac{323g^5\hbar^2}{1366386278400\,\pi^{10}}WRV,
  \qquad
  -\frac{3g^4\lambda^3}{80}WRU.
$$
Here $R$ is the alternating planar polynomial, $W$ the determinant
of the three transverse potentials on the planar form slots and
$U,V$ the polarizations of the cube of the second trace and the square
of the third trace. The [two explicit boundaries](README.md#explicit-primitives-at-the-two-loop-weight)
realize both directions separately. Thus the independence is a statement
about representatives, with no inference of a residual obstruction
in cohomology.

The first test in that note kills every theta integrand by rank.
On the second, use
$$
 p_0=(1,0),\quad p_1=(0,1),\quad p_2=(2,3),\quad p_3=(-3,-4)
$$
before the transverse correction. The polarized value has
$W=1$, $R=2880$, $U=0$, $V=72$. For each of the three ordered pairs
of momentum and potential
$$
 (e^2,e^3),\quad(e^3,e^4),\quad(e^4,e^2)
$$
take two identical, independently labelled copies. The shape means
below include the determinant and the full numerator before the
scalar kernel and the symmetry division. The last column includes
both and removes $\pi$.

| Shape | Mean | Scalar denominator | Symmetry | Weighted |
|---|---:|---:|---:|---:|
| 166 | $3516327936/52003$ | 158400 | 4 | $138744/1300075$ |
| 256 | $17631323136/482885$ | 285120 | 2 | $1700552/26558675$ |
| 346 | $7359773184/482885$ | 332640 | 2 | $4259128/185910725$ |
| 355 | $47689537536/2414425$ | 798336 | 4 | $3449764/557732175$ |
| 445 | $1796696064/482885$ | 997920 | 4 | $1559632/1673196525$ |

Their sum is $1292/6435$. Multiplying by $-g^5\hbar^2/(4096\pi^{10})$
gives $-323g^5\hbar^2/(6589440\pi^{10})$ on this test. Equivalently,
divide by $2880\cdot72$ to get the coefficient of $WRV$ above.
Replacing $p_2$ by $(2,4)$ and rebalancing gives
$R=14160$. Re-evaluating the complete integrals multiplies each of
the five answers by $59/12$.

## Ordered contractions

Use the three paths $A,B,C$ in that order, oriented from the
initial to the final endpoint. Their momentum columns are
$(p,0),(p,p),(0,p)$, respectively. Choose the four planar labels
in the ten interior positions in all $10!/6!=5040$ ways. There
is only one external odd letter, with polarization $-e_1$. Thus
there is no exterior permutation sign from the external vector
list. Use the determinant in vertex order.

The [index count](README.md#six-transverse-waves-and-four-planar-labels)
applies to each complete flow numerator. The six transverse slots
each supply a column of the determinant and one factor of their
own momentum through the [two-form rule](../../../../collaboration/gamma_ward.md).
There are no spare transverse momentum powers. Consequently only
the planar momenta enter internal currents apart from the one
necessary factor at a transverse insertion itself. With initial
currents fixed, take the coefficient linear in that local transverse
momentum in the full vertex. At a cubic interior vertex the incident
currents supplied to the differentiated letters are $y,-y-q,q$
where $q$ is the external momentum and $y$ includes the planar
prefix. Thus this local extraction includes the outgoing-current
shift as well as differentiation of the external potential.
All other transverse currents and the transverse balancing correction
on the planar labels drop out. In particular each summand after the
vertex sum has degree at most eight in the initial currents, from
$7+2\cdot5-9=8$ internal derivative slots.

For the determinant, reorder the rows to put all four planar rows
first and the two rows for each transverse direction together. Moving
the two planar rows from the second block past three transverse rows
is even. Pairing the transverse rows needs three further transpositions,
giving a minus sign. Sort the columns by the four planar labels then
the three transverse types. Each transverse type must occur on
different paths, in which case its two-by-two determinant is $+1$
in path order. The result is minus the planar four-by-four determinant
times the sign of sorting the ten labels, keeping ties stable. Each
such word counts $2^3$ labelled placements.

For each choice of the transverse subset on one path, antisymmetrize
that path's matrix product over the orders of its subset. Combine the
three path products only when each type occurs twice, with the sign of
sorting the word that is increasing within each transverse subset.
The four allowed field orientations at each vector position come
from [the original ordered Wick words](../../../../collaboration/five_theta/check_physical.cpp).
Contract each triple of path matrices against the two full endpoint
tensors and apply the sign of the list of tails of the thirteen odd
edge contractions. In particular the $1/6$ of each cubic vertex is
retained, with exact division checked after its letter sum.

The replay additionally performs 74 pointwise checks across the
two frames. Each check takes all $6!/(2!)^3=90$ transverse words,
the full conserving shift and nonzero transverse components of the
initial currents. It multiplies the direct ten-by-ten determinant by
the original untruncated Wick contraction. This sum equals the
compressed polynomial at the same planar currents. The checks include
all shapes and both zero and nonzero totals.

## Exact moments

For a path $P$ of length $n_P$ let $Q_j$ be its planar prefix
before edge $j$. Its resistance mean $m_P$ is the sum of the
prefixes with uniform simplex weights. The three means are independent.
Use [the conductance law](../../../../collaboration/endpoint_moment.md)
with independent Dirichlet vector $w$ of parameters $13/2-n_P$.
For $M=m_A+m_B+m_C$, the initial currents are
$\ell_P=w_PM-m_P$. Keep $\ell_A,\ell_B$ and set
$\ell_C=-\ell_A-\ell_B$. The code expands the polynomial in these
four independent planar coordinates. Expand each power by the
binomial theorem in the two terms of $\ell_P$ and then expand the
powers of $M$. The only expectations needed are
$$
 \mathbb E(w_A^i w_B^j)=
 \frac{(13/2-n_A)_i(13/2-n_B)_j}{(13/2)_{i+j}},
$$
$$
 \mathbb E(m_{Px}^a m_{Py}^b)=
 \frac{a! b!}{(n_P)_{a+b}}[s^a t^b]
 \prod_{j=1}^{n_P}
 \frac1{1-sQ_{jx}-tQ_{jy}},
$$
where $(x)_d=\prod_{j=0}^{d-1}(x+j)$. The second identity follows
by multinomial expansion and the factorial moments of uniform
simplex weights. The implementation uses the product of $13,15,\ldots,27$
for the common conductance denominator and the least common multiple
of $\prod_P(n_P)_{d_P}$ for $\sum_P d_P=8$ for the path denominator.
This covers all lower degrees by divisibility. Final sums use GMP
integers and rationals. The replay enables signed overflow traps for
the fixed-width intermediate integer operations.

~~~sh
g++ -std=c++17 -O3 -ftrapv theta.cpp -lgmpxx -lgmp -o /tmp/planar-nine-theta
python3 -B theta.py /tmp/planar-nine-theta | cmp - theta.json
~~~

The [independent integration](../../../../../../notes/reviews/2026-12-13-planar-nine-theta.md)
uses ordered path tails and eliminates the negative current terms
with the conductance sum.
