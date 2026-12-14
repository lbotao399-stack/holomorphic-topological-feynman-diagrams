# Exact shifts of integrated Wilson moments

Fix one marking in [the fourth-order table](jets.md), before color
summation and with no factors from lower couplings. The periods
themselves obey strong relations in the derivative orders. In
particular a constant-coefficient linear recurrence for a function
of several jet indices is the same as a polynomial in their
commuting forward shifts that kills it identically on the
nonnegative grid.

**Claim.** Keep one test power $p$ fixed at any positive integer.
Let $j_i$ be the derivative order at slot $i$, $J=\sum_i j_i$ and
$q=4+J-p$. Use zero for $q\le0$. For $q>0$ divide the integrated
scalar by $p!q!$. On **45 markings for either choice of fixed test**
we determine the entire ideal of such recurrences and exact finite
matrix ranks. This includes every independent even derivative order
and also arbitrary subgrids. For 19 markings there is a strict sign
at every nonvanishing split and an exact large-order rate, uniform
even when both test powers grow.

## From the network to full support

Use $\sigma=z,\ \tau=1$ in [formula (1)](jets.md#the-numerator-before-choosing-a-word),
with the sources interchanged if fixing the second power.
Include the two split positions in the integration. Put
$$
          u_i+zv_i=-L_i/Y,\qquad
          Q(z,1)=\sum_{a=0}^2 Q_a z^a.
$$
Here the $v_i$ denote spoke currents. Keep $v$ without subscript
for the number of bulk vertices. The currents $u_i$ are induced
by a unit source at the second test and the $v_i$ by a unit
source at the first test. Both discharge at the common ground.
Every current is strictly positive by the discrete maximum
principle on the connected bulk and
$\sum_i u_i=\sum_i v_i=1$ by current conservation.

Multiply the normalized moment by the fixed factor
$-2^{v+1+\mathbf1_{\{l=3\}}}\epsilon\pi^3$ and denote the result by
$M_j(p)$. The sign introduced by each derivative cancels that
of its current. With $d\alpha$ the positive measure on the
resistance chart with any one resistance fixed, the exact formula is
$$
 \begin{aligned}
 d\mu&=\frac{\alpha_x\alpha_y\,ds\,dt\,d\alpha}
               {X\sqrt H\,Y^{11/2}},\\
 M_j(p)&=[z^{p-1}]\int Q(z,1)\prod_i(u_i+zv_i)^{j_i}\,d\mu .
 \end{aligned}                                                     \tag{1}
$$
The three $|Q_a|$ are integrable by the base cases of the
[absolute estimate](../links.md#joint-decay-estimate). Thus all
polynomial moments are well defined, including after shifts.

The vector $u$ fills the open simplex **exactly**. Use original
unsuppressed resistances and fix one internal edge to one.
Prescribe arbitrary $u_i>0$ with sum one. On the bulk alone take
any positive internal resistances. Send one unit into the second
test, removing $u_i$ at the bulk end of spoke $i$. The total
injection vanishes. Solve the ordinary connected network for the
potential up to a constant, adding a common constant large enough
for every potential to be positive. Set each spoke resistance
equal to its incident potential divided by $u_i$. This extends
the solution with ground potential zero and gives precisely the
prescribed currents. Every nonempty relatively open simplex set
has nonempty open preimage. The same holds for
$(u+zv)/(1+z)$ at any fixed $z\ge0$ by splitting the unit input
between the tests. Moreover the closure of the joint image
contains $(u,u)$ for every $u$ in the **closed** simplex.
Indeed take the common constant to infinity in this construction.
For the other source, each internal current has magnitude at most
one by cutting at an intermediate potential. Internal potential
differences remain bounded. The outward currents are potentials
divided by the same spoke resistances and sum to one. As the common
constant grows, these currents therefore converge to $u$. Boundary
vectors follow by taking closures.

## Signs and scope

The [exact certificate](shift.json) rows are in the order of
the [markings](jets.json). They give the index, pair in reanchored
order, graph, factor $-\epsilon$, then the three signs in order
$a=0,1,2$ **before** any interchange of the two sources. To recover
the physical sign multiply a moment sign by $-\epsilon$. A zero
denotes an identically zero coefficient. The signs $+,-$ are
strict throughout the open positive domain. The character ? makes
no assertion.

To verify a sign, remove the common positive powers of $Y$
indicated by the [divisibility proof](jets.md#uniform-sharpness-certificates)
before the exceptional third cancellation, so one power on
graphs 3 to 6 and two on graphs 1 and 2. Use Bernstein coefficients
of bidegree $(a,2-a)$ in the two splits and ordinary monomials in
the resistances. Check that every nonzero coefficient has the
same sign. The complete test gives the following numbers of
markings with one strict sign on the indicated nonzero entries
and at least one such entry.

| Entries | Number |
|---|---:|
| $0$ or $2$ separately | 42 each |
| $1$ | 23 |
| $0,1$ or $1,2$ separately | 21 each |
| $0,1,2$ | 19 |

For the recurrence theorem only the first nonzero entry is needed.
Read from the appropriate end. There are 42 markings with strict
sign at $a=0$ and three further markings with $Q_0=0$ and strict
sign at $a=1$, in either orientation. In these 45 cases write
$e$ for the least exponent with nonzero coefficient. For the
19 uniformly signed markings the integral in (1) has that strict
sign whenever there exists an $a$ with $Q_a\ne0$ and
$0\le p-1-a\le J$. This follows directly from strict positivity
of all currents. The same rule uses only entries $0,1$ if
$p\le2$, or $1,2$ if $q\le2$.

## All constant recurrences on arbitrary derivative grids

Take a marking with strict sign at the first nonzero entry $e$.
Use any shifts $j_i=b_i+m_i k_i$ for fixed $b_i\ge0$ and
$m_i\ge1$, with each $k_i$ ranging independently over the
nonnegative integers. Write $T_i$ for increasing $k_i$ by one.
Define the polynomial
$$
 R(T)=\prod_{\omega_i^{m_i}=1\ \text{for every }i}
 \left(1-\sum_i\omega_i T_i^{1/m_i}\right), \qquad
 D=\frac{\prod_i m_i}{\min_i m_i}.
$$
The product is over all tuples of roots of unity. It is invariant
under each change of root and rational by Galois invariance.
It has degree $D$ by the total degree bound in the root variables
and the pure power for any minimum stride. Stride one everywhere
gives $1-\sum T_i$. Even derivatives with stride two give degree
four on three slots and degree eight on four.

For $p\le e$ the sequence is zero. Otherwise set $h=p-e$.
Then, over either the rationals or the complex numbers,
$$
 \boxed{\ \text{annihilator of } M_{b+mk}(p)=(R^h)\ }.             \tag{2}
$$
Here the parentheses denote the ideal of all multiples and
$b+mk$ is interpreted entry by entry.

First a polynomial $A(T)$ vanishes on every
$T_i=u_i^{m_i}$ of the open simplex if and only if $R$ divides
it. Indeed $A(x_i^{m_i})$ then vanishes on an open part of
$\sum_i x_i=1$, so it is divisible by $1-\sum x_i$ by ordinary
division. Invariance gives all the other distinct linear factors.
Their product divides it, and the quotient remains invariant,
so is a polynomial in the $x_i^{m_i}$.

A shift polynomial inside (1) acts by substituting
$T_i=(u_i+zv_i)^{m_i}$. At these arguments
$$
 R=-z\!\!\prod_{\omega\ne(1,\ldots,1)}
        \left(1-\sum_i\omega_i(u_i+zv_i)\right).
$$
The product at zero is strictly positive on the open simplex.
Nonreal factors pair by conjugation and the real tuples give
positive factors since some sign differs. Alternatively use
$\operatorname{Re}\sum_i\omega_i u_i<1$ on every nontrivial tuple.
Thus $R^h$ kills the sequence. If $P=R^aA$ with $R\nmid A$
and $0\le a<h$, test it against the further shift polynomial
$R^{h-1-a}\overline A$. At $k=0$ the resulting value is
$$
 (-1)^{h-1}\int Q_e\prod_i u_i^{b_i}
   \left(\prod_{\omega\ne(1,\ldots,1)}
                 (1-\sum_i\omega_i u_i)\right)^{h-1}
   |A(u_i^{m_i})|^2\,d\mu .
$$
It is nonzero by the strict sign, the divisibility test and full
support. This proves (2).

For $d\ge0$, take the matrix with columns indexed by nonnegative
multi-indices of total degree at most $d$, rows through degree
$d+(h-1)D$, and entries $M_{b+m(k+k')}(p)$ for row and column
indices $k,k'$. Its exact rank is
$$
             \binom{d+l}{l}-\binom{d-hD+l}{l},                  \tag{3}
$$
where the second term is zero for $d<hD$. Indeed the polynomial
used to test a column relation in the proof above has degree at
most $d+(h-1-2a)D$. The nullspace thus consists precisely of
multiples of $R^h$ through degree $d$. In particular no finite
rank bound holds as $d$ grows. The shift $1-\sum T_i$ at unit
strides has a simple interpretation even without a sign check.
Applying it to the moment at fixed $p$ gives minus the moment at
$p-1$, by the identity $\sum(u_i+zv_i)=1+z$.

## Rate with varying test powers

For every uniformly signed marking and every sequence of nonzero
splits as $J\to\infty$,
$$
 \boxed{\lim_{J\to\infty}
 \left(\frac{\binom J{j_1,\ldots,j_l}|M_j(p)|}
             {\binom{J+2}{p-1}}\right)^{1/J}=1 .}              \tag{4}
$$
No limit of the individual fractions $j_i/J$ or $p/J$ is required.

For the upper bound homogenize (1) by replacing $z,1$ by
$\lambda,1-\lambda$ at $\lambda=(p-1)/(J+2)$. The selected
binomial mass is at least $1/(J+3)$ since it is a mode, including
the endpoints. The multinomial mass from the product of currents is
at most one since $(1-\lambda)u+\lambda v$ is a simplex vector.
Thus the quantity inside parentheses is at most
$(J+3)\int\sum_a |Q_a|\,d\mu$.

For the lower bound let $0<\delta<1$. For any simplex vector $r$
there is a nonempty open set of assignments where simultaneously
$u_i,v_i>(1-\delta)r_i$ for all $i$. This follows from the joint
closure and strict positivity. The inequalities can be kept on
a product of open neighborhoods of the assignments and $r$.
Compactness of the closed simplex gives a finite list of such
assignment sets that works for every $r$. The minimum of the
integrals of $|Q_a|$ over this list and all nonzero coefficients
is a strictly positive constant $c_\delta$. Use $r_i=j_i/J$
and any admissible $a$ with $Q_a\ne0$. The corresponding contribution
to $|M_j(p)|$ is at least
$$
 c_\delta(1-\delta)^J
        \binom J{p-1-a}\prod_i r_i^{j_i}.
$$
The ratio of this binomial coefficient to $\binom{J+2}{p-1}$
is at least $1/((J+2)(J+1))$ by factorial cancellation.
The multinomial probability at its own proportions is at least
$(J+1)^{-l}$. Indeed transferring one count from a coordinate
above its prescribed count to a deficient one increases the
probability whenever positive. Use $0^0=1$. Taking roots and then
letting $\delta$ decrease to zero proves (4).

## Exact controls

The [replay](shift.py) constructs all 102 rows and tests the two
conservation identities before assigning the resistances. It
prescribes positive currents at each source on each of the 42
shapes, solves the internal voltage system by exact rational
elimination, reconstructs the split edges and reproduces all
84 prescribed vectors from the independent cycle formulas.
For shapes 120 with pair $1,2$ and 444 without a sign, it also
places unit masses on 80 such positive assignments per shape.
The resulting discrete analogues test (3) on ten matrices up to
$1001\times15$ by ranks modulo $1000000007$. Their upper bounds
follow from the formal shift identity. For each test,
**finite_ranks** lists the common stride, $h$, $d$, row count,
column count and rank. These are exact controls on the recurrence
and ranks. The continuum statement uses the full support argument.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B shift.py | cmp - shift.json
~~~
