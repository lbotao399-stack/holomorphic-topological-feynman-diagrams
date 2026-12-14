# Half-integer tetrahedron by a single momentum cut

[period.py](period.py) takes the six Schwinger indices in the edge order
$01,02,03,12,13,23$. Give it positive integers and exact fractions with
one half-integer edge. For $q$ half-integral, the two returned fractions
are the coefficients of $\pi$ and $\pi^3$ in the projective integral

$$
I_q(\alpha)=\int_{\Delta}
\frac{\prod_{i=0}^5 t_i^{\alpha_i-1}}{U^q}\,\Omega .
$$

Here $U$ sums the monomials of edges omitted by spanning trees, and
$\Omega$ removes the common scale. The domain is $\sum_i\alpha_i=3q$,
$0<\alpha_i<q$ and sum strictly above $q$ on each triangle. These are
all strict face inequalities. Among proper subsets with cycles, a
triangle has cycle rank one, adding one edge keeps the rank at one,
and a five-edge subset has rank two.

For example,

~~~python
from fractions import Fraction
from period import period
a, b = period((Fraction(3,2), 1, 1, 1, 1, 2), Fraction(5,2))
assert (a,b) == (4, Fraction(-1,3))
~~~

The [position-space result](../../../circuit-general/three-point-periods/README.md)
already establishes the two-channel bound. The cut below computes many
different powers by caching a terminating triangular recursion, including
the cases where naive integer specialization divides by zero.

The [square-root formula](../../../circuit-general/tetrahedral-residue/odd.md)
gives the cubic coefficient directly. Its first cancellation with both
endpoint sums high occurs at denominator power $17/2$.

## Cut and normalization

Relabel the half-integer edge to $01$, with index $f$. Name the
remaining five powers $a,b,c,h,e$ in the order $02,03,12,13,23$.
The dimension at the requested value is $d=2q$. Put
$S=a+b+c+h+e$ and $n=S-d=q-f$, a positive integer.
Give the cut graph unit external momentum $p$ and define

$$
K_D(a,b,c,h,e)=
\int\frac{d^D k\,d^D l}{\pi^{D}
 (k^2)^a ((p-k)^2)^b (l^2)^c ((p-l)^2)^h ((k-l)^2)^e}.
$$

The cut fixes the normalization as

$$
I_q=\frac{\Gamma(f)\Gamma(a)\Gamma(b)\Gamma(c)\Gamma(h)\Gamma(e)}
{\Gamma(q)} K_d(a,b,c,h,e).
$$

Indeed, write $U=t_{01}U_0+V$ with $U_0$ the cut graph polynomial.
The $t_{01}$ integral produces
$\Gamma(f)\Gamma(n)U_0^{-f}V^{-n}/\Gamma(q)$.
Gaussian integration in the cut graph gives
$U_0^{-q}\exp(-V/U_0)$ before its scale integral. That integral gives
$\Gamma(n)(U_0/V)^n$ and the five Schwinger gamma factors give the
displayed relation. The prefactor is rational at the requested $q$.

## Recursion and the two terminal products

Take $D=d+z$ and $Q=D/2$ with $z$ a dimension regulator.
Integration of the divergence with vector $k-l$ in the $k$ variable
gives, suppressing the subscript $D$,

$$
\begin{aligned}
(D-a-b-2e)K(a,b,c,h,e)
={}&a\big[K(a+1,b,c,h,e-1)-K(a+1,b,c-1,h,e)\big]\\
 &+b\big[K(a,b+1,c,h,e-1)-K(a,b+1,c,h-1,e)\big].
\end{aligned}
$$

For example $2(k-l)\cdot k=(k-l)^2+k^2-l^2$. The same identity follows
inside the Schwinger Gaussian, where the divergence gives $D$ times
the Gaussian and differentiation of each edge exponential inserts the
corresponding parameter. This derivation applies on a common convergence
region with variable indices and extends meromorphically. In ordered
Schwinger sectors both $U_0,V$ factor into monomials times positive
analytic units by the tree and two-forest expansions. Taylor subtraction
at each coordinate face gives the continuation. The zero-index boundary
is the omitted propagator, equivalently the limit of the normalized
Schwinger weight $t^{s-1}/\Gamma(s)$ at $s=0$. The strict initial
inequalities ensure regularity of the requested integral at $z=0$.

This is the triangular recursion used for the
[doubled kite](../../../../deepen/o3/higher_orders/four_loop_reduction/doubled_kite.py).
It decreases $c+h+e$ by one and preserves $S$.
Write the two-propagator integral at unit momentum as

$$
G(i,j)=\frac{\Gamma(i+j-Q)\Gamma(Q-i)\Gamma(Q-j)}
{\Gamma(i)\Gamma(j)\Gamma(D-i-j)}.
$$

It follows by one Gaussian and one beta integral. At $e=0$ the
answer is $G(a,b)G(c,h)$. At $c=0$ it is $G(h,e)G(a,S-a-Q)$,
and at $h=0$ it is $G(c,e)G(b,S-b-Q)$.

Choose the two common factors

$$
X=G(1,1),\qquad
Y=\frac{\Gamma(S-D)\Gamma(Q-1)\Gamma(z)}
{\Gamma(S-1-Q)\Gamma(3Q-S)} .
$$

Every node is $K_D=A(z)X^2+B(z)XY$ with rational $A,B$. To obtain
the boundary coefficients set $H(i,j)=G(i,j)/X$ and
$R(i)=G(i,S-i-Q)/Y$. Their starting values and recursions follow
by the gamma recurrence,

$$
\begin{aligned}
H(1,1)&=1,&
\frac{H(i,j+1)}{H(i,j)}
 &= \frac{(i+j-Q)(D-i-j-1)}{j(Q-j-1)},\\
R(1)&=\prod_{t=1}^{n-1}(z-t)^{-1},&
\frac{R(i+1)}{R(i)}
 &=\frac{(z+i-n)(S-i-1-Q)}{i(Q-i-1)} .
\end{aligned}
$$

Use symmetry to increase either index of $H$. All denominators here
are regular at zero because $d$ is odd. The only remaining issue is
how many Taylor coefficients the triangular recursion needs.

## Why one extra pole slot always suffices

At a recursion node write $T=D-a-b-2e$. A step decreasing $e$
increases $T$ by one. A step decreasing $c$ or $h$ decreases $T$ by
one. Fix the number of each of the four step types and the last step
on a path ending at the first zero index. The numerator weight is
independent of order. It is a sign times the rising factorials of
$a,b$ for their respective numbers of increments. With the last
step fixed, every ordering of the prefix is admissible because only
the final decrement can reach a zero. Each ordering of the up and
down steps occurs with the same multiplicity.

For $u$ up and $v$ down steps, sum the products of inverse denominators
over those orderings. Splitting according to the last step gives the
following identity by induction from $W_{0,0}=1$,

$$
W_{u,v}(T)=
\frac{W_{u-1,v}(T)}{T+u-1-v}
+\frac{W_{u,v-1}(T)}{T+u-v+1}
=\binom{u+v}{u}\frac{T+u-v}{\prod_{j=-v}^{u}(T+j)} ,
$$

where a negative subscript contributes zero. For a prefix of this
length, the remaining final step multiplies by $1/(T+u-v)$.
The resulting denominator is a product of **distinct** linear factors.
The endpoint coefficients $H,R$ are regular, so $A,B$ have at most
simple poles at every node.

The code stores $zA,zB$ through the quadratic term at the requested
node. Division by a factor nonzero at zero preserves the requested
width. Division by $z$ asks each child for exactly one extra term,
tests the vanishing constant and shifts down. This gives an exact
finite calculation, even along paths that meet the same singular
denominator repeatedly.

## Specialization

Write $d=2m+1$ and $g(j)=\Gamma(j+1/2)/\sqrt{\pi}$ for integer $j$.
The two needed rational constants are

$$
x=\frac{g(m-1)^2g(1-m)}{(d-3)!},\qquad
y=\frac{g(m-1)(n-1)!}{g(m+n-1)g(m-n)}.
$$

They give $X(0)=\pi^{3/2}x$ and
$\operatorname{Res}_{z=0}Y=\pi^{-1/2}y$.
The evaluator requires the constant of $zA$ and the constant and
linear coefficients of $zB$ to vanish. Indeed the double pole
forces the constant of $zB$ to vanish. The remaining simple pole has
separate rational coefficients of $\pi$ and $\pi^3$, which must
vanish because $\pi^2$ is irrational. Thus only two Taylor
coefficients remain in the answer,

$$
K_d = \pi\,xy\,[z^2] (zB)+\pi^3 x^2\,[z] (zA).
$$

The code checks those three cancellations for every returned value.

## Verification

Run `python -B check_period.py` in this directory. The
[checker](check_period.py) exhausts all **56,189** convergent
tetrahedron orbits under vertex permutations from $q=5/2$ to $25/2$.
It certifies positivity by rational bounds from
$\pi=16\arctan(1/5)-4\arctan(1/239)$ and the alternating remainder.
The [receipt](period_checks.json) records counts and exact table
digests. The independent [one-star evaluation](../../../circuit-general/cores/odd_three_point.py)
matches 1,210 cases, exhausting all orbits through $13/2$.
The older [momentum reducer](../../../circuit-general/cores/halfq.py)
agrees on all 29 orbits at $5/2$ and $7/2$. The 1,210 cases also
pass all 24 vertex relabelings, including all six placements of the
exceptional edge.

For each orbit through $23/2$ let $C$ range over the 16 spanning-tree
complements, and let $\mathbf 1_C$ add one to each power in $C$.
Expanding $U/U$ gives the first identity, and integration by parts
in $t_i$ at a fixed exterior projective gauge gives the second,

$$
\sum_C I_{q+1}(\alpha+\mathbf 1_C)=I_q(\alpha),\qquad
q\sum_{C\ni i} I_{q+1}(\alpha+\mathbf 1_C)=\alpha_i I_q(\alpha).
$$

Every raised term is bounded by the convergent original density.
All 34,129 dimension equations and 204,774 marked-edge equations pass.
