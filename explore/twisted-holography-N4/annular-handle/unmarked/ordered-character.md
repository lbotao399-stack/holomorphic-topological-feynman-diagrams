# Sharp length of ordered trace data for every fan order

The [one-loop obstruction](character-contact.md) concerns arbitrary
nonlinear processing of the single-graviton character. Here we
permit additional, explicitly ordered color data and find the
exact length needed uniformly in the rank.

For an odd matrix superfield $C$ use the even matrix
$$
     M=(a\cdot\partial_\theta+h\cdot\partial_x)C
$$
with commuting triple $a$, odd tangent pair $h$, and arbitrary
evaluation point in tangent and odd coordinates. In this section
$x$ in $\partial_x$ stands for both tangent coordinates. Allow
independent arguments on the different matrices and use all
coefficients of
$$
           \mathcal F_k=\operatorname{Tr}(e^{M_1}\cdots e^{M_k}).
$$
Setting some directions to zero includes all shorter traces.
We also allow products and tangent Taylor coefficients. The
length is the number of independently ordered slots in a
single trace. A power at the same slot counts once. At length
one this is exactly the [single character](bulk-gravitons.md).

**Theorem.** For each $n\ge1$, every $Q_n$ on an ordinary
product of single gravitons is a polynomial in the coefficients
of $\mathcal F_{n+3}$. No smaller length suffices uniformly
in $N$. Already at $N=n+3$ we give two superfield configurations
over an exterior algebra with all data through length $n+2$
identical and a nonzero difference of the $Q_n$ responses.
At $N=2(n+3)$ only two odd constants are needed. Both witnesses
work in all larger ranks by padding and use traceless fields.

This is a statement about **which data determine a cochain**.
We use the physical [D3 fan](../../../../sources/LLC_main.tex#L3972).
The extra ordered traces have not been derived from source-free
closed vertices. They generally do not have the symmetry of
the single character.

## Why this many slots suffice

Use a generating graviton $\operatorname{Tr}((U C)^p)$ with
$U=a\cdot\partial_\theta+h\cdot\partial_x$. The odd operator
satisfies $U^2=0$. Contracting two spokes on the same graviton
vanishes. Each hit leaves at least two factors in the same three
odd differences, as in the [single-graviton proof](../../../../sources/LLC_main.tex#L4128).
Taking any component after this identity, including a tangent
Taylor coefficient, preserves it. Thus the $m=n+1$ spokes
hit different graviton factors.

For one hit, test the coefficient by integrating against a
tangent and odd test function, allowing derivatives of a delta
function in the tangent variables. Vary the trace before taking
the coefficient. The integrand varies by
$p\operatorname{Tr}((U C)^{p-1}U\delta C)$. Integrating $U$
by parts hits only the test since $U(U C)=0$. This leaves one
matrix power for each spoke, at that spoke's own point.
The two endpoint jets of the fan are each derivatives of a
first tangent derivative of $C$ and therefore need one slot
each. The color chain joins these $m+2$ matrices in a nested
commutator trace, by invariance of the trace pairing. Expanding
the commutators gives ordered words. Their coefficients, including
derivatives from tests or endpoint displacements, are read by
polarizing the $m+2$ independent arguments in $\mathcal F_{m+2}$
before setting points equal. A higher power in any one slot
is read by scaling that direction. Odd components use the
graded coefficient rule. Unhit gravitons supply separate
length-one traces. This proves the upper bound, since each
fixed Taylor coefficient uses only finitely many rational
fan moments.

## A family with all shorter characters constant

We first work at rank $2L$, $L=n+3$. Divide the colors into
$L$ two-dimensional blocks. A matrix supported at block position
$(i,i+1)$, with indices cyclic, will be called an arrow. In
trace multiplication the arrows have to occur in cyclic order.
Arrange $L$ of them in the order
$$
                 U,\ S_1,\ldots,S_n,\ V,\ S_{n+1}.              \tag{1}
$$
Here $U,V$ are matrix profiles, separate from the differential
used in the upper bound. Write the tangent coordinates as $x,y$
dual to the physical dotted derivatives, using the same convention
in the displacements. Assign coordinate $y$ to the two transitions
into and out of $V$, and $x$ to every other transition.

At $z=(x,y)$ let each arrow's nonzero block be the column
$(1,z_{\rm in})^t$ times the row $(z_{\rm out},-1)$, where
the subscripts select the coordinates assigned to the incoming
and outgoing transitions. Thus in any product of successive
arrows the transition factor is
$$
                         z_{\rm out}-z'_{\rm in}.               \tag{2}
$$
Additionally multiply $U$ by $x^{\max(n-3,0)}$ and $V$ by
$y^{\max(n-3,0)}$. In particular $U=U(x)$ and $V=V(y)$.

Select $m=n+1$ distinct positions $z_j$ by the following list.
$$
 \begin{array}{c|c}
 n& (z_1,\ldots,z_m)\\ \hline
 1 & ((1,1),(0,0))\\
 2 & ((0,-1),(-1,0),(0,0))\\
 n\ge3 & z_j=(m-j,0)
 \end{array}
$$
Write $\ell_j$ for the Lagrange polynomials on these positions
in the single variable $x-2y$, which separates them.
Use the profiles
$$
 \begin{aligned}
     S(z)&=\sum_{j=1}^{m}\ell_j(x-2y)S_j(z),\\
     c(x,y)&=\xi\int_0^x U(t)\,dt+\eta\int_0^y V(t)\,dt,\\
     C(x,y,\theta)&=\mathrm i g c(x,y)+\theta_1 S(x,y)
 \end{aligned}                                                 \tag{3}
$$
with odd constants $\xi,\eta$. Thus $\gamma^1=S$ and the
other scalar and all partner and top fields vanish.

At a common argument, (2) gives $S^2=0$ and all products
between different members of $S,U,V$ vanish in either order.
In the square of $dC$, the cross terms between $S$ and its
derivatives vanish by differentiating $S^2=0$. The derivative
terms multiplied together have $\theta_1^2=0$. The cross terms
of $dx\,\xi U$ with $\partial_y S$ vanish by differentiating
$US=SU=0$ in $y$, since $U$ is independent of $y$. The
$\partial_x S$ terms there have $dx^2=0$. The same argument
applies to $dy\,\eta V$. Thus **$(dC)^2=0$ identically**.
Each exponential is $I+M$. Every nonconstant trace on fewer
than $L$ slots vanishes even at independent points, since
the directed cycle cannot close. All these characters, and
every Taylor coefficient, agree with $C=0$.

## Exact response on ordinary products

Use the length-two gravitons
$$
 \begin{aligned}
  G&=\tfrac12\operatorname{Tr}((\gamma^1)^2),\\
  J_1&=\operatorname{Tr}(\beta_1\gamma^1-\beta_2\gamma^2),
   &J_i&=\operatorname{Tr}(\beta_i\gamma^1)\quad (i=2,3),\\
  K&=\operatorname{Tr}(b'\gamma^1+\beta_3\beta_2),
   &b'&=b/(\mathrm i g).
 \end{aligned}
$$
For $A_i=\partial_{\theta_i} C$, the first partner is
$-[\theta_3]\operatorname{Tr}(A_1 A_2)$ and the last input
is $[\theta_1\theta_2]\operatorname{Tr}(A_3 A_1)$.
The other two partners occur in $\operatorname{Tr}(A_1^2)$.
At $n=1$ use the ordered product $G,J_1$ and at $n\ge2$
use $J_1,J_2,J_3$ followed by $n-2$ copies of $K$. Denote
the resulting product with displacements $z_1,\ldots,z_m$
by $O$. The products at displacements are generating series
for ordinary jet products. Apply the operation first and
evaluate on (3) afterwards. The evaluation here is polynomial
in the displacements, since all the fields in (3) are polynomial.
Thus any nonzero value detects at least one finite Taylor
coefficient at the origin.

With $\tau=1/2$ the exact answer is
$$
 \boxed{\displaystyle
   [\xi\eta]\,(Q_n O)\big|_{(3)}=
   \frac{(-1)^n g^2\tau^n}{(32\pi^2)^n}
   \begin{cases}
     1/36 & n=1,\\
     1/54 & n=2,\\
     1/(n^2 n!) & n\ge3.
   \end{cases}}                                                 \tag{4}
$$

### Common odd coordinates and color order

Each of the $m$ factors must be hit once. On (3) the surviving
choice is the scalar derivative in $G$, the $\beta_i$ derivative
in $J_i$, and the $b'$ derivative in $K$. At the common
$\theta$ these give respectively $-\theta_2\theta_3$,
$-\theta_i$ and $-1$, by the [variational formula](../../../../sources/LLC_main.tex#L4790).
The factor $1/2$ in $G$ cancels the two possible choices.
Every contracted trace leaves $\tau$ times the color components
of $S_j(z_j)$. The total odd factor in input order is
$(-1)^m\theta_1\theta_2\theta_3$. The even variational
derivatives preserve this sign under all path assignments.
The two outputs thus use only $C|_{\theta=0}=\mathrm i g c$.

For a permutation $\sigma$ of the $m$ inputs write $W_j=S_j(z_j)$.
With the first endpoint on $U$ and the second on $V$ let $P,Q$
be respectively the $x$ coordinate of the first endpoint and
the $y$ coordinate of the second, computed from the
[displacement formula](../../../../sources/LLC_main.tex#L2612)
in path order $\sigma$. The pure derivative orders on $c$
give $U^{(n-1)}(P)$ and $V^{(n-1)}(Q)$. Mixed derivatives
vanish. With $\operatorname{ad}_W Z=[W,Z]$, the color trace
to integrate is
$$
 \operatorname{Tr}\left(
  U^{(n-1)}(P)
  \operatorname{ad}_{W_{\sigma(1)}}\cdots
  \operatorname{ad}_{W_{\sigma(m)}} V^{(n-1)}(Q)
 \right).                                                       \tag{5}
$$
In component coordinates $C_{ADR}$ as a matrix on row $D$
and column $R$ equals $\mathrm i(\operatorname{ad}_{t_A})_{DR}$.
Hence the chain with the $m$ trace factors gives
$\mathrm i^m\tau^{m-1}$ times (5). Together with $(-1)^m$,
the two ghost factors $-g^2$ and the fan prefactor
$(-1)^n\mathrm i^m/(2(32\pi^2)^n)$ this gives
$$
                   \frac{(-1)^{n+1}g^2\tau^n}{2(32\pi^2)^n}.  \tag{6}
$$
The reversed endpoint choice has the additional sign
$(-1)^m$ from reversing spin and odd ghost order. It has
the same summed integral. Indeed reversing the path reverses
the chain with sign $(-1)^m$ by skew adjointness. The path
reversal preserves the projective fan integral by relabeling
its edges. We also evaluate the two low orders directly below.

In (5) only (1) survives. The left actions must occur in the
order $W_1,\ldots,W_n$ and the single right action is $W_m$.
It contributes a minus. There are $m$ possible places for this
right action. The reversed endpoint case instead has $n$ right
actions, giving the same sign after the spin and ghost factor.
It remains to integrate the scalar transition products.

### The three moment calculations

For $n\ge3$, consecutive scalar positions have $x_j-x_{j+1}=1$
along their arc, so all scalar-to-scalar transitions give one.
The two transitions incident to $U$, including its extra power,
give
$$
       \partial_P^{n-1}\big((x_m-P)(P-x_1)P^{n-3}\big)=-(n-1)! .
$$
The analogous factor at $V$ is also $-(n-1)!$. These identities
remain true at coincident coordinates. The
[fan mass](../../../../sources/LLC_main.tex#L2640)
is $1/((n+1)(n!)^3)$. Thus each endpoint order gives
$-m((n-1)!)^2/((n+1)(n!)^3)=-1/(n^2n!)$ before (6).

For $n=1$ the two transitions at $U$ give $P(1-P)$ and
those at $V$ give $Q(1-Q)$. The two orders of the inputs
cover the two triangles in the unit square. Their combined
integral in one endpoint orientation is
$-(\int_0^1 p(1-p)\,dp)^2=-1/36$. Exchanging $U,V$
gives the same result.

For $n=2$ the scalar transition is $x_1-x_2=1$.
The adjacent scalar $x$ coordinates at $U$ are both zero,
as are the adjacent $y$ coordinates at $V$. Thus the two
factors are $-2P,-2Q$. With parameters $a,b,c,d$ and
measure $a b d\,da\,db\,dc\,dd$ on the unit square in
$a,b$ times $c,d\ge0,\ c+d\le1$, the barycentric weights are
$$
     l=(1-a+a(1-c)(1-b),\, ab(1-c),\, ac),\qquad
     r=(d(1-b),\,db,\,1-d).
$$
If the first two inputs are at path positions $i<j$, then
$P=-l_j$, $Q=-r_i$. With the other orientation those inputs
are reversed and give the same product. For one orientation
the sum is
$$
   -4\int \big(l_2r_1+l_3(r_1+r_2)\big)\,a b d\,da\,db\,dc\,dd
            =-4(1/540+1/360)=-1/54 .
$$
This proves (4) including the path reversal divisor.

## Reducing the number of colors

The preceding test has ordinary matrix coefficients except for
$\xi,\eta$. For a polynomial identity on superfields one may also
use arbitrary additional exterior constants. This halves the
required number of colors.

Number the arrows in (1) in cycle order from $1$ to $L$. For
the transition $j$ from arrow $j$ to arrow $j+1$ take two
independent new odd constants $\alpha_j,\beta_j$ and write
$R_j(t)=\alpha_j-t\beta_j$. Use indices modulo $L$.
Replace the outer product block on arrow $j$ by the single
entry
$$
             R_{j-1}(z_{\rm in})R_j(z_{\rm out}) E_{j,j+1}
$$
on $L$ colors, with an extra minus on the first arrow.
Retain the same scalar powers and interpolation factors.
All adjacent products at coincidence still vanish, and all
steps proving $(dC)^2=0$ and the shorter trace identities
still hold. In a full cycle each transition gives
$R_j(z)R_j(w)=(z-w)\alpha_j\beta_j$. Moving the first incoming
odd factor to the end crosses $2L-1$ others, canceling the
extra minus. Thus the full cyclic product reproduces (2)
with the additional top factor $\prod_{j=1}^L\alpha_j\beta_j$.
The same holds after differentiation at independent arguments.
This multiplies (4) by that nonzero exterior monomial.
The comparison with zero field proves the stated length bound
over supercommutative coefficients.

## Reproducibility

The [program](ordered-character.py) constructs the block matrices
and interpolating scalar explicitly. It tests their coincident
products and derivative identities and sums nested matrix
commutators without imposing the cyclic ordering. For the first
two orders it integrates the exact polynomial endpoint shifts
using rational interpolation of degree two in each fan parameter.
At higher orders it sums the permutations by recursion on subsets
through order twelve, also expanding them separately through
order six. It checks the exterior reordering in the smaller
rank test. All reported coefficients have the normalization (4).

Reproduce the [record](ordered-character.json) with

~~~sh
python3 -B ordered-character.py | cmp - ordered-character.json
~~~
