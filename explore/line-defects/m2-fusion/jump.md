# The ordered ghost jump at arbitrary polynomial inputs

We compute the binary one-loop tensor of
[Costello, §§9.1–9.3](https://arxiv.org/abs/1705.02500v1)
in the [repository heat convention](../../../notes/5d-cs-all-orders/sections/setting.tex),
with $z_1=z,z_2=w$. Keep the ordinary ordered product along
the real axis. The [local marked product](../../../subject/foundations/bv/marked/product.md)
has vanishing odd contacts at one real direction and does not
compute this jump.

## The three propagators

Place the two ghost probes at times $0,\tau$, with colours
$H,H'$ and formal holomorphic displacements $p,r\in\mathbb C^2$.
These displacements generate divided derivatives at the origin.
Keep the barred endpoints zero. The test fields are two odd
ghost coefficients with matrix and polynomial parts $X f,Y g$.
The chain has internal vertices $U,V$ between the probes in
that order. The alternative tree putting both endpoints on the
same cubic gives it four form slots, so vanishes.

Let $u_1,u_2,u_3$ be the three heat times and $T=u_1+u_2+u_3$.
For $0\le s\le1$ set $p_s=(1-s)p+s r$.
The two holomorphic means are $p_a,p_b$ at
$a=u_1/T,\ b=(u_1+u_2)/T$. To check the orientation take
$f=z,\ g=w$. The three rows of the determinant, for ordered
edges $-U,U-V,V-\tau$ at zero displacement, are
$$
 \left(-\frac{\tau}{2T},\
       4\left(\frac{u_1}{T}-\delta_{i1}\right),\
       4\left(\delta_{i3}-\frac{u_3}{T}\right)\right),
 \qquad i=1,2,3 .
$$
Here $\delta_{ij}$ tests equality of edge labels. The first
entry is the real mean divided by twice the edge time.
The other two are covariances of the barred differences with
$z(U),w(V)$ divided by the corresponding heat times.

For the sign use the cubic flag order (incoming, ghost, outgoing)
at each vertex. The three pairs have form degrees $(0,2),(1,1),(2,0)$.
Within a pair with missing direction $j=0,1,2$ in the order
$t,\bar z,\bar w$ and form degrees $p',q'$, the sign relative to
concatenating the two direction lists is
$(-1)^{j+q'+p'(1+q')}$. The three factors come from contraction
of the top form, subtraction of the second coordinate, and moving
the second field coefficient past the first form. Include the
sign of sorting the two lists together. Collecting all odd
coefficients with the probes first gives the permutation sign
of the three missing directions, as [checked in components](heat.py)
for all six assignments. The two vertices and all cubic flags
are distinguished for each placement of the test ghosts, cancelling
$1/(2!(3!)^2)$.

There are two volume factors $4$ and three heat denominators $4$.
The signed determinant divided by four is $-2\tau/T$. For general
$f,g$ both holomorphic derivatives hitting a single test give
proportional columns. All other holomorphic factors are evaluated
at the two means since holomorphic covariances vanish. The multiplier is
$$
 \partial_z f(p_a)\partial_w g(p_b)
 -\partial_w f(p_a)\partial_z g(p_b).                             \tag{1}
$$
For the exchanged inputs take the same expression with $a,b$
interchanged. The ghost coefficient exchange and determinant
exchange supply two minus signs. There are no differentiated
exponential terms at the endpoints, since their barred separation
is zero.

Use the unit average on the ordered triangle $0<a<b<1$,
namely $2\,da\,db$. The remaining heat measure is
$T^2 dT/2$. For the test $z,w$ the scalar at $\tau\ne0$ is
$$
 -\frac{\tau}{(4\pi)^{5/2}}
 \int_0^\infty T^{-3/2} e^{-\tau^2/(4T)}\,dT
 =-\frac{\operatorname{sgn}(\tau)}{16\pi^2}.
$$
With a finite upper cutoff, the omitted part has
$T$ bounded below and has zero jump. For each coefficient of
$p,r$, (1) is bounded on the closed triangle. This justifies
the lower limit at separated times and the same jump for
polynomial tests after averaging. The ordered colour
$\operatorname{tr}(H[X,[Y,H']])$ therefore has scalar jump
$-1/(8\pi^2)$.

## Transposition to the line

In the convention of §9.1 the graded commutator is the jump
of the earlier-left product. Its coefficient on two distinct
ghost inputs is twice the antisymmetric tensor entry.
The commutator on the line uses that entry on symmetrized
generators. Equivalently, use $dC+C\circ C=0$ with $C$ the
linear ghost paired with the line generators. The classical
ghost differential is minus half the Lie bracket, and the
later-left product $\circ$ reverses the earlier-left product
with the Koszul sign. For two odd inputs the symmetric first
correction consequently enters with a minus. Moving it to the
other side gives the same positive tensor transpose.

For $f=z$, $g=w^n$, extract the coefficient of the two $w$
displacements of powers $i,j$ with $i+j=n-1$. The average on
the first ordering is
$$
 2n\binom{n-1}i\int_0^1(1-b)^i b^{j+1}\,db
 =\frac{2(j+1)}{n+1}.
$$
The other is $2(i+1)/(n+1)$. Put $x_i,x_j$ for the two
matrix symbols dual to those modes. After multiplying by
$\hbar/2$ and exchanging the two dummy inputs in the second
term, the sum is
$$
 -\epsilon_1\sum_{\substack{i+j=n-1\\\mathrm{ordered\ jets}}}
 \frac{j+1}{n+1}
       \operatorname{tr}\big(x_i[X,[Y,x_j]]\big),\qquad
 \epsilon_1=\frac{\hbar}{4\pi^2}.
$$
Cycling the four products so $Y$ comes first gives precisely
[(6) of the algebra calculation](coproduct.md).
At $n=1$ the quadratic symbol is
$$
 \frac{\hbar}{4\pi^2}
 \left(\operatorname{tr}(HXHY)-
              \tfrac12\operatorname{tr}(H^2\{X,Y\})\right).         \tag{2}
$$
The linear term comes separately from the bulk derivative cubic.

## Source checks

There are two distinct discrepancies in comparing to the
printed formulas in arXiv:1705.02500v1.

* In (9.3.7) the magnitude of the jump of the scalar derivative
  alone is $1/(32\pi^2)$. Each commutation through the present
  gauge-fixing operator contributes $4$ and the normalized
  delta current contributes $1/4$. Their product gives the
  factor $4$ on the ordered jump. Replacing the two complex
  coefficients of the adjoint by positive $\lambda_z,\lambda_w$
  changes the coincident scalar heat density by
  $16/(\lambda_z\lambda_w)$ and leaves the result unchanged.
* The two trace chains in (9.3.11) have twice the relative
  coefficient in (2). On p. 58 the displayed crossing relation
  uses $c$ for the Weyl parameter and $\hbar$ there for the
  combinatorial parameter. With $E^i{}_j$ the matrix generator
  and $k$ the contracted colour index, it implies
$$
 \begin{aligned}
 E^i{}_j\partial z&=E^i{}_j z\partial+cE^i{}_j
                  -\hbar E^i{}_k E^k{}_j,\\
 \tfrac12 E^i{}_j(\partial z+z\partial)
 &=E^i{}_j\partial z-\tfrac c2E^i{}_j
                         +\tfrac\hbar2 E^i{}_k E^k{}_j .
 \end{aligned}
$$
  The following line lacks the last $1/2$. A direct test at
  $K=1$, $H=X=Y=1$ gives $1-1-1=-1$ for the printed quadratic
  and $1-1/2-1/2=0$ in (2). A central cubic with commutator
  tensor cannot produce that nonzero term.

The comparison with [Ashwinkumar](https://arxiv.org/abs/2408.15732v2)
uses the order of (3.4) and the numerical rules (2.7),(3.3).
In positive real orientation $dw\wedge dz\wedge dt\wedge d\bar w\wedge d\bar z$ has coefficient $4$. The left side of (2.5)
on the printed (2.7) therefore has mass $-1$. Reversing both
propagators has no effect on (3.4). For a positive bulk cubic
and a connection $D+A$, later-left parallel transport uses
$\mathcal P\exp(-\int A)$. In components the two input signs and
one output sign reproduce the exterior convention of (3.4).

[Independent component and matrix-unit checks](heat.py) ·
[replay](heat.log) · [all jet moments](moments.py).
