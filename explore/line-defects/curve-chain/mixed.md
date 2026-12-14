# The curve at a fixed point of the real directions

Work in $\mathbb C^H\times\mathbb R^T$ with $H\ge2$ and
$T\ge1$. Both endpoints lie on a holomorphic curve at the
**same** real coordinate. We integrate the real positions of
the internal vertices. There are no derivatives on the
external real coordinates and no real-position dependence
in the polynomial tests.

**Results.**

* The unmarked [series and parallel recursion](series.md)
  has a finite evaluation at all $H,T$ by half-integer beta
  moments, Gaussian moments and a last gamma integral.
  It includes arbitrary holomorphic derivatives on each
  propagator and arbitrary holomorphic polynomial tests.
* For any connected graph with one remaining curve
  differential, take either common motion with one tangent
  mark, or relative motion without a mark. For $T\ge2$ every
  such graph vanishes after the internal Gaussian. For $T=1$
  every even loop count vanishes. These are pointwise
  statements at positive heat times.
* In $\mathbb C^2\times\mathbb R$ **every odd loop count
  contributes** in both families. On the unit parabola and
  the straight line respectively the first ordered integrals,
  including all edge and Gaussian constants below, are
  $$
                  \frac1{32\pi^4 h^2},\qquad
                 -\frac1{48\pi^4 h}.                           \tag{1}
  $$
  Here $h$ is the curve parameter difference. In particular
  the real direction need not be a spectator in a nonzero
  curvature pole.

For arbitrary connected graphs the [full mixed result](mixed_all.md)
proves convergence and a larger sharp pole bound at
$T=1$. In particular (7) below is specific to the series
and parallel construction.

These are individual scalar kernels. No color, interaction
couplings or symmetry divisor are included.

## 1. Normalization and zero tests

Write $D=H+T,\ b=H+T/2$. Use a holomorphic difference $Z$ and
a real difference $x$, both head minus tail. Write $\Omega$
for the ordered exterior volume on $(d\bar Z,dx)$, complex
axes first. Use the propagator
$$
 \frac1{2\pi^b}\int_0^\infty t^{-b-1}
      e^{-(|Z|^2+|x|^2)/t}\,\iota_{(2\bar Z,x)}\Omega\,dt .
                                                               \tag{2}
$$
Extract the internal exterior coefficient as in the
[unmarked calculation](series.md), and use ordinary real
Lebesgue volume on all $2H+T$ coordinates per vertex.
These conventions are fixed by a direct heat test. Applying
$\bar\partial+d_{\mathbb R}$ to the density in (2) gives
$$
        -\partial_t\big((\pi t)^{-b}
          e^{-(|Z|^2+|x|^2)/t}\big)\,\Omega .
$$
Indeed the divergence of $(2\bar Z,x)$ is $2b$ and its
derivative of the squared norm is twice that norm. The
factor two in (2) is essential.

With $n$ internal vertices, $E$ edges, let $q=E-n=\ell+1$
and $p=(D-1)E-Dn=Dq-E$. Use an unmarked network.
For common motion take $p=0$ and evaluate one extra tangent
mark on the motion. For relative motion take $p=1$ and
evaluate on the change of tangent. As in the purely complex
case, the common variation can be removed from the edge
differences by a shift of the internal exterior variables.
For a general output term using $j$ antiholomorphic and
$p-j$ real external differentials there are exactly
$Hq-j$ complex edge insertions, by counting the complex
exterior slots. In the recursion we may therefore use
$(\bar Z,x)$ instead of $(2\bar Z,x)$ and omit all
$\pi$ factors. Restore at the end, term by term,
$$
           2^{Hq-j-E}\pi^{-bq}.                                  \tag{3}
$$
Here each internal Gaussian gave $\pi^b$ before omission.
For the two curve cases this common factor is
$(2^{-T}\pi^{-b})^q$.

### Wick contraction in all real directions

We give the zero argument explicitly because the endpoints are
held fixed. It is the grounded version of the
[real curvature-square test](../../circuit-general/topological/t1_rho_square.py).
Use the incidence matrix restricted to internal columns, denoted
by $B$. Let $C$ have independent rows forming a basis of the
kernel of $B^t$ (transposing the basis vectors into rows).
There are $q$ rows. Use $t$ also for the diagonal matrix of
resistances, and put
$$
              L=B^t t^{-1}B,\qquad G=CtC^t .
$$
The real displacement vector $y$ on the edges in one real
coordinate has mean zero and covariance
$$
   \frac12 B L^{-1} B^t =
                 \frac12(t-t C^t G^{-1} C t).
$$
This follows by testing the identity on $t^{-1}B$ and
$C^t$, whose columns together form a basis. The real axes
are independent.

In the auxiliary-column determinant, first take out all
$n$ internal incidence columns in this real axis. Up to a
constant nonzero basis factor, the remaining $q$ rows are
obtained by left multiplication by $C$. Indeed choose
the first $n$ rows of a change of basis giving a left
inverse to $B$ and the last $q$ rows equal to $C$.
There is no remaining real endpoint column in the two curve
cases. Using anticommuting column variables $\psi_e$ for
the edge slots, the resulting rows are
$\sum_e C_{ie} y_e\psi_e$. Wick pairing their product
gives zero for odd $q$ and for even $q$ gives the
Pfaffian of
$$
      -\tfrac12 W G^{-1} W,\qquad
                    W=C\,\operatorname{diag}(t_e\psi_e)C^t .
$$
The diagonal term in the covariance is killed by
$\psi_e^2=0$. The signs of the Pfaffian come from
reordering the column variables for each pairing.

All real axes give the same factor. Its square is zero.
Indeed it is the determinant of the displayed skew matrix
over the commutative even exterior algebra. Up to an
invertible constant it is the determinant of $A^2$ for
$A=G^{-1}W$. Each $\operatorname{tr}(A^{2m})$ vanishes
by moving one odd factor cyclically through $2m-1$ others.
The determinant of $A^2$ therefore vanishes by the Newton
identities. The holomorphic test and propagator derivatives
introduce no other real variables, proving the zero claims
for any connected graph.

## 2. A convergent recursion

As in the [complex proof](series.md#1-what-is-propagated),
zero is forced at a piece unless $0\le p\le D-1$.
Write $\delta=\bar B-\bar A$ for the complex endpoint
difference and $x$ for the real one. The internal vertices
of each piece are integrated over the full space, retaining
the two endpoints. Keep its effective conductance $c$.
After omitting the constants in (3) the reduced expression is
$$
 e^{-c(\rho+|x|^2)} c^{p-1}\,
       \Lambda(z,a\,;\,d\delta,dx/\sqrt c)\,dc ,
       \qquad
       \rho=|\delta|^2,\quad z=c\delta,\quad a=\sqrt c\,x.        \tag{4}
$$
$\Lambda$ is a polynomial with holomorphic endpoint coefficients.
It kills contraction by $(z,a)$ and vanishes at $(z,a)=(0,0)$,
including for scalar output. The single edge uses
$\iota_{(z,a)}\Omega$ in the indicated exterior variables
times a factor $-w\cdot z$ per holomorphic derivative of
direction $w$. Indeed $dt=c^{-2}|dc|$ in positive density
and rescaling the real axes contributes $c^{T/2}$.

At both joins keep the same order of vertices and the sign
$(-1)^{p_1 D n_2}$ as for [the complex joins](series.md#2-the-two-integration-rules).

**Parallel.** Take $c_1=cu,c_2=c(1-u)$ as before.
Multiply the polynomials in order, replacing $(z,a,dx/\sqrt c)$
by $(uz,\sqrt u\, a,dx/\sqrt{uc})$ in the first and
likewise with $1-u$ in the second. The measure is
$u^{p_1-1}(1-u)^{p_2-1}du$. In a monomial of the first
piece let $l$ count real exterior factors, $m$ complex
vector factors and $r$ real vector factors. The beta
shape at that end is
$$
                         p_1+m+(r-l)/2>0 .
$$
Indeed $l\le p_1$ and if $p_1=0$ the vanishing at the
origin gives $m+r>0$. Contraction is preserved because
the two induced vectors on the first slots are a common
multiple of $(uz,\sqrt u\,a)$, and likewise at the second.

**Series.** Set $c_1=c/u,c_2=c/(1-u)$. Denote the new
complex position by $X$. Let $Y$ be a real standard
Gaussian for measure $\pi^{-T/2}e^{-|Y|^2}d^T Y$.
Put $v=1-u$. The two vector pairs in (4) are replaced by
$$
 (z_1,a_1)=(z+v\nabla_X,\sqrt u\,a+\sqrt v\,Y),\qquad
 (z_2,a_2)=(z-u\nabla_X,\sqrt v\,a-\sqrt u\,Y).                 \tag{5}
$$
Use internal exterior variables $\alpha$ of dimension $H$
and $\beta$ of dimension $T$, in that order. The exterior
pairs in (4) become
$$
       (\alpha,\sqrt u\,\beta),\qquad
       (d\delta-\alpha,\sqrt v\,(dx/\sqrt c-\beta)).
$$
Take the full coefficient of $\alpha,\beta$ on the left.
Apply every $\nabla_X$ to all holomorphic coefficients,
including the new test, then set $X=A+u(B-A)$ in
complex position. Average $Y$ by independent moments
$\mathbb E Y_i^{2j}=(2j)!/(4^j j!)$ and zero odd moments.
Use the measure
$$
                    u^{b-1-p_1}v^{b-1-p_2}\,du .              \tag{6}
$$
Indeed completing the square at the join gives a Gaussian
factor $(uv/c)^b$ after normalization, and the centered real
position is $\sqrt{uv/c}\,Y$. The Jacobian of the conductance
change is $c/(uv)^2$. Taking the internal real coefficient
with its normalization in (4) contributes $c^{-T/2}$.
The remaining scale power is therefore $c^{p-1}$.
For $l_i$ real exterior factors on the $i$th piece, the
exponent at that end is at least
$$
       b-1-p_i+l_i/2\ge-1/2
$$
because $l_i\ge\max(0,p_i-H)$ and $p_i\le D-1$.
This proves integrability before summing terms.

For the contraction, replace $\nabla_X$ temporarily by
a vector $g$. At output variation $(z,a)$ use internal
variation $(u z_1,\sqrt u\,a_1)$. The two pieces then
see respectively $u(z_1,a_1)$ and $v(z_2,a_2)$.
At $z=a=0$ this variation is internal alone, nonzero
for generic $g,Y$, and kills the top internal coefficient.
Both identities therefore persist polynomially and after
the integrations.

For the curve cases set $x=dx=0$ at the end.
Every term has positive degree $m$ in $z$. The remaining
integral gives $(p+m-1)!/\rho^{p+m}$ on that homogeneous
piece evaluated at $\delta$. The ratio estimates extend
to absolute values with absolute Gaussian moments. They
apply before doing the outer heat integrations, so the
positive-time Gaussian prescription has an absolutely
convergent unbounded heat limit at separated endpoints.
For general nonzero real displacement a term of degrees
$(m,r)$ with $l$ real exterior factors uses instead
$\Gamma(p+m+(r-l)/2)$ divided by
$(\rho+|x|^2)^{p+m+(r-l)/2}$.
All the integrations use rational numbers, powers of $\pi$
and integer or half-integer gamma values. In particular
no spectrum of unknown periods remains for this family.


## 3. Sharp pole order in the presence of one real coordinate

Let $T=1$ and let $k$ be the total number of holomorphic
propagator derivatives. For the two curve cases take $q$
even. At zero real displacement every term left at the root
satisfies
$$
                        1\le m\le q/2+k .                       \tag{7}
$$
Indeed at a series join set both $g$ and $Y$ to zero in (5).
The internal variation $(z,a)$ alone then gives
$(z,\sqrt u\,a)$ and $-(z,\sqrt v\,a)$ on the two pieces,
annihilating both. Thus the internal top coefficient has
no constant term in $g,Y$. This holds before collecting
the degrees at any later joins. A surviving term with $f$
copies of $g$ and $j$ of $Y$ must have $j$ even, hence
$f+j\ge1+j/2$.

There are $n$ series joins. The $E$ inserted vectors at
the leaves have precisely $q$ real factors together, since
the other real slots fill the $n$ internal differentials.
All $q$ real factors terminate in the Gaussian moments
because the endpoint real displacement is zero. The
polynomials in (5) propagate vector factors linearly up
to the vertex where each becomes an internal derivative
or Gaussian factor. Including the $k$ additional complex
factors, this gives $m\le E+k-n-q/2$ as claimed.

Consequently the pole order on the curve is at most
$p+q/2+k$. Indeed a term has $m$ barred differences and
in relative motion one more from the change of tangent,
divided by $\rho^{p+m}$. The same circle extraction as in
[the holomorphic case](all-graphs.md#taking-the-contour-limit)
leaves only orders at most $m+p$. Each additional derivative
on an endpoint increases the bound by at most one.

## 4. Graphs attaining the bound

Take $H=2,T=1$. Use complex axes $0,1$ and real axis
$2$ in that order. Write $[u,v,w]$ for their determinant
and write $\omega(z,a)$ for insertion of $(z,a)$ into
the three-form in the variables of (4). Use
$C_k=\mathrm B(3/2,3/2+k)$. In particular $C_0=\pi/8$.
Keep (3) outside for the moment.

**Two paths.** From $V$ to $B$ take two forward paths of
length two, with intermediate vertices $X,Y'$ in order.
Use tests $X^0$ and $(Y')^1$ respectively.
Put $k$ derivatives in axis zero on the first edge of
the second path. In (5) for each two-edge path, extracting
the real internal differential contributes $\sqrt{uv}$
if both inputs are rewritten by rescaling their real axes.
In detail,
$$
 \omega(z_1,a_1\,;\,\alpha,\sqrt u\,\beta)
   =\sqrt u\,\omega(z_1,a_1/\sqrt u\,;\,\alpha,\beta)
$$
and likewise at the second edge. This cancels the two
inverse square roots in (6). The determinant after extracting
the internal slots is
$$
  [(z_1,a_1/\sqrt u),(z_2,a_2/\sqrt v),(d\delta,dx/\sqrt c)] .
$$
Odd dependence on the new real Gaussian vanishes, so with
linear test gradient $g$ it gives
$[(g,0),(z,a),(d\delta,dx/\sqrt c)]$. The derivatives on the
second path supply $(-z^0)^k$ since its gradient has no
axis-zero component.

Take these paths in parallel. For a path without extra
derivatives the one-form at conductance fraction $u$ is
$\sqrt u$ times the original form, by scaling its real
entries. The second path contributes $v^{k+1/2}$.
The two one-forms wedge to $a\,\omega(z,a)$ before this
fractional scaling. Crossing the first form past the
second internal vertex gives a minus. Thus the output
polynomial of the pair is
$$
                 -C_k(-z^0)^k\,a\,\omega(z,a).                \tag{8}
$$
At zero real displacement the pair alone has zero output.

**Incoming tail.** Attach a single incoming edge from
$A$ to $V$, using constant test at $V$, with the internal
vertex order $X,Y',V$. Now the two input 2-forms supply
the determinant just computed, but with $g=0$. This
reduces it to
$$
 \frac{Y}{\sqrt{uv}}\,
        [e_2,(z,0),(d\delta,dx/\sqrt c)] .
$$
The extra real factor of (8) becomes $\sqrt v\,a-\sqrt u\,Y$.
Since $\mathbb E Y^2=1/2$, the remaining weight is
$C_k(-z^0)^k/(2\sqrt v)$. It integrates to $C_k(-z^0)^k$.
The resulting form is therefore
$$
 C_k(-z^0)^k[e_2,(z,0),(d\delta,dx/\sqrt c)] .                   \tag{9}
$$
On $C(w)=(w,w^2/2)$ at parameters $-h/2,h/2$, the barred
differences are $\delta=\bar h e_0$ and the tangent change
is $\bar h e_1$. This gives after scale integration and (3)
$$
               \frac{(-1)^k(k+1)! C_k}{4\pi^5 h^{k+2}} .        \tag{10}
$$

**Both tails.** Instead label the right terminal of (9) by
$W$, add a final edge to $B$, and use test $W^1$ at the
new vertex. The real exterior slot must come from the last
edge. In (5) its factor $\sqrt v$ combines with (6) to
leave $\sqrt u$. The new scalar includes
$[e_2,(e_1,0),(z,0)]=-z^0$ by inserting the second
vector into the first one-form, taking its linear test
coefficient. The integral in $u$ gives $2/3$. On the
straight line $C(w)=(w,0)$ take the mark along tangent
axis zero at $V$. With the common variation the result is
$$
             \frac{(-1)^{k+1}k! C_k}{6\pi^5 h^{k+1}} .          \tag{11}
$$
Formulas (10) and (11) give (1) at $k=0$. In particular
their signs use the orientation $X,Y',V,W$ for (11)
and the stated order with $W$ removed for (10).

For any $r\ge1$ take the graph of (10) or (11) together
with $r-1$ copies of the unmarked scalar graph in (11) at
$k=0$ in parallel. In the common case keep only one mark
in the entire graph. Each extra scalar graph integrates
four vertices and carries no external differential. Thus
the results multiply, including signs, and the extra
factor is $(-1/(48\pi^4 h))^{r-1}$. Here $q=2r$, so both
families reach (7) and the respective pole bounds for
every odd loop count and every $k$.


## 5. A polynomial check before resistance integration

Use (10) and (11) with unit separation. Write $a,b'$ for
the sums of the two resistances on each path and $r$ for
the sum on the tails. Use as rows of $C$ the two forward
paths including their tails. The scalar denominator from
Dirichlet elimination is
$$
            U=\det(CtC^t)=ab'+r(a+b').
$$
The [direct computation](mixed.py) gives for the reduced
angular coefficient, **before** multiplying by
$U^{-5/2}\exp(-1/\mathcal R)$,
$$
                \pm\frac{(-a)^k}{2 U^{k+1}},                   \tag{12}
$$
with plus for (10) and minus for (11). This is a polynomial
identity after clearing powers of $U$, at arbitrary lengths.

Indeed the mean currents per unit endpoint displacement
are $C^tG^{-1}\mathbf1$ by conservation and the two voltage
drops. For an internal source start with a path current $P$
from $A$ to the source. Subtract $C^tG^{-1}CtP$ to set both
drops to zero. The two real insertions use the off-diagonal
covariance $-C^tG^{-1}C/2$ after the edge factors $1/t_e$.
Expand the auxiliary columns by complementary minors.
With $X^0$ replaced by one, the normal test coefficient
vanishes identically. Thus each extra tangent derivative
has to use the mean current, which is $a/U$ on its edge
before the minus sign. With $X^0$ present the denominator
after taking the single real pairing and all $E-2$ complex
factors is $2U^{E-1}$. The replay obtains numerator
$\pm U^{E-2}$, with 85 and 594 monomials respectively.
It also checks $C_k$ by two elementary integrations through
$k=18$. The [entries](mixed.json) remove the powers of
$h$ and the common $\pi^{-4}$.

~~~sh
python3 -B mixed.py | cmp - mixed.json
~~~
