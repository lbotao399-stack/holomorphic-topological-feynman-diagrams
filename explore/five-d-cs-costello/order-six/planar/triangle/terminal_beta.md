# Hypergeometric values for both periods of the one-corner terminal star

Take one disk among 22, 37 and 49, with the unique supported mark.
Use $k=0,1$ for the unit and squared-area insertion respectively,
where $S_2$ is the sum over all nine faces. There are two formulas
for the **complete** periods, including the two integrations left
in the [curve calculation](terminal_pair.md).

1. A finite sum of absolutely convergent multiple hypergeometric
   values at ones. There are at most eight summation indices, and
   each coefficient in the physical normalization is rational.
   We give a truncation estimate and a program for arbitrary
   individual coefficients.
2. A finite sum with at most six indices by continuation in one
   common parameter. The argument comes from an ordinary rectangle
   of two moments of the physical star.

Here multiple hypergeometric means a series in nonnegative integer
indices whose coefficient ratios for incrementing each index are
rational functions of the indices. We specify the coefficients by
beta and rising factorial products throughout. These are
special-function evaluations. Reduction to elementary constants
and the full sixth-order graph sum are separate problems.

## A cube for the physical chart

Use the notation of [the positive chart](terminal_edge.md),
including $u,v,z$ for the splits on the exterior. In this note
$q=rt$ replaces the old position variable of that name. Set
$$
 P=\frac{\min(t,q)}{\max(t,q)},\qquad R=\max(t,q),\qquad
 (T,Q)=\begin{cases}(P,1)&t<q,\\(1,P)&q<t,\end{cases}
 \qquad (t,q)=R(T,Q).
$$
Use
$$
 Z=\frac{x(1-t)}\tau,\quad \omega=\frac{\eta}{\lambda(1-Z)},
 \quad h=\frac y{1+y},\qquad
 X=Z(1-q),\quad Y=(1-Z)(1-t),\quad E=X+Y,\quad G=1-qZ.
$$
The eleven coordinates
$$
                   P,R,Z,b,\lambda,\omega,h,s,u,v,z
$$
are independent in the open unit interval in each sector. Indeed
$$
 a=\frac{bQ}{bQ+(1-b)T},\quad
 x=X/E,\quad 1-xt=(1-t)G/E,\quad \tau=(1-t)(1-q)/E,
 \quad L_0=(1-Z)/G,
$$
and the upper endpoint of $\eta/\lambda$ is $1-Z$.
The product of the absolute Jacobians for $(a,t)$, $x$,
$\eta$ and $y$ is
$$
 \frac{b(1-b)T}{(bQ+(1-b)T)^2}
 \frac{(1-t)(1-q)}{E^2}\,\lambda(1-Z)(1-h)^{-2}.
$$

Besides $E$ we need three more polynomials. Put
$$
 d=1-b,\quad L=1-h,\quad
 D=1-\omega(bG+d\lambda(1-Z)),\quad
 M=bQ+dTL,\quad B=1-dh.
$$
Thus $1+ay=M/((bQ+dT)L)$ and $1+by=B/L$.
Use the $J_0,\mathcal P$ of (5) and (6) in the cited chart, with
the original positions and $\beta=xt$. The numerator polynomials are
$$
 J=E J_0,\qquad F=d t X Y E L^2\,\mathcal P/(1-\beta),
 \qquad S=(E D M B)^2 S_2 .
$$
A useful point here is **cancellation of $1-xt$**. For details put
$$
 \begin{aligned}
 A&=\lambda X u+(1-\lambda)E z,&
 B_1&=\lambda Y v+(1-\lambda)E(1-z),\\
 C&=X(1-u)+Y(1-v),&
 W&=(1-s)E+s B_1,\\
 J&=(1-\lambda)z(tX(1-u)+(1-t)G(1-v))
                      +\lambda X(1-t)u(1-v),\\
 R_0&=D A C-\omega(1-Z)(1-\eta)dJE,&
 P_0&=1-d\eta.
 \end{aligned}
$$
Substituting in the positive decomposition of $C_0$ there gives
$$
 \begin{aligned}
 F_0=\frac{d t X Y E}{1-\beta}C_0
  ={}&(1-\eta)u\lambda C v d t X Y
     -b\lambda\omega(1-u)A v d X Y E\\
   &+b A B_1\left((1-\omega G)(1-v)Y+
               (1-u)(1-\omega G+\omega dE)X\right),\\
 F={}&L(L-shP_0)F_0+
 b h\left(L(W+sB_1)R_0+sD A C(L B_1+h P_0 W)\right).
 \end{aligned}                                                \tag{1}
$$
For the cancellation combine the two terms containing $1-u$
using $1+(1-t)/((1-x)t)=(1-xt)/((1-x)t)$.
For $S$, the four position denominators in mark-first order are
$E,ED,EDM,EDB$. Each determinant needs only one $D$, since the
terms singular there multiply one common vector, as in the
[rectangle proof](terminal_pair.md#a-rectangle-of-moments).
Likewise at $E=0$ all singular parts are multiples of the
difference of the two split points $(u,0),(0,v)$, since $Y=-X$.
Indeed $tX+(1-t)G=E$ and $E$ clears the common mean.
The [replay](terminal_beta.py) checks exact polynomial division
for each area in both sectors. It gives $h$ degrees two for
$JF$ and six for $S$.

For one full disk the two sectors give the sum of the following
ordinary cube integrals, one per sector:
$$
 \boxed{\displaystyle
 \frac{1}{\pi^2}\int
 \frac{J F S^k\,d^4(1-R)(1-RP)\lambda(1-\lambda)}
      {E^{11/2+2k}D^{9/2+2k}M^{3+2k}B^{3+2k}}
 \,T^{3/2}Q^{1/2}s^{3/2}\,
        \sqrt{\frac{1-Z}Z}\,\frac{L^{11/2}}{\sqrt h}
                  \, d^{11}x .}                             \tag{2}
$$
Here $d^{11}x$ is Lebesgue measure on the listed eleven variables.
For example the square root before changing coordinates contributes
$(1-q)(1-t)\sqrt{QZ(1-Z)/T}/E^{3/2}$ besides $1/\sqrt D$.
The two powers of $1+y$ in clearing $F$ leave the displayed
power $11/2$. The two reflected regions give the factor two
cancelling the original $1/2$.

## The absolutely convergent values

The following finite prescription specifies every parameter.
For each sector expand the polynomial $JF S^k$ in the basis
$$
             \prod_j x_j^{a_j}(1-x_j)^{n_j-a_j},
             \qquad 0\le a_j\le n_j ,
$$
where $n_j$ is its degree in $x_j$. For example replace $x^m$
by $x^m(x+1-x)^{n-m}$ and expand, keeping $1-x$ as a unit.
Split $1-RP=(1-R)+R(1-P)$. Retain the exterior powers of (2).
For each resulting term use four lists of monomials, as follows.

| Polynomial | Entries of the list, in order |
|---|---|
| $E$ | $t(1-Z),\ qZ$ |
| $D$ | $\omega b(1-Z),\ \omega d\lambda(1-Z),\ \omega b Z(1-R)$, also $\omega b Z R(1-P)$ only for $Q=P$ |
| $M$ if $T=P$ | $d(1-P),\ dPh$ |
| $M$ if $Q=P$ | $b(1-P),\ dh$ |
| $B$ | $dh$ |

In each row the polynomial equals one minus the sum of that list.
Attach independent indices $m_i\ge0$ to the entries $p_i$ of a
row with denominator power $c$, and multiply by
$$
                 \frac{(c)_{\sum m_i}}{\prod_i m_i!}
                                   \prod_i p_i^{m_i} ,         \tag{3}
$$
where $(c)_n=c(c+1)\cdots(c+n-1)$ with empty product one.
Replace each $x^{a-1}(1-x)^{b'-1}$ by
$\mathrm B(a,b')=\Gamma(a)\Gamma(b')/\Gamma(a+b')$.
Sum all indices from zero to infinity. In particular this gives
eight indices in the first sector and nine in the second.
The two identical entries $dh$ in the second can be merged.
Indeed after fixing the index $u_0$ on $b(1-P)$, their coefficients
at total $n$ sum to $(6+4k+u_0)_n/n!$ by multiplying the two
binomial series of parameters $3+2k+u_0$ and $3+2k$. Thus
eight indices suffice in both cases. The program also permits
separate indices for these two entries.
Only the $Z,h$ beta factors have two half-odd parameters.
Each then contributes one $\pi$, cancelled in (2).
All other beta factors are rational. The beta ratio under an
integer shift proves the multiple hypergeometric assertion.

Termwise convergence deserves care because the numerator changes
sign. Here is a general independence argument. Split each cube
coordinate at $1/2$, writing $v_i$ for its distance to the nearer
endpoint. On boxes $2^{-n_i-1}<v_i<2^{-n_i}$ with $n_i\ge1$,
the positive weight multiplying the absolute polynomial in (2)
is comparable to a constant on each box with a uniform ratio.
Indeed each denominator is a sum of positive products of
coordinates and complements. For example
$$
 D=(1-\omega)+\omega b q Z+\omega d(1-\lambda)+\omega d\lambda Z .
$$
The same property holds for $1-RP$. On rescaling the box by
$v_i=2^{-n_i}u_i$, $1/2<u_i<1$, divide each basis function by
its leading power of the dyadic scales. In one variable this
leaves $u^a(1-\delta u)^{n-a}$, with $n$ here the fixed
polynomial degree and $0\le\delta\le1/2$. These functions are
independent by their distinct orders at zero, also at $\delta=0$.
Their products therefore remain a basis. By compactness the
integral of the absolute rescaled polynomial is bounded below
by a positive constant times the sum of the absolute rescaled
coefficients. To see this, minimize with coefficient norm one
over the compact parameter set. A zero would contradict
independence. Consequently absolute convergence of the original
marked integral implies integrability of each displayed basis
term with the same positive weight. For each such term (3) now
uses monotone convergence up to its constant sign. This proves
absolute convergence of the entire finite combination.

### An effective common tail

Here is one deliberately coarse estimate. Let $C_*$ be the sum
of absolute coefficients from the two basis expansions after
splitting $1-RP$. Truncate each of the four row totals in (3)
at $N$. With $\delta=1/4096$ the absolute error is at most
$$
             4\cdot 2^{280} C_*
                \left(\frac{8}{8+N}\right)^\delta .           \tag{4}
$$
In fact for row total $m>N$,
$(c)_m/(c+\delta)_m\le((c+\delta)/(c+\delta+m))^\delta$
by the logarithm bound and comparison with the integral of
$1/(c+\delta+x)$. Here $c+\delta<8$. It remains to bound a
basis integral with one power increased by $\delta$.

Use the preceding boxes in just $P,R,Z,b,\lambda,\omega,h$.
The four other variables have integral at most one per term.
In a chosen corner a product of coordinates and complements
has small-coordinate exponent vector $v$. The denominators
are sums of such products with $v\in\{0,1\}^7$. For each use
the minimum $m_i(n)$ of $v\cdot n$ over its terms. Before the
shift the dyadic exponent including volume is
$$
                L(n)=a\cdot n-\sum_i c_i m_i(n)
$$
with half-integer coefficients. The vector $a$ uses the small
powers of the integrand plus one for each volume factor.
Integrability forces $L>0$ on every nonzero nonnegative ray.
Indeed a nonpositive value along a ray gives infinitely many
distinct boxes by rounding large multiples of that ray to
integers at least one. Their exponents are bounded above and
the box masses bounded below by a positive constant.

On $\sum n_i=1$, a minimum occurs at a vertex after dividing
by the linear comparisons of the minima. Its coordinate
denominator divides a nonzero determinant of order seven with
entries in $\{-1,0,1\}$. The absolute determinant is at most
$7^{7/2}<908$ by the row norm bound. Thus $L\ge1/1816$ on
that simplex. After increasing one power, the new exponent
is at least $\delta\sum n_i$ since $m_i(n)\le\sum n_i$.
Each denominator is at least $2^{-7-m_i(n)}$ and the sum of
the shifted powers is below 25. For each of the seven other
power factors and volume use at most one extra factor two
to account for negative exponents, which are at worst $-1/2$.
There are $2^7$ corners and each geometric sum is at most
$1/(2^\delta-1)\le8192$. The product is at most
$2^{175+7+7+91}=2^{280}$. This proves (4).

## Six indices with a common parameter

For a second expression use the four variables $P,R,Z,b$ and
multiply (2) temporarily by
$$
             \prod_{x\in\{P,R,Z,b\}} (x(1-x))^\epsilon .
$$
The following rules specify a finite sum for large positive
$\epsilon$. Continue the **sum** to zero and take its value
there. We detail both the coefficients and the continuation
because dropping singular pieces at this step could change the
physical answer.

First take ordinary moments in $u,v,z$ and the shifted moments
in $s$ as in (2). Put $m=3+2k$, $M_0=bQ+dT$. At each power
$h^i$ of the numerator, substitute back $y=h/(1-h)$ to get
$$
 M_0^{-m}\int_0^\infty
 \frac{y^i(1+y)^{3m-7-i}}
      {(1+y)^m(1+ay)^m(1+by)^m}\frac{dy}{\sqrt y}.
$$
The numerator degree is $3m-7=2+6k$ and $i\le3m-7$.
Use the [partial fraction rule](terminal_edge.md#remaining-integrations)
which gives rational functions times $\pi$ and one of
$1,1/\sqrt a,1/\sqrt b$. The poles from separating the factors
use only $a,b,1-a,1-b,a-b$. Their factorizations need only
the four coordinates, their complements, and $M_0$, since
$$
             a=\frac{bQ}{M_0},\qquad 1-a=\frac{dT}{M_0},
             \qquad a-b=\frac{bd(Q-T)}{M_0}.
$$
In particular the only new denominator beyond monomial powers
is $M_0$, equal to $1-d(1-P)$ or $1-b(1-P)$ respectively.

For the remaining two inner variables set
$$
 H_0=b(1-q)+bq(1-Z),\qquad H_1=(1-Z)+bZ(1-q),\qquad
 H=H_0+d(1-Z)\lambda .
$$
In these scaled variables $D=1-\omega H$. Include the Jacobian
$1/(d(1-Z))$. Only **nonnegative** integer powers of $H,\omega$
occur in the numerator. At powers $j,l$, subtract the value
at $H_0$ from that at $H_1$ of
$$
 \frac{H^{j+1}}{(j+1)(l+1)}
 {}_3F_2\!\left(\begin{matrix}9/2+2k,\ j+1,\ l+1\\
                                   j+2,\ l+2\end{matrix};H\right).
                                                               \tag{5}
$$
This follows by expanding $(1-\omega H)^{-9/2-2k}$ in the
rectangle from zero and integrating both powers. The lower
and upper values are finite at each interior point.

Expand all polynomial factors, including $H_i^{j+1}$, and use
the following three groups.

* For $E$ use its two entries in (3).
* For $M_0$ use the single entry just given, with the exponent
  left after partial fractions. Nonnegative integer powers of
  the polynomial may instead be expanded finitely.
* For (5) use the displayed two summands of $H_i$ if $q=R$.
  For $q=RP$ split $1-q=(1-R)+R(1-P)$ wherever it occurs in
  that list, giving three summands. Use (3) with $c=9/2+2k$
  and those summands, multiplying its coefficient at total $n$
  by
  $$
        \frac{(j+1)_n(l+1)_n}{(j+2)_n(l+2)_n}.
  $$

Integrate the four coordinates by the same beta rule as before,
adding $\epsilon$ to both parameters of each beta. Include the
factor $1/\pi^2$ of (2). This is the claimed finite combination
with at most $2+1+3=6$ indices. In particular no index for
$1-xt$ is needed because of (1).

For large positive real part of $\epsilon$ these operations
are absolutely convergent. Each residual denominator is bounded
below by a monomial in coordinates and complements, using
$1-H_0=d+bqZ$ and $1-H_1=Z(d+bq)$. The hypergeometric
series in (5) is bounded by the binomial series of the same
first parameter. Positive nonintegral powers of $M_0$ also
cause no problem, since the binomial series for them converges
absolutely at one. Thus a single sufficiently large exponent
works for the finite list.

The sum is holomorphic on $\operatorname{Re}\epsilon>0$ by
(2) and dominated convergence there, with limit the unweighted
physical answer as $\epsilon$ decreases to zero. Individual
terms have meromorphic continuation at zero, of pole order at
most four. To verify this use the [rectangle primitives](terminal_pair.md#a-rectangle-of-moments)
with upper bound one on $\omega$. They express (5) in rational
functions, square roots of $1-H_i$ and one logarithm of
$(1+\sqrt{1-H_i})/2$. The only possible extra denominator is
$H_i$. All the denominator and radical polynomials are sums of
positive products of coordinates and complements.

Split the four-dimensional cube at the midpoints. Rescale each
distance to its nearer endpoint to range from zero to one.
The complements are analytic units on the resulting closed cubes.
In negative logarithms subdivide the positive orthant by the
comparisons of the exponent vectors for each positive sum,
then triangulate the finitely many rational cones. Taking integer
generators of a full-dimensional simplicial cone as columns gives
a monomial substitution from a unit cube. In each sum one
monomial now divides all others and the quotient is positive
on the closed cube. After additionally squaring all coordinates,
the transformed integrands are monomials times analytic functions
up to the boundary, including the displayed logarithm. Each
monomial exponent is affine in $\epsilon$ with positive slope
because each generator is nonnegative and nonzero. Taylor
subtraction in each of the four variables now continues the
integral, introducing at most one simple pole per variable
at any given point. Thus one may also sum the four-variable
constant terms at zero. All negative powers cancel in the sum.

## Exact coefficient tests

The [program](terminal_beta.py) checks the rational coordinate
change, the signed scalar square including the Jacobian, its sign,
and the four positions at 70 rational points. Each sector has
182,106 monomials in $JF$ and 626,520 in $S$. To compute any
one coefficient of the absolutely convergent series we can multiply
the two polynomial lists against the product of the eleven beta
moment matrices. For a finite coefficient this permits the ordinary
power basis by linearity. The convergence proof uses the basis
with complementary powers.

The [receipt](terminal_beta.json) records for each sector and
insertion the coefficient with all indices zero followed by
the coefficient with only the last index, for $B$, equal to one.
These values already include reflection. For instance at $t<q$
the unit pair is
$$
 \frac{5362092280778761}{51307659668540620800000},\qquad
 \frac{3185519959980017}{184707574806746234880000}.
$$
The program divides the $Z,h$ moments by $\pi$ separately.
It clears each rational matrix by a common denominator, then
takes the contractions with unbounded integers. The intermediate
array after any step is indexed by the exponent prefix from the
second polynomial and the suffix from the first in the specified
coordinate order. Each step multiplies by the moment at the
sum of the two current exponents and sums out the exponent of
the first polynomial. The $P,R$ steps additionally subtract
the shift by $RP$. The final $b,h$ steps give the neighboring
coefficient by inserting $(1-b)h$ and updating the rising
factorial. Four bits per exponent suffice for the checked
input lists. The packed indices and signed input coefficients
alone use machine integers.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal_beta.py | cmp - terminal_beta.json
~~~

For a different coefficient give the sector (zero for $t<q$,
one for $q<t$) then nine nonnegative indices in the order
$E,D,M,B$ of the table. Use four slots for $D$ in both cases,
setting its last slot to zero in sector zero. For example the
following selects the first entry of $E$ in sector one and
also returns the neighboring $B$ shift.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal_beta.py 1 1 0 0 0 0 0 0 0 0
~~~
