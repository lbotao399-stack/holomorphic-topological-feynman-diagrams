# Angular coefficients for the ordered paths and the mixed diagrams

Take the [right-angle formulas](path_jets.md), with the same orderings,
derivative words, spectral factors and resistance variables. Write
$c=\cos\theta$ and $\sigma=\sqrt{1-c^2}>0$. Allow arbitrarily many
derivatives at every endpoint of every graph. In this note a Taylor
coefficient always means a coefficient in the ordinary power series
at $c=0$, without a factorial.

* For each of the twelve paths every **even** coefficient after
  multiplication by $\pi^2\xi^{4+J}$ is of level eight and weight
  at most five. For the **odd** coefficients use
  $\pi^3\xi^{4+J}$, level four and weight at most six, using
  the [one-angle calculation](../../../../notes/reviews/2026-12-13-odd-path.md).
* For each of the eighteen mixed diagrams every **even** coefficient
  after multiplication by $\pi^2\xi^{4+J}$ is of level 24 and weight
  at most five. For **odd** coefficients use $\pi^3\xi^{4+J}$,
  level 24 and weight at most seven. The
  [two-angle proof](double_angle.md) completes the calculation.

Use the [iterated integral conventions](path_jets.md#1-two-projective-families).
Dividing by $\sigma$ first gives the same bounds since it is an
even series with rational coefficients. The sine has been retained
in the formulas. The computations use the analytic Taylor expansions
of the [ordered paths](../fourth/path.md) and
[interleaved exchanges](../fourth/paired.md). The current shares
are angle independent and bounded by one, so the original Gaussian
estimates justify the coefficient extractions for all derivative
words. Below we also control the integrals term by term after a
new integration by parts.

## 1. The path recurrence

Write $Q=x+y+v,\ W=s+t+v$ and use
$G,Y,Z,T,a,b$ from [the projective families](path_jets.md).
Set $R_1=Q(t+z+x)-x^2,\ b_1=v(t+z+x)+tx$.
Take the split $d+e=y$ and use the path shares $H_i/G$
of (8) there. Define
$$
 D_1=\frac{tszG}{Y},\qquad
 D_0=\frac{(dY+s b_1)(eY+za)}{Y},\qquad D=D_0+D_1 .
$$
For the bulk extreme pair use the row of the following table.
The quadratic matrix $M$ has diagonal entries $R,S$ and
positive off-diagonal $h$. In this table only, $S$ names the
second diagonal entry, not an edge derivative.

| Pair | $(R,S)$ | $h$ | $f^t$ | $Q(M^{-1}f)^t$ |
|---|---|---|---|---|
| $(1,2)$ | $(R_1,Z)$ | $b$ | $(-b_1,-a)$ | $(-v,-x)$ |
| $(1,0)$ | $(R_1,T)$ | $zQ+xy$ | $(-b_1,a-b_1)$ | $(-(v+x),x)$ |
| $(0,2)$ | $(T,Z)$ | $sQ+vy$ | $(b_1-a,-a)$ | $(v,-(v+x))$ |

In all three cases $\det M=GQ$. Put $L=f/\sqrt Y$ and
$$
 I_k=\int_{u_1,u_2>0} e^{-u^tMu}(L^tu)^k\,du_1du_2.
$$
Use $\tau=1$ or $-1$ for forward or reversed order on the
short line. The complete scalar, including the derivative factors,
is
$$
 \frac{(-1)^{J_A}(3+J)!\,\sigma}{16\pi^3\xi^{4+J}}
 \sum_{m\ge0}\frac{(-2\tau c)^m}{m!}
 \frac{\Gamma((m+1)/2)}2
 \int_{\rm pr}\int_0^y \frac{\prod_i(H_i/G)^{j_i}}{G^3}
 \left[(D_0-mD_1)I_{m+1}
       +\frac{m(m+1)}2 D_1 I_{m-1}\right]\,\mathrm d d .
                                                               \tag{1}
$$
Omit the last term at $m=0$. To obtain this, in
[the path series (2)–(3)](../fourth/path.md#exact-evaluation-series)
undo the normalization of the two long-line gaps after switching
to resistances. This absorbs $1/\sqrt{RS}$ in their measure.
The remaining gap has moment
$\int_0^\infty e^{-t^2}t^m\,dt=\Gamma((m+1)/2)/2$.
The old $D$ multiplied by the seven resistances is our $D$,
and $\omega D=D_1$ by the
[split identity](../fourth/path_right.md#resistance-coordinates).
The two signed couplings are $f=(-\widetilde F_i,\widetilde F_j)^t$
in the same resistance convention, giving the table by direct
substitution. The jet factor is the one in the right-angle formula.

For $k\ge1$ integrate by parts in direction $M^{-1}L$ to get
$$
 2 I_k=(k-1)\,(L^tM^{-1}L)\, I_{k-2}
    +\frac{\Gamma(k/2)}2
      \sum_{\{i,j\}=\{1,2\}}(M^{-1}L)_i L_j^{k-1}M_{jj}^{-k/2}.
                                                               \tag{2}
$$
The two summands use ordered pairs. Omit the lowered moment at
$k=1$. The initial value follows by the wedge angle of the
image of the quadrant under $M^{1/2}$,
$$
 I_0=\frac{1}{2\sqrt{GQ}}\arctan\frac{\sqrt{GQ}}h .
$$
In particular $I_1$ is $\sqrt\pi/(4Q\sqrt Y)$ times the
right-angle factor (9). Thus (1) at zero gives (10) there,
including its sign.

The full Schur form at parallel alignment is positive
semidefinite, giving
$L^tM^{-1}L\le1$ and $|L_j|\le\sqrt{M_{jj}}$.
Every boundary term in (2), ignoring its numerical constant,
is therefore bounded by
$|(M^{-1}f)_i|/(\sqrt{Y M_{jj}})$ even after repeated lowering.
For $D_0$ these are the already convergent individual
right-angle integrals. For $D_1$ the two further majorants,
after the split, are
$$
 \frac{ytsz}{G^2 Q Y^{3/2}}
       \frac{v}{\sqrt Z},\qquad
 \frac{ytsz}{G^2 Q Y^{3/2}}
       \frac{x+v}{\sqrt T}.
                                                               \tag{3}
$$
The $R_1$ case follows by leaf exchange. Here is a finite
convergence check. For each nonempty proper subset of the six
variables let $\nu(P)$ be the least total exponent on this
subset in the polynomial $P$. With $(V,R)=(v,Z),(x+v,T)$
and subset size $a_0$, the minimum over the 62 subsets of
$$
  2a_0+2\nu(ytszV)-4\nu(G)-2\nu(Q)-3\nu(Y)-\nu(R)
$$
is $2$ in each case. This suffices since the polynomials $G,Y,R$
are sums of spanning tree complement monomials of the graph
and its edge deletions. On an ordered sector the greedy tree
including small resistances first realizes all nested minima
for the complements. Taking the largest coordinate to be one
and the other coordinates as products of successive ratios gives
a lower bound on each denominator by that monomial and an upper
bound on the numerator by a constant times the monomial of its
nested minimum exponents. The displayed numbers divided by two
are the corresponding exponents of the ratios plus one.
For the $I_0$ terms one can bound $I_0$ by a constant times
$1/\sqrt{RS}$ since the off-diagonal is positive. The
$m\ge1$ coefficients of $I_0$ contain either $D_1$ or at least
one power of $L^tM^{-1}L$. We give separate convergence checks
for those terms below.

For even $m$ every term of (2) has a single factor $\sqrt\pi$,
which combines with that of $\Gamma((m+1)/2)$. The remaining
powers are exactly those of (1) in the
[right-angle reduction](path_jets.md), after integrating out
the split. For odd $m$ the boundary terms have integer powers
of $Y$ and of $M_{jj}$. Only $I_0$ carries an angle or a square
root. In fact $L^t M^{-1} L=(v b_1+x a)/(QY)$ on every row.
Thus after the split the only denominator polynomials for
the angle terms are $G,Q,Y$ with a further $\sqrt{GQ}$,
and the possible angles have precisely the three displayed
values of $h$.

To finish the convergence check, after the split the two
majorants for $I_0$ just described are bounded respectively by
$$
 \frac{ytsz}{G^2Y\sqrt{RS}},\qquad
 \frac{y(yY+s b_1)(yY+za)(v b_1+x a)}
       {G^3 QY^2\sqrt{RS}}.
$$
The same subset test gives minimum doubled exponents $2,1$
on every row. Dropping the last factor $L^tM^{-1}L$ in the
second estimate would give zero on a face. With convergence
established the [one-angle proof](../../../../notes/reviews/2026-12-13-odd-path.md)
applies to the integer-power terms and the $I_0$ terms, giving
the stated odd result.

## 2. Taylor recurrence for the mixed chambers

Here $S=\partial_sG$ again. Put $C=G-zZ$.
For each [mixed chamber](../fourth/paired.md#every-ordering)
use two columns $U=(-e_i,e_j)$ determined by the first and
last local labels on line A, and likewise $V$ on B. Here
$e_i$ are the three unit columns in leaf, leaf, direct order.
For gap vectors $\lambda,\mu$ in the two positive quadrants let
$$
 L=\delta U\lambda,\quad K=\delta V\mu,\quad \delta=(-1,1,0).
$$
Define the symmetric matrices $\mathcal A,\mathcal B$ by
their diagonals $(X,Y,Z),(T,S,Z)$ and zero row sums. A third
matrix $\mathcal F$ has zero row and column sums, with upper
left block
$$
 \begin{pmatrix}
 -sv-sy-vy-vz&-ty+vz\\
 -sx+vz&-tv-tx-vx-vz
 \end{pmatrix}.
$$
Set
$$
 A=U^t\mathcal A U,\quad B=V^t\mathcal B V,\quad
 F=U^t\mathcal F V,\quad P=\lambda^tF\mu,\quad
 \eta=\frac{vG}{Z}.
$$
Use $\langle\,\rangle$ for unnormalized integration over both
positive quadrants with density
$\exp(-\lambda^tA\lambda-\mu^t B\mu)$.
The complete signed series is
$$
 \frac{(-1)^{J_A}(3+J)!\,\sigma}{4\pi^3\xi^{4+J}}
 \int_{\rm pr}
 \frac{z^2CZ}{G^3}\prod_i(H_i/G)^{j_i}
 \sum_{m\ge0}\frac{(-2c)^m}{m!}
 \left\langle P^m\left[\frac c2-(1-c^2)\eta LK\right]\right\rangle .
                                                               \tag{4}
$$
Use (11) of the [right-angle formulas](path_jets.md) for the
current shares. The signs of $L,K$ already include the chosen
relative order. To verify (4), in [the original Gaussian](../fourth/paired.md)
multiply the three quadratic blocks by $\Pi=xytsvz$.
The old ground determinant, tree without direct exchange and
full tree multiplied by $\Pi$ are respectively $zC,zZ,G$.
Undoing the gap normalization in both pairs introduces the
displayed matrices and $\Pi$ times the old $\eta$. The residual
factor of $\Pi^3$ cancels the resistance Jacobian $\Pi^{-3}$.
This yields (4) after inserting the endpoint correction.
In particular it gives the negative sign for the same order
at zero. For example when the direct exchange is first on
both lines the two first moments are
$$
 \left(\frac{\sqrt\pi}{4}\right)^2
 \frac{\sqrt Z-a/\sqrt Y}{GW}
 \frac{\sqrt Z-b/\sqrt S}{GQ}
$$
after multiplication, giving precisely (12).

We give the full moment rule including mixed polynomial
arguments. If $\ell_1,\ldots,\ell_k$ are column coefficients of
linear forms, integrate $\prod_r\ell_r^t\lambda$ over the first
quadrant against its Gaussian and call the result $M_k$.
For $k>0$ twice $M_k$ equals
$$
 \sum_{r=2}^k(\ell_1^tA^{-1}\ell_r)M_{k-2}^{\widehat1,\widehat r}
 +\frac{\Gamma(k/2)}{2}
   \sum_{\{i,j\}=\{1,2\}}
    (A^{-1}\ell_1)_i A_{jj}^{-k/2}
                  \prod_{r=2}^k(\ell_r)_j .
                                                               \tag{5}
$$
In the first sum delete the indicated factors, preserving
all others. This follows from the same integration by parts
as (2). The initial $M_0$ is
$\arctan(\sqrt{\det A}/A_{12})/(2\sqrt{\det A})$.
Use the identical rule with $B$ for the second pair. Each
factor $P$ joins one slot in each moment tensor by $F$.
Keep the resulting finite colorless matrix contractions
together.

Each summand after these contractions is absolutely integrable.
Indeed
$$
 \det A=GW,\quad \det B=GQ,\qquad
 \delta U A^{-1} U^t\delta^t=\frac Z{GW},\quad
 \delta V B^{-1} V^t\delta^t=\frac Z{GQ}.
$$
The parallel Schur form gives operator norm at most one for
$A^{-1/2} F B^{-1/2}$. In (5) measure each
$\ell$ by $|A^{-1/2}\ell|$. The two estimates
$$
 |(A^{-1}\ell)_i|\le
       \sqrt{A_{jj}/\det A}\,|A^{-1/2}\ell|,\qquad
 |(\ell)_j|\le\sqrt{A_{jj}}\,|A^{-1/2}\ell|
$$
bound each multilinear term by a numerical constant times
$(\det A)^{-1/2}$ and the product of input norms. The same
holds for $M_0$. To bound the full contraction, expand in
orthonormal bases for these norms. Each joined slot then costs
at most a fixed dimensional factor. When $\eta LK$ occurs,
the two extra norms times $\eta$ give $v/\sqrt{WQ}\le1$.
Thus a common majorant at any fixed degree is a constant
times
$$
                  \frac{z^2CZ}{G^4\sqrt{WQ}}.
$$
Its $z$ integration gives $1/(3Z^2\sqrt{WQ})$.
Fixing $v=1$ and integrating $x,t$ at fixed $Q,W$ leaves
$(Q-1)(W-1)/(3(QW-1)^2\sqrt{WQ})$ over $Q,W>1$.
This is bounded near $(1,1)$ and integrable at infinity.
The proof avoids a termwise estimate on coordinate expansions
before contracting the copies of $F$.

For an even Taylor order the $c/2$ term has $m$ odd,
the second has $m$ even, including the shift by two. Hence
both Gaussian tensor degrees are odd. Each half ends on one
boundary summand of (5), producing exactly one factor
$\sqrt\pi$. Rational denominators from the lowerings use
$GW,GQ$ only. The $Z$ in $\eta$ cancels the outside $Z$.
After contraction, each integral therefore has the form
$$
          \int_{\rm pr}
 \frac{\text{polynomial}}{G^kQ^hW^l R^{i+1/2}D^{j+1/2}},
 \qquad R\in\{X,Y,Z\},\quad D\in\{T,S,Z\}.                    \tag{6}
$$
All powers outside the indicated halves are nonnegative
integers. For odd Taylor orders use the same formula with
even tensor degrees. In the terms where both moments reach
boundary summands the powers of $R,D$ are then integers.
The remaining terms have one or two copies of $M_0$,
as specified above.

## 3. Reducing all the boundary integrals

The next two reductions work also with integer powers at
both selected edges. Interchanging the two lines and the
two leaves as in Section 4 of [the right-angle calculation](path_jets.md)
reduces (6) to $Y,Z$ or $Y,S$ or $Y,T$ or $Z,Z$.
The case $Z,Z$ simply has power zero on $Y$ and integral
power on $Z$. In case $Y,S$ interchange vertices $1,3$.
This preserves $Q$ and sends $S$ to $Z$ but sends $W$ to
$x+t+z$. We therefore need the following two extensions of
the right-angle charts.

### Adjacent edges with both triangle denominators

Allow $Q,W$ and $x+t+z$ all to nonnegative integer powers
in the denominator together with $G,Y,Z$ in the preceding
ranges. Set $W=1$ and now take the **actual** roots
$A=\sqrt Y,\ B=\sqrt Z$. Put
$$
 p=t/A,\quad q=v/B,\quad r=(x+tv)/(AB),\quad
 k=r-pq,\quad D=1-r^2+p^2+q^2+2rpq .
$$
Here $k$ is a variable local to this chart.
The ranges are $0<r<1,\ q>0,\ 0<p<r/q$, with
$$
 x=ABk,\quad t=pA,\quad v=qB,\quad
 G=A^2 B^2(1-r^2),\qquad
 Q=B^2(1+q^2),\quad x+t+z=A^2(1+p^2).
$$
Indeed $r<1$ by the determinant identity. Positivity of
$z,y,s$ gives a triangle in $(A,B)$,
$$
 (1+p^2)A-kB>p,\qquad (1+q^2)B-kA>q,\qquad pA+qB<1 .
$$
Its three corners are
$$
 \left(\frac{p+rq}D,\frac{q+rp}D\right),\qquad
 \left(\frac1{p+rq},\frac r{p+rq}\right),\qquad
 \left(\frac r{q+rp},\frac1{q+rp}\right).
$$
Each is positive, with increasing second coordinates $b_1,b_2,b_3$
in the displayed order, since $r<1$ and $k>0$.
The volume factor is $4A^3 B^3$ in $A,B,p,q,r$ by
first using $Y,Z$ in place of $z,y$.
At fixed $p,q,r$ the entire integrand is a Laurent polynomial
in $A,B$.

Take an $A$ primitive. Subtract the value on
$A=(p+kB)/(1+p^2)$ over the **whole** interval $(b_1,b_3)$.
Add the values on $A=((1+q^2)B-q)/k$ over $(b_1,b_2)$ and
$A=(1-qB)/p$ over $(b_2,b_3)$.
The corresponding $B$ poles are zero and respectively
$$
             -p/k,\qquad q/(1+q^2),\qquad 1/q .
$$
Pair a pole only with the endpoints of its own interval.
For example there is no need to evaluate the lower primitive
at $b_2$. The differences within these three separate lists
have factors only among
$$
 p,q,r,\ 1\pm r,\ k,\ p+rq,\ q+rp,\ D,\
                       1+p^2,\ 1+q^2 .
$$
After integrating the first two variables the weight is at
most two.

Thus the $p$ letters are
$$
 0,\quad r/q,\quad -rq,\quad -q/r,\quad\pm\mathrm i,\quad
              -rq\pm\mathrm i\sqrt{1-r^2}\sqrt{1+q^2}.
$$
For precision about initial values at $p=0$, in the first
two intervals the limiting $B$ endpoints are
$q/(1-r^2+q^2)$ and $1/q$, separated from the poles on
those intervals. The third interval shrinks at $1/q$.
In it use $B=1/q-pb$ with limiting $b$ endpoints
$r/q^2,1/(rq^2)$. The upper $A$ bound there becomes $qb$.
The starting constants therefore use precisely the allowed
$q$ factors, with $\log r$ from the shrinking interval.
The same statements apply to endpoint expansions if separated
rational prefactors have poles in $p$.

Since $D(\pm\mathrm i)=(q\pm\mathrm i r)^2$, pairwise
differences of the $p$ letters add no $q$ factors to the
right-angle list. Use $q=2u/(1-u^2)$ and $r=2w/(1+w^2)$.
For initial values at $q=0$ normalize $p$ by $p=(r/q)t$.
The nonconstant $t$ letters are
$$
 -q^2,\quad -q^2/r^2,\quad\pm\mathrm i q/r,\qquad
 -q^2\pm\mathrm i(q/r)\sqrt{1-r^2}\sqrt{1+q^2}.
$$
The scales are $1,q,q^2$. Split the interval at
$q^{1/2},q^{3/2}$ and rescale each piece by its own scale.
The limiting nonzero letters on the middle and smallest
scales are respectively
$\pm\mathrm i/r,\pm\mathrm i\sqrt{1-r^2}/r$ and
$-1,-1/r^2$. These two shorter paths run from zero to
infinity in the scaled variables, with logarithms regularized
as in the [endpoint rule](path_jets.md#starting-constants-and-the-final-alphabet).
Replacing the other letters by zero or discarding them when
they escape costs at most a constant times a positive half
power times powers of the logarithm, by the same split estimate.
For variation of $w$ on these full paths only mutual differences,
zero and infinity are needed. In the middle group one may
rescale by $r$ to remove $1/r$ and record the corresponding
logarithms. In the small group at $r=0$ one letter escapes
to infinity on a separate scale, with slope $-1$ in the
variable multiplied by $r^2$. All resulting $w$ factors lie
among $w,1\pm w,1\pm\mathrm i w$. The initial $B$ values
above use $q/(1-r^2+q^2),1/q,q/(1+q^2)$ and zero.
Their differences give $q,1\pm r,r,1+q^2,1-r^2+q^2$.
At $q=0$ the two small endpoints divided by $q$ have limits
$1/(1-r^2)$ and $1$, with the other at scale $1/q$.
As $r\downarrow0$ the first two coalesce with separation
$r^2/(1-r^2)$, yielding only the same logarithms and unit
interval constants.

Consequently the remaining $u,w$ integrations use exactly
the upper alphabets (6) and (7) of the right-angle proof.
All interior collisions in $w$ are removable by that argument.
This proves the adjacent bound of level eight, weight at
most five.

### Opposite edges with both triangle denominators

Use the opposite chart (2)–(3) of
[the right-angle proof](path_jets.md#opposite-edges), fixing $Q=1$.
To avoid confusion, $A$ in this chart is $x+v+s+z$ and
$\sigma$ here names its signed integration variable.
The additional denominator is
$$
 W=t+Ar=\frac{Ar(1-r)}{B^2}(1+R^2 B^2).
$$
All arguments about parity of the integrand in $E$ are
unchanged, also when both half powers become integers.
Integrate $|\sigma|$ over $(0,g)$, producing rational factors
and $\log(1\pm PgB)$. Integration in $E^2$ still has only
negative or zero poles. In the following table, write a
positive entry $a$ in a pole list to mean the pole $-a^2$.
The last column gives the new $B$ poles from differences,
with either sign. Include $0,\pm1,\pm1/(Pg)$ throughout.

| $R$ | Nonzero $E^2$ pole list | Additional $B$ poles up to sign |
|---|---|---|
| $Eg$ | $1,1/P,1/g,1/(gB)$ | $1/g,P/g$ |
| $E/g$ | $1,1/P,g,g/B$ | $g,Pg$ |
| $g/E$ | $1,1/P,g,gB$ | $1/g,1/(Pg)$ |
| $1/(Eg)$ | $1,1/P,1/g,B/g$ | $g,g/P$ |

This second integration adds only logarithms of $B,g,P$.
Take the $B$ primitive separately in each row. Pairwise
differences in that row give $g$ letters in
$$
  0,\quad\pm1,\quad\pm\mathrm i,\quad
  \pm P,\quad\pm1/P,\quad\pm\mathrm i/P,\quad
  \pm1/\sqrt P,\quad\pm\mathrm i/\sqrt P .
                                                               \tag{7}
$$
Only the first and fourth rows require a split at $B=P/g$
or $B=g/P$ when inside the interval. Other moving positive
letters inside the interval also use the ordinary one-sided
constant terms. All such poles are removable in the sum
because the colliding $E^2$ poles remain negative. For
example the second row has two such possible split points
$B=g,Pg$. One may equivalently detour in the complex $B$
plane consistently for all pieces. Holomorphy follows by
subtracting endpoint expansions of the $E^2$ integrand first.
The combined function after $B$ integration is also regular
at the apparent collision $g=P$. At fixed interior $P,g$,
all positive $B$ powers in the original denominators
$1+R^2 B^2$ and $1-P^2\sigma^2 B^2$ change by uniformly
bounded relative factors in a small complex neighborhood,
using $\sigma=\pm g t,\ 0<t<1$. More explicitly the
$E^2$ pole positions in the table are monomials with
nonvanishing leading coefficients as $B\downarrow0$.
Partial fractions grouped by their powers of $B$ are
analytic also when leading coefficients within one group
coincide. This follows by enclosing each group after rescaling
by that power in a fixed contour away from zero and summing
residues there, using a single branch of the logarithm near
the negative poles. Thus the finite Taylor-logarithm
subtractions at $B=0$ are locally analytic in $P,g$.
At $B=1$ the original denominators have no zero for interior
parameters.

Finally put $P=u^2$ with $0<u<1$. Every nonzero letter in
(7) is a fourth root of unity times $u^a$ for
$a\in\{-2,-1,0,2\}$. Pairwise differences have nonzero
roots of order dividing $24$ since the exponent gaps are
$1,2,3,4$ and $4,8,12,16$ are possible orders before
using the signs. For the gap four, the letter with exponent
$2$ is $\pm u^2$. A letter with exponent $-2$ can include
$\pm\mathrm i/u^2$ only in the second row, which has **no**
exponent $2$. Thus the actual gap-four equations have
$u^4=\pm1$, as one must check before combining rows.
The direct factors in $P$ independent of $g$ from the table
also give only eighth roots or zero.

For the initial $B$ words at $g=0$, split into scales $1,g$
when letters shrink. The finite slopes in the smaller
group are up to signs $1,P,1/P$ and the scaled path runs
from zero to infinity. Limiting $B$ letters of fixed size
are $0,\pm1$. As $P$ varies the slope differences on each
row give poles only at zero and fourth roots of unity.
At $u=0$ the $g$ letters in (7) that shrink are
$\pm u^2$. The others remain fourth roots of unity or
escape. Thus successive endpoint scaling as above gives
starting constants of level dividing 24. The same split
works on the scaled paths when slopes tend to zero or
infinity with $P$, by inverting the part beyond one.
Integrating $g,u$ completes the five integrations.

This proves (6) and its integer-boundary version. All the
weights stated here are uniform in both Taylor order and
endpoint derivative order.

## 4. Uniform angular result for all 57 ordered diagrams

In the mixed odd terms where just one pair gives an angle,
exchange the two lines if needed to make the angle that of
the second pair. This gives a denominator $\sqrt{GQ}$
and an angle with tangent $\sqrt{GQ}$ divided by one of
$b,Z-b,zQ+xy$. The only possible additional edge factor in
the denominator is an integer power of $X,Y$ or $Z$.
The [single-angle proof](../../../../notes/reviews/2026-12-13-odd-path.md)
therefore gives level twelve, weight at most six.
The [two-angle proof](double_angle.md) gives level eight,
weight at most seven. Along with the level-24 contributions
of Section 3, these exhaust the mixed terms.

For any ordered scalar $S_j$ with the fixed color and coupling
conventions, the resulting common bound for every integer
$n\ge0$ is
$$
 \boxed{\pi^4 \xi^{4+J}[c^n]S_j(c)
    \ \text{is of level }24\ \text{and weight at most }8 .}
$$
Indeed $\pi$ has weight one at level four. The [24 direct
chambers](../../../circuit-general/rational-pole-closure/wilson/hyperlogs/README.md)
already have the bound with level four.
For the [three rings](ring_jets.md), use the
[angular coefficients](../../../../notes/reviews/2026-12-13-ring-jets.md)
of weight at most four with either $\pi^2$ or $\pi^3$ extracted.
Together with the 12 paths and 18 interleavings these give the
[complete list](../fourth/census.md). The result applies to
each term before summing over line orders. It does not
identify a finite combination of the same constants at an
arbitrary nonzero cosine.

The [replay](path_taylor.py) verifies both angular blocks,
all sector minima used in Section 1 and the two pole reductions.
The [two-angle replay](double_angle.py) verifies the
whole-plane contraction, both endpoint restrictions and the
final alphabets.

~~~sh
python3 -B path_taylor.py | cmp - path_taylor.json
python3 -B double_angle.py | cmp - double_angle.json
~~~
[Angular checks](path_taylor.json) ·
[Two-angle checks](double_angle.json) ·
[Independent Gaussian and endpoint audit](../../../../notes/reviews/2026-12-13-path-taylor.md)
