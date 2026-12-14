# Logarithmic systems for the last ratio of the fourteen exterior marks on core 0

All fourteen [exterior terms](elliptic0.md) admit a last-ratio
formula using **regular singular systems of size at most 34**.
Their matrices depend only on differences of a finite list of
algebraic points, independently of the numerator. They use two
constant two-by-two matrices and scalar half-integer residues.
We specify the kernels, initial data and endpoint operations.
In the final variable $c$ at most eleven successive differentials
suffice, allowing polynomial products of the kernels and complete
elliptic integrals in their coefficients. The size bound is per
system. We do not assert a minimum size or give a value for the
physical sum. The [other fifteen marks](last0.md) use a different
reduction.

## Physical chart and possible collisions

Use exactly the two sectors, signed permutations of the original
polynomial and measure of the [exterior calculation](elliptic0.md#sector-and-scale).
The [folded data](fold.json) have one mark on edge 1, twelve on
edge 2 and one on edge 4, all movable to 0. The six inner
lengths have no additional square root. Write
$$
 x=1+a,\quad y=1+b=c/x,\quad E_0=c-1,\quad
 t_*=\frac{x-1}{c-x},\quad m=-ct_*,\qquad
 x=\frac{c(1-m)}{c-m}.
$$
Here $a,b,1$ are the equivalent star lengths. Use $1<c<\infty$,
$1<x<c$, equivalently $-\infty<m<0$ in the reversed order.
Scale the exterior conductances and splits by $E_0$ so that
$H=1,G=a,K=b$. Thus the two triples of physical exterior
lengths are
$$
 E_0(z,v,w)/\Delta_1,\qquad E_0(1-z,G-v,K-w)/\Delta_2,
 \qquad v=rw,\qquad r=xt.
$$
Use $0<z<1$, $0<w<K$ and $0<t<t_*$. The second sector has
the labels interchanged as before. With the common $\pi$ and
inner factors kept outside, multiply the polynomial in these
lengths by
$$
 \boxed{
 E_0^{-16}\frac{c(c-1)}{(c-m)^2}
       w\sqrt z\,\Delta_1^4\Delta_2^{9/2}
       \,dz\,dw\,dt\,dm\,dc .}
 \tag{1}
$$
Indeed $da\,db=dx\,dc/x$ in positive measure and the $r$ change
supplies $x$. The star response contributes $E_0^{-3+15/2}$,
the three splits $E_0^{-3}$, the exterior network
$E_0^{12-30}$ and the distinguished root $E_0^{1/2}$.

Use the [two angle formulas](elliptic0.md#the-two-angle-integrals)
with
$$
 \begin{aligned}
 A&=(1+r)w,& B&=G+K-A,& C&=(G-rw)(K-w),\\
 W&=1+r+rw,& Y&=B+C,& h&=rw/(1+r),\\
 \Delta_1&=A(z+h),&\Delta_2&=Y-Bz,&
 Q&=AY+rw^2 B .
 \end{aligned}
$$
We first sharpen the pole calculation. The $w$ sites needed
together belong to **one** of the sets
$$
   \{0,K,G/r,Q/w=0,\infty\}
       \ \text{augmented by either }\ \{B=0,Y=0\}
                             \ \text{or }\ \{W=0\}.
 \tag{2}
$$
An equation denotes all of its roots. To see the separation,
first subtract the principal part at $z=-h$ on the conic
$F=z(Y-Bz)$. Subtract derivatives of $\sqrt F$ times negative
powers of $z+h$, retaining a simple fraction against $1/\sqrt F$.
In the local reduction the only divisions apart from constants
are by $A,h,Q$ since $F(-h)=-hQ/A$ and
$\Delta_2(-h)=Q/A$. Evaluation of the exact terms at one now
introduces $1+h=W/(1+r)$ and the class $C$. Subtracting those
derivatives and the simple fraction leaves no pole at $-h$.
Its subsequent reduction and endpoint evaluation use no $W$.
This argument holds at arbitrary powers of the original lengths.

For the angular terms the multipliers of $\theta,\phi$ have
finite $w$ poles only at $0,B=0$ and at $Q=0$ respectively.
In reducing the angles keep
$$
 d\arctan\sqrt f=\frac{d\log(1+f)}{2\sqrt f},
 \quad 1+\tan^2\theta=Y/C,\qquad
 1+\tan^2\phi=WY/(rwC).
$$
Split the logarithmic differential into a sum. In particular
the derivative of $\phi$ requires $W$ and $Y$ in **separate**
fractions. Its reciprocal tangent introduces no $B,Y,W$
denominator. The same holds for parameter derivatives of the
normalized angle integrals. The remaining conic has roots
$G/r,K$. Its normalized simple poles differentiate using only
their own positions and the two branch points and endpoints.
This proves (2), including reduction by parts.

Take leading coefficients, discriminants and pair differences
in each list (2), using resultants for the differences. Including
the endpoints, the resulting finite $t$ sites are the zeros of
$$
 \begin{gathered}
 t,\quad 1+t,\quad 1+ct,\quad 1+xt,\quad (c-x)t-x+1,\\
 1+2t+ct^2,\qquad (x-ct)^2+4xt .
 \end{gathered}
 \tag{3}
$$
For instance $Q/w=(1+r)(c-1)-x(1+2t+ct^2)w$ and the last
polynomial is the discriminant of $Y$ in $w$. Over algebraic
functions of $c$ the two pairs of quadratic roots are constant
and constant times $x$, respectively. No site is in the open
physical $t$ interval.

The unmarked inner integral has depth at most three in $x,c$
in the [differential sense](last3.md#tracking-the-inner-states).
For clarity, shift the two outgoing lengths to $A=a+y_1$,
$B=b+y_2$ in this paragraph. At fixed $A,B$ the normalized
determinant is independent of $a,b$. Expand the translated
polynomial first. The two partial derivatives of each remaining
integral are minus the respective face integrals with $A=a$ or
$B=b$. The [unmarked face](ten5.md#inner-integrals-depend-on-the-second-arm-by-the-same-rule)
has depth two, including the exceptional integral. By the
[one-pair restriction](last3.md#a-separation-inside-the-tripod-recurrence)
the sites for $A$ are $0,-B,-1,-B/(1+B)$ and infinity. The
shifted squares are $A+B,A+1$ and the paired logarithms use
the same endpoint and pole squares. At the boundary the squares
of the two hyperbolic tangent arguments and the three tangent
arguments are
$$
 \frac{a^2}{(a+b)(1+a)},\quad
 \frac{b^2}{(a+b)(1+b)},\quad
 \frac{ab}{a+b},\quad\frac{a}{b(1+a)},\quad\frac{a(1+b)}b .
$$
Their logarithmic derivatives and the
[derivatives of the exceptional integral](elliptic0.md#the-bound-on-the-last-integrated-ratio)
therefore need only the zeros of
$$
 a,\ b,\ a+1,\ b+1,\ a-1,\ b-1,\ a+b,\ a-b,\ ab+a+b
 \tag{4}
$$
and infinity. This includes interchanging $a,b$ and allows
unused points. All roots required are products of square roots
of these factors up to rational functions. To justify working
monomial by monomial use [dilation and interpolation](direct.md#two-separate-ratio-integrations)
on the original numerator. On a compact positive set of responses
the translated determinant has positive coefficients in the
lengths of the star network. Thus $A$ between $a$ and $a+1$
and $B$ between $b$ and $b+1$ give uniform comparison with
the respective face value, separately in either variable. This
proves convergence also for lower outgoing powers and the faces.
No matrix minor from a rational separation of the numerator
enters the pole calculation.

Apply the same leading-coefficient, discriminant and pair
calculation to (3) and include (4) and the response factors.
The following **eighteen points** in $x$ suffice. Take infinity
and the roots of
$$
\begin{gathered}
 x,\ x-1,\ x-2,\ x-c,\ 2x-c,\ x^2-c,\ x^2-2x+c,\ x^2+2x+c,\\
 (x+c)^2-4x,\qquad c^2+cx^2+6cx-8x,\qquad
 c(x+1)^2-4x .
\end{gathered}
\tag{5}
$$
In particular the images under $m=-ct_*$ include $0,1,\infty$.
The only finite collision factors in $c$ required by (5) or
its $m$ image are
$$
 \begin{aligned}
 &c,\ c-1,\ c-2,\ c-4,\ 9c-8,\ c+3,\ c+8,\\
 &c^2+16c-16,\quad c^2+4c-4,\quad c^2-5c+8,\quad
 c^2-8c+32,\quad c^2-c+16 .
 \end{aligned}
 \tag{6}
$$
Only $2,4$ occur inside the physical interval. These are
possible singularities of the systems, with no claim that
the combined answer is singular there.

## Which coefficient fields occur

Use rational coefficients over algebraic functions of $c$.
An ordinary coefficient in $m$ is a sum of rational multiples of
products of square roots of the linear factors at the images
of (5), with all poles supported at these points. Constant
factors in $m$, including the complete periods specified below,
may be kept outside. We verify that these coefficients suffice
except for **one** extra quadratic coordinate at a time.

After the $w$ integral use the [normalized pole and angle list](elliptic0.md#the-list-after-integrating-in-the-second-variable).
For a function $F$ with multiplier $1/\sqrt P$ its differential
has terms with the ratio $\sqrt{P/P'}$ times a lower function
of class $P'$. Thus exact integration by parts switches to
the lower class alone. Outside the $Y$ row, the following
table gives the $t$ parts of the classes up to squares and
factors of the response.

| Source | Class in $t$ |
|---|---|
| $0$, $B$ pole and first normalized angle | $1$ |
| Infinite pole | $t$ |
| $W$ pole | $t(1+t)(1+ct)$ |
| Nonzero $Q$ pole | $(1+t)(1+ct)$ |
| Second normalized angle | $t(1+2t+ct^2)$ |
| First angular endpoint at $K$ | $t_*-t$ |
| Second angular endpoint at $K$ | $t(1+ct)(t_*-t)$ |

The omitted response factors are supported by (5). The last
two functions are constants. For the two cubics fixed in $x$,
normalize the two basis forms by the inverse complete-period
matrix of the [elliptic rule](last3.md#transport-on-a-moving-elliptic-curve)
so that variation in $c$ is included as well as variation
in $m$. The arguments are $c$ and the ratio of the roots of
$1+2t+ct^2$, and their complements. A constant linear
rescaling of $t$ at fixed $c$ suffices for each. For the last
cubic use $q=t/t_*$ on the whole interval. The
[third-kind formulas](elliptic0.md#transport-on-the-moving-cubic)
reduce every derivative of its normalized simple poles to
ordinary coefficients times the column
$$
         V(m)=(\mathbb K(m),\mathbb E(m))^{\mathsf T}.
$$
The two regular forms integrate directly to combinations of
this column. It occurs at the bottom of the exterior calculation
and is never multiplied by another exterior function. It can
multiply an inner function.

For these reductions all $t$ poles, branch points and endpoints
are in (3) with infinity. Pole removal divides only by leading
coefficients, site differences and local leading terms at these
sites. The same holds for velocities of conic poles, and for
the explicit elliptic corrections after the indicated scalings.
Each normalized residue or endpoint therefore introduces only
ordinary coefficients, since all positions are rational in $x$
over algebraic functions of $c$. In taking a Laurent coefficient
of an endpoint expansion one uses the first nonzero coefficient
in a local physical parameter in place of a zero evaluation.
This requires only the same factors.

### The two roots of the remaining pole equation

For the $Y$ pole in $w$ use the [separate coordinate](elliptic0.md#the-list-after-integrating-in-the-second-variable)
$j=1-tw$ at its root. The equation and inverse are
$$
 xj^2+(ct-x)j-t=0,\qquad
               t=\frac{xj(1-j)}{cj-1}.
 \tag{7}
$$
The radical in this coordinate is $\sqrt j$ up to ordinary
coefficients and rational factors. The preimages of $0,t_*,\infty$
are respectively $\{0,1\}$, $\{1/x,-t_*\}$, $\{1/c,\infty\}$.
The critical points have $cj^2-2j+1=0$ and are over the last
quadratic in (3). In particular the two physical branches have
rational endpoints. Every lifted pole is quadratic at worst.
Its discriminant and the norms of pair differences are supported
on (5), by (7) and the resultant calculation. Hence the positions
themselves are ordinary coefficients.

The only possible extension comes from normalizing a conic
simple pole at $j=p$ by $\sqrt p$. Over $t=-1/x$, the two roots
satisfy
$$
      (\sqrt{p_+}\ \pm\sqrt{p_-})^2=(x^2+c\pm 2x)/x^2
$$
with the signs chosen so the product of the roots of $p_\pm$
is $1/x$. This uses only (5). The remaining possibilities are
$t=q$, with
$$
 q=-1,\quad -1/c,\quad\text{or a root of }1+2q+cq^2=0 .
$$
Use $p$ itself as coordinate in place of $m$ for that term.
Then
$$
 x=\frac{q(cp-1)}{p(1-p)},\qquad
 \frac{dx}{dp}=q\,\frac{cp^2-2p+1}{p^2(p-1)^2}.
 \tag{8}
$$
The two simple branch values already belong to (5), since
there $(x-cq)^2+4xq=0$. Thus the inverse image of (5)
consists generically of $2\cdot18-2=34$ points, including
$p=0,1,\infty$. The products of ordinary roots and $\sqrt p$
use only these points. They add no collision factor in $c$.
Indeed outside (6) the map has degree two with distinct branch
values in the list and the chosen $q$ is finite and nonzero.
The preimages remain disjoint there and $p=\infty$ is the
fixed second preimage of $x=0$.

To check that a second such coordinate is never needed in
the same coefficient, write $F_Y$ for the normalized $w$ pole
function. Its derivative uses only the lower endpoint at zero,
with the normalizing radical divided by $\sqrt{GK}$ up to
rational factors. Thus after reduction in $j$, a normalized
integral of the form
$$
        \int \frac{\sqrt p\,F_Y}{(j-p)\sqrt j}\,dj
$$
differentiates to endpoint terms and **rational** integrals in
$j$ with the single factor $\sqrt p$ and ordinary coefficients.
Indeed use the velocity $j\,dp/p$ and the $\sqrt j$ in $dF_Y$
cancels. The same cancellation holds for exact terms. Rational
simple poles at other quadratic positions $p'$ give logarithms
of endpoint differences with $p'$. Their derivatives require
$p'$ but no $\sqrt{p'}$. The endpoint values of $F_Y$ also
use only ordinary coefficients in their derivatives. Therefore
the descendants can stay in (8) once that change is made.
Conversely a higher integral reaching this row starts with
ordinary coefficients, by the preceding $t$ analysis. No
term on (8) needs the moving column $V(m)$.

The two normalized angular integrals have depth at most two
before the $t$ integration. Each level of this last integration,
including constants, costs at most two by the elliptic rule,
or one for a conic. The $Y$ row uses the conic rule and the
ordinary logarithms just described. Thus the exterior functions
have depth at most six with the period coefficients above and
the moving column allowed at depth zero. After taking products
with the inner functions, depth **nine** suffices.

## Explicit systems in the final ratio

Let $s=m$ or $p$ and let $r_i(c)$ be the distinct finite points
of the corresponding list. Their number is at most 17 or 33.
Decompose each coefficient by expanding products of square roots.
After absorbing squares into rational factors each summand is
a rational differential times
$$
 Y(s,c)F(s,c),\qquad
 Y=\sqrt{\prod_{i\in J}(s-r_i)}\,
 \begin{cases}
 1 & \text{in either coordinate},\\
 V(s) & \text{only for }s=m .
 \end{cases}
$$
Here $J$ is a subset of the finite sites, $F$ is a scalar
function from the depth calculation and $Y$ now denotes a scalar
or column. A reciprocal square root is moved to the numerator
by dividing by its square. Thus
$$
 dY=\sum_i A_i\,d\log(s-r_i)\,Y,\qquad
 A_i=\tfrac12{\bf1}_{i\in J} I + R_i .
$$
The matrices $R_i$ are zero except on the moving column at
the fixed sites $0,1$, where respectively
$$
 R_0=\frac12\begin{pmatrix}-1&1\\-1&1\end{pmatrix},\qquad
 R_1=\frac12\begin{pmatrix}0&-1\\0&0\end{pmatrix}.
 \tag{9}
$$
These follow from the two Legendre derivatives. In subscripts
$0,1$ here denote the locations.

For rational multipliers subtract derivatives of rational
multiples of $Y$ component by component. At a finite site
$r_i$ use $(s-r_i)^{-k}Y$, $k\ge1$. The leading matrix is
$-kI+A_i$, invertible since $R_i^2=0$. At infinity use $s^kY$
for $k\ge1$. The coefficient at degree $k-1$ is
$kI+\sum_i A_i$, also invertible since its eigenvalues are
$k+|J|/2$ in the scalar case and $k+|J|/2\pm1/2$ in the
column case. Subtract high finite poles first, then powers at
infinity. Only simple poles remain. Exact terms multiply $F$,
so integration by parts adds only endpoints and integrals of
lower functions. On the ordinary line a lower coefficient may
require (8). Pull the integral back to $p$ at that point,
splitting according to the chosen pole. As proved above this
is a scalar change and no second auxiliary change is required.

For the remaining integrals, on an oriented interval with
possibly moving endpoints, put
$$
 I_i(c)=\int\frac{Y(s,c) F(s,c)}{s-r_i(c)}\,ds .
$$
Primes on positions denote derivatives in $c$. The complete
transport is
$$
 \begin{aligned}
 dI_i={}&
   \sum_{j\ne i} A_j\,d\log(r_i-r_j)\,(I_i-I_j)\\
 &+\left[\frac{(s'-r_i')Y F}{s-r_i}\right]_{\rm ends} dc
 +dc\int\frac{Y(\partial_c+r_i'\partial_s)F}{s-r_i}\,ds .
 \end{aligned}
 \tag{10}
$$
Indeed the velocity $r_i'$ fixes the pole relative to $s$.
For $j\ne i$ use
$$
 \frac{r_i'-r_j'}{(s-r_i)(s-r_j)}
 =\frac{r_i'-r_j'}{r_i-r_j}
       \left(\frac{1}{s-r_i}-\frac{1}{s-r_j}\right).
$$
This also proves (10) for complex paths continued locally.

Use the first line of (10) as the full matrix one-form
$\mathcal M$ on the direct sum of the columns $I_i$. Use
$D$ for the column of remaining one-forms. The systems have
sizes bounded by

| Field | Sites | Entries per site | Size |
|---|---:|---:|---:|
| Ordinary $m$ | 17 | 1 | 17 |
| $m$ with Legendre column | 17 | 2 | 34 |
| Auxiliary $p$ | 33 | 1 | 33 |

All kernels needed in addition to the complete elliptic
integrals are now specified by
$$
 dX=\mathcal M X,\qquad X(c_0)=I,\qquad
 I_{\rm col}(c)=X(c)
 \left(I_{\rm col}(c_0)+\int_{c_0}^c X^{-1}D\right).
 \tag{11}
$$
Here $I_{\rm col}$ stacks the $I_i$. Each matrix is logarithmic
on the algebraic cover of the listed positions. In a local
uniformizing coordinate every nonzero meromorphic difference
has logarithmic derivative with at most a simple pole, including
at infinity. Thus these are regular singular systems with
possible singularities only above (6) and infinity. Their
determinants are algebraic since the trace of $\mathcal M$
is a sum of logarithmic derivatives of differences with rational
weights. Explicitly take the corresponding product with the
differences divided by their initial values. Hence the inverse
in (11) uses polynomial products of entries and algebraic factors.

This gives kernels independently of all physical initial values.
For example take $c_0=3/2,3,5$ on $(1,2),(2,4),(4,\infty)$
respectively. Expand $\mathcal M/dc=\sum M_n(c-c_0)^n$ on a
chosen regular branch. Starting at $X_0=I$, use
$$
               X_{n+1}=\frac1{n+1}\sum_{k=0}^n M_kX_{n-k}.
$$
Continue along each interval. All series coefficients at these
base points are algebraic. Convergence on ordinary disks follows
by successively integrating the bounded analytic matrix on each
smaller disk, with the order-$n$ term bounded by the $n$th
power of the path length times the matrix bound, divided by
$n!$. In particular this prescription for $X$ has no unknown
period of the original graph.

For $I_{\rm col}(c_0)$ use the integrals at that fixed value
with the [ten-integration prescription](elliptic0.md#the-bound-on-the-last-integrated-ratio).
At a regular setting the $t$ basis or pole integrals can be
initialized by integrating the downward differential equations
on a fixed algebraic curve. In $s$ the only nonalgebraic
coefficient depending on $s$ itself is the specified Legendre
column. The required initial data involve no free terminal
parameter. A normalized pole in $m$ on the moving cubic has
only the Legendre column on its right-hand side, so the use
of (11) does not require a system for products of two such
columns.

For a function of depth $d$ the last line of (10) uses endpoint
values of depth at most $d$ and integrals of strictly lower
functions. The latter cost at most $d$ by induction. Therefore
(11) costs at most $d+1$ successive differentials in $c$, counting
the specified matrix entries as coefficients. The final measure
in (1) requires one further differential. This gives the bound
$9+1+1=11$.

### Cutoffs and constants

Use continuous physical square roots on the open sectors,
then continue all branches from those values. Split the $m$
interval at real punctures and lift each interval in (8)
continuously. The two branch values of (8) are included in
the splitting list. A collision relevant only for separated
terms can be handled on its two sides with the same cutoff in
the original coordinate. Keep the velocity terms in (10)
before extracting constants. In particular the derivative of
an artificial endpoint is taken **with the cutoff held fixed**
in that coordinate.

At fixed regular $c$ the local expansions in $m$ or $p$ are
Laurent series on finite covers times polynomials in logarithms.
For $V$ this follows from the [Legendre equation](elliptic0.md#the-bound-on-the-last-integrated-ratio)
at zero, one and infinity. All other cases follow by integrating
the downward equations, which also give the expansion coefficients
needed when an endpoint factor has a pole. In particular an
endpoint constant of $F$ differentiates to lower functions,
using the total derivative along the cutoff. Including the
Taylor coefficients of a regular $V$ at a moving endpoint
requires only the two complete integrals there by (9).
At singular sites of $V$ the leading constants are fixed by
its defining integrals or continuation. These facts justify
the endpoint depth bound and (10) by taking the coefficient
of the constant term on both sides. At the final $c$ endpoints
take the one-sided limit of the **combined** primitive only.
The original absolute integral and the positive changes of
variables justify these limits. Separate summands of (11)
need not have finite limits.

## An exact test through the last ratio

Use the [positive exterior and inner control](elliptic0.md#a-positive-control-with-a-moving-complete-integral),
including its response weight, up to the elliptic moment.
In place of the final $c^{-5}$ insert
$(c-1)^{-7/2}(1-m)/(c-m)^2$. The remaining two-variable
density is
$$
           \frac{8\pi}{45}\frac{\mathbb K(m)}{(c-m)^2}
                  \,dm\,dc,\qquad m<0,\quad c>1 .
$$
We evaluate its inner integral by the transport and determine
the full dependence on $c$. Define
$$
 U(c)=\lim_{R\to\infty}
 \left(\int_{-R}^0\frac{V(m)}{c-m}\,dm-
               \binom{0}{2\sqrt R}\right).
$$
Both components are analytic near $c=1$. Indeed
$\mathbb K(-R)$ is bounded by a constant times
$\log(2+R)/\sqrt R$ for $R\ge1$ by the defining integral.
The same bound holds for $\mathbb E(-R)-\sqrt R$ by rationalizing
$\sqrt{1+Rq}-\sqrt{Rq}$ under that integral. The first component
of $U(1)$ is the moment $\pi^2/2$ from the control. Since
$$
       2(\mathbb K-\mathbb E)'=\mathbb E/(1-m)
$$
the second component vanishes at one. Differentiate and
integrate by parts in $m$. The upper endpoint gives $-V(0)/c$,
cancelled by the constant from $R_0$ since
$$
 \frac{R_0 V(m)}{m}=\mathbb E'(m)\binom11,\qquad
 \lim_{R\to\infty}(\mathbb E(-R)-\sqrt R)=0 .
$$
The $R_1$ term uses $R_1U(1)=0$. More explicitly use
$1/((m-u)(c-m))=(1/(m-u)+1/(c-m))/(c-u)$ for $u=0,1$,
keeping the same lower truncation in both fractions. This
gives the two-entry instance of (10) after endpoint evaluation,
$$
 U'=\left(\frac{R_0}{c}+\frac{R_1}{c-1}\right)U,\qquad
 U(1)=\binom{\pi^2/2}{0}.
$$
There is a unique analytic solution with this initial value
since $nI-R_1$ is invertible for every integer $n\ge1$.
Substitution of the reflected Legendre column gives
$$
 U(c)=\pi\binom{\mathbb K(1-c)}
                    {\mathbb K(1-c)-\mathbb E(1-c)}.
$$
In particular the inner double-pole integral equals
$-\pi\,\partial_c\mathbb K(1-c)$. Its primitive tends to
zero at infinity. The full value is
$$
                    \boxed{\frac{4\pi^3}{45}} .
$$
This test uses a specified positive weight and makes no
identification with a physical coefficient.

The [exact replay](move0.py) checks the two lists (2), the
collision calculation through (6), the pullback and all twelve
auxiliary counts at the three initial settings, the pole
reduction and transport identities and twelve Taylor orders
of the test. Compare with the [receipt](move0.json).

~~~sh
python3 -B move0.py | cmp - move0.json
~~~
