# Both adjacent-square Wilson channels in algebraic words

For graph 3 in the [fourth-order connection](../resistance.md),
both $\pi^3J_3(P_b)$ and $\pi^3J_3(P_d)$ are finite algebraic
linear combinations of multiple polylogarithms with algebraic
arguments and weight at most six. The finite formula (4) below
uses the two signed polynomials of 3,365 and 535 terms. It keeps
the partial fractions and word primitives factored. The
[replay](check.py) verifies the changes of variables, finite
letters, all 25 radial primitives, and the rational coefficient
functions at three points for each channel.

Here weight counts the number of logarithmic differentials in an
ordered integral. For the final integrations we give an alphabet by
polynomials of degree at most four over $\mathbb Q(i)$, $i^2=-1$.
Real letters in the open interval are passed above. Such words
can equivalently be expressed using unit-interval convergent
words with algebraic letters. Split the path at its real letters
and rescale the segments. Each small semicircle gives powers of
$-i\pi$ divided by factorials from its own letter, with all other
letters negligible there. The logarithms of algebraic segment lengths
are themselves words of length one. Use a common cutoff and remove
initial zeros and final ones by shuffling as in the
[opposite square](../square-opposite/README.md#a-finite-word-formula).

## The triangle touching the paired spokes

The eight resistances $a,b,c,d,e,f,g,h$ label the edges
$02,03,14,15,23,24,35,45$, respectively. The pole exponent in
the transverse determinant is $q/2$, where $q=9$ in the $b$ channel
and $q=7$ in the $d$ channel. Put $m=(q-3)/2$.

Write $S=a+b+e$ and replace the first triangle by
$$
 u=ae/S,\qquad v=be/S,\qquad w=ab/S,\qquad L=uv+w(u+v).
$$
Then $a=L/v,\ b=L/u,\ e=L/w,\ S=L^2/(uvw)$ and the absolute
inverse Jacobian is $L^3/(uvw)^2$ by differentiation. Now put
$F=f+u,\ G=g+v$ and invert the triple $F,G,w$ with common divisor
$FG+w(F+G)$. Divide $u,v$ by the same divisor. Thus the new five
variables $W,Z,j,U,V$ satisfy
$$
 M=ZW+j(Z+W),\qquad (F,G,w,u,v)=(W,Z,j,U,V)/M .
$$
As for the opposite square, the triple contributes the absolute
inverse Jacobian $M^{-3}$ and the two extra variables give $M^{-2}$.
For the remaining edge take the projective section $j+1/h=1$.
The scaling vector differentiates its logarithm to $-1$, giving
$h=1/(1-j)$ and the measure factor $(1-j)^{-2}$ by the derivative
in $h$. Now $0<j<1,\ 0<U<W,\ 0<V<Z$ with $W,Z>0$.
Define
$$
 T=D^2=Z+W+ZW,\quad D>0,\quad Q=1+D^2,\quad k=1+Z,
 \qquad N=UV,\quad B=U+V,\quad R=N+jB,\quad A=N+j(T-N).
$$
In particular $W=Q/k-1$, $1<k<Q$ and $dZ\,dW=2D\,dk\,dD/k$
as unsigned measures. Direct substitutions give
$$
\begin{aligned}
 (a,b,e,f,g)&=(R/V,R/U,R/j,W-U,Z-V)/M,\qquad S=\frac{R^2}{MNj},\\
 X&=\frac{A}{Mj(1-j)},\qquad H=\frac{S T}{M(1-j)},\\
 Y&=\frac S{M(1-j)}\left(1+kc+\frac Qk d+Tcd\right).
\end{aligned} \tag{1}
$$
The [integer check](check.py) clears the three equations by
multiplying all inputs by $MNj(1-j)$ and using homogeneity.

## The coefficient functions

For a monomial in the integer numerator $P$ let
$p_{\alpha\beta il efgh}$ be its signed coefficient, with
exponents in the stated edge order. In these formulas $i$ is the
exponent of $c$ and $e,f,g,h$ in indices or exponents are integers.
The first four exponents are at most $m$, the last four at most
$m+1$. The simultaneous exchanges $a,b$ and $c,d$ and $f,g$
preserve each numerator.

For fixed $i,l$ set
$$
 C^{(q)}_{il}=2\,k^{l-i}\,
 \frac{l!\,2^{l+1}}{\prod_{n=1}^{l+1}(q-2n)}
 \sum_{r=0}^i(-1)^{i-r}\binom ir D^{-2s-1}V_{s,l+1}(D),
 \qquad s=r+l-m . \tag{2}
$$
Here $s$ depends on the summation index. The functions $V$ are
the [elementary radial primitives](../square-opposite/README.md#three-elementary-integrations)
of $z^s/(1+z)^{l+1}$ with $z=t^2$ and measure $dt$ from $D$ to
infinity. Since $s<l+1$, partial fractions give only rational
functions and rational multiples of $\arctan(1/D)$.
In fact integrating $d$ in the last bracket of (1) to the power
$-q/2$ against $d^l$ gives the indicated beta factor times
$(1+kc)^{l+1-q/2}/(Q/k+D^2c)^{l+1}$. Then integrating against
$c^i$ by $t=D\sqrt{1+kc}$ gives exactly (2).

Before substituting monomials, multiplying together the three
Jacobian factors and the inverse determinants outside that bracket
gives
$$
 \frac{R^3}{(Nj)^2}M^{-5}(1-j)^{-2}
 \frac{M j(1-j)}{A}
 \frac{1}{D}\left(\frac{M(1-j)}{S}\right)^{(q+1)/2}
 =\frac{M^{2m}N^m j^{m+1}(1-j)^{m+1}}{D A R^{2m+1}}.
$$
Use $\mathcal P_z$ for the finite word primitive in the variable
$z$ evaluated at its upper endpoint minus its lower endpoint. The
first four endpoints for $j,U,V,k$ are the intervals
$[0,1],[0,W],[0,Z],[1,Q]$. The last operator $\mathcal P_D$ uses
$0<D<\infty$ by the substitution $D=2t/(1-t^2)$, $0<t<1$,
including the ordinary derivative. Details of the contours and
the constants in these operations are below.

Define
$$
\begin{aligned}
 K_q={}&\frac{2}{2359296\,k}
 \sum_{\alpha,\beta,i,l,e,f,g,h} p_{\alpha\beta il efgh}\,
 C^{(q)}_{il}\ U^{m-\beta}V^{m-\alpha}(W-U)^f(Z-V)^g\\
 &\hspace{4mm}\cdot\mathcal P_j
 \left[
 \frac{j^{m+1-e}(1-j)^{m+1-h}
 R^{\alpha+\beta+e-2m-1}
 M^{2m-\alpha-\beta-e-f-g}}{A}
 \right].
\end{aligned}\tag{3}
$$
The $j$ operation is ordinary rational integration by partial
fractions. A simple pole at $z$ gives $\log((1-z)/(-z))$ and a
pole of order $n>1$ gives $((1-z)^{1-n}-(-z)^{1-n})/(1-n)$,
each times its coefficient. All poles lie on the negative real axis
in the interior before deforming the contours. Thus the answer is
$$
 \boxed{\displaystyle
 \pi^3 J_3(P)=\mathcal P_D\mathcal P_k\mathcal P_V\mathcal P_U K_q .
 } \tag{4}
$$
At each of the [sample points](check.json) in the coordinates
$(D,k,U/W,V/Z)$ the function **kernel** returns eight rational
coefficients in (3), for
$$
 1,\quad \log(T/N),\quad \log((N+B)/N),\quad
 \log(T/(ZW))
$$
and then these four multiplied by $\arctan(1/D)$. The partial
fraction replay checks the whole rational function of $j$ by
interpolation after clearing all poles.

Use the [word rules](../square-opposite/README.md#a-finite-word-formula).
In particular take partial fractions in the integration variable,
append a simple pole to the word, and use integration by parts
with a rational primitive for higher powers and the polynomial
part. Differentiate moving endpoint words by deleting each
letter and taking the logarithmic differential of the ratio of
the successive differences. Use a common cutoff within each sum,
including enough terms of the power-log expansion for any rational
poles, before taking its constant. Formula (4) is justified for
these common cutoffs by [absolute convergence](../resistance.md#convergence-and-another-integration)
for every monomial. No integration of separately divergent partial
fractions is required.

## Keeping the next letters linear

From here on use $P_*=ZW,\ J=Z+W$, so that $T=P_*+J$, and introduce
$$
 F_*=JN-P_* B,\qquad G_*=N-P_*,\qquad L_*=N+B-T .
$$
The three pairwise resultants of $A,R,M$ with respect to $j$ are,
up to signs, $N L_*,F_*,T G_*$. The affine factors needed in $U$
after the first partial fractions are as follows. The two endpoints
$U,U-W$ are always included. Coefficients independent of $U$
such as $J,T,P_*$ are retained as well.

| Source in $j$ | Additional factors in $U$ |
|---|---|
| $R$ pole | $N,B,N+B,F_*,L_*$ |
| $M$ pole | $F_*,G_*$ |
| $A$ pole | $N,N-T,G_*,L_*$ |
| Polynomial part | $B,N-T$ |

Indeed a pole coefficient is obtained by substituting the root
and differentiating the remaining factors there. This introduces
only the slope of the pole and its resultants with the other
factors. Integrating powers adds that pole's endpoint values. The
polynomial part is obtained by division at infinity using only
slopes. In the first row the logarithm can be taken as
$$
 \log((N+B)/N)=-\log U+\log(1+(1+V)U/V),
$$
so it uses $U$ letters $0,-V/(1+V)$. The other logarithms need at
most the letter zero in $U$.

Split the first row further when doing partial fractions in $U$.

* For all finite poles **except** $F_*=0$, evaluate $F_*$ at the
  chosen pole without dividing by its own slope. The only new
  denominators from it are therefore its resultants. In particular
  the logarithm in this row contains no $F_*$ letter.
* For the $F_*$ pole and the polynomial part, retain the slopes of
  every factor but take only the resultants involving $F_*$ or
  between the endpoints and the logarithm letters. Indeed only
  the chosen pole and logarithm letters enter the word primitives.
  This avoids forming differences between two unrelated poles.

The following table lists admissible $V$ letters and the extra
$k$ letters beyond $0,1,Q,1\pm iD$ for each of these five rows.
Here $E=\sqrt Q$, $V_*=P_*/J$.

| Row | $V$ | Additional $k$ |
|---|---|---|
| Other $R$ poles in $U$ | $0,Z,W,-1,-W,-W/(1+W),\pm iD,T$ | $-Q,\pm E,Q/2,Q/(1-D^2),Q^2,Q(1\pm iD)$ |
| $F_*$ pole or polynomial in the $R$ row | $0,Z,W,-1,-W/(1+W),V_*$ | $-Q,\pm E,1-D^2$ |
| $M$ | $0,Z,W,V_*$ | $\pm E$ |
| $A$ | $0,Z,W,-1,T,T/W,\pm iD$ | $\pm E,Q/2,Q/(1-D^2),Q/(1\pm D)$ |
| Polynomial in $j$ | $0,Z,-W,\pm iD,T/W$ | none |

For example the $U$ resultant of $B$ and $L_*$ gives $V^2+T$
up to sign. The slope of $F_*$ gives $V_*$ and its resultant
with $L_*$ has roots $W,Z$. In $k$, $J=((k-1)^2+D^2)/k$,
and $Z-W=(k^2-Q)/k$. The [division check](check.py) verifies
the complete table using the stated $U$ slopes and resultants,
then all pairwise differences of the indicated $V$ entries within
each row, including numerator and denominator factors. Leading
coefficients are carried forward at both stages. Scaling $U,V$
to their unit intervals adds only factors of $W,Z$.

Now $D=2t/(1-t^2)$ gives $E=(1+t^2)/(1-t^2)$.
Every $k$ letter is rational in $t$ over $\mathbb Q(i)$. The
last letters are given explicitly by taking the zeros and poles of
the differences in each $k$ list including the common entries,
together with the leading coefficients carried down and the poles
and endpoints of the rational change and the arctangent. The
[receipt](check.json) lists the resulting monic polynomial factors.
This also checks the degree bound of four.

## Paths and starting constants

There are apparent interior poles, for example $V_*$. A single
deformation of the **outer** $k$ path suffices before evaluating
any partial fractions at fixed real $D>0$. Use
$$
 k=1+D^2 x,\qquad x=s+\frac i4s(1-s),\quad 0\le s\le1,
 \qquad U=W u_0,\quad V=Z v_0,\quad 0<u_0,v_0<1 .
$$
The two normalized inner intervals stay straight. In the region
between this curve and the real interval, $Z=D^2x$ and
$W=D^2(1-x)/k$ have arguments of absolute value at most
$\arctan(1/4)$ and $2\arctan(1/4)$ respectively. Their moduli
are bounded above and below by constant multiples of the values
on the real axis at the same $s$. Consequently each sum of positive
multiples of $Z,W,ZW$ has the same two-sided comparison by real
parts. In particular this holds for $R,M,A=(1-j)N+jT$ and the
bracket in (1) also has positive real part. The same argument with
nonnegative multiples handles the endpoints. For fixed interior
$u_0,v_0,j,c,d$ deform first by Cauchy's theorem. At the two ends
the normalized measure contributes $ZW$, and for $0<j<1$ none
of $R,M,A$ vanish there. The comparisons just given justify
integration in all remaining variables by the original absolute
bound applied monomial by monomial. The substitution into the
finite expression (2) is the continuation from the real interval.

On the open deformed path $F_*,G_*,L_*$ cannot vanish in the
open rectangle. For instance
$$
 -F_* = ZW\big(Wu_0(1-v_0)+Zv_0(1-u_0)\big),
 \quad -L_*=W(1-u_0)+Z(1-v_0)+ZW(1-u_0v_0).
$$
In the $V$ table the two dangerous normalized letters are $W/Z$
and $W/J$. Both lie strictly below the real axis since $Z/W$ is
in the upper half plane. The other letters besides the endpoints
are also off $0<v_0<1$. In particular $T/V$ has negative imaginary
part while $T/(ZW)=1+1/W+1/Z$ has real part greater than one.
The nonreal $k$ letters have real part $1$ or $Q$, so none lies
on the open $k$ path. Branches of logarithms are continued from
positive real data before the partial fraction split.

For the moving-word recursion use the following lower endpoint
data. Normalize the $U,V,k$ variables to $u_0,v_0,x$ as above,
so endpoint logarithms in the normalized variables have zero
regularized constants.

* As $v_0\to0^+$, the possible $U$ roots other than $0,W$ are
  $-V,-V/(1+V),P_*V/(JV-P_*),(T-V)/(1+V),P_*/V,T/V$.
  The first three, when present, have the same first term
  $-Zv_0$. In $u_0$ they may all be replaced for the leading
  power-log constant by $-(Z/W)v_0$. The next root gives $T/W$
  and the last two escape to infinity. Thus the starting constants
  use letters $0,1,T/W$ with logarithms of $Z/W$ and the explicit
  factors in (3). The differences and poles of these data in $k$
  are covered by $0,1,Q$ since $T/W-1=Q(k-1)/(Q-k)$.
* As $x\to0$ on the upper contour, $T/W$ tends to one with
  displacement $Qx/(1-x)$. All $v_0$ letters besides $0,1$ escape,
  except that $W/J=1-Z/J$ tends to one from below the real axis
  with $Z/J$ having first term $x$. Accordingly the remaining
  constants use letters $0,1$, possible multiples of $i\pi$,
  and logarithms of $D,Q$. In particular $W$ tends to $D^2$
  and $Z/W=kx/(1-x)$ has leading coefficient one.
* As $t\to0^+$, the finite limits of normalized $x$ letters
  $(k_{\rm letter}-1)/D^2$ are among $0,1,1/2,-1,2$.
  Only the fixed endpoint letters have limits zero or one.
  The upper contour avoids $1/2$. Thus one takes the limiting words
  on this contour and drops words containing an escaping letter.
  Explicitly $\log D$ has constant $\log2$, $\log Q$ has constant
  zero, and $\arctan(1/D)$ starts at $\pi/2$.

Here are details for the endpoint collisions. Remove fixed endpoint
logs by shuffling. For the first limit split the interval at
$u_0=\sqrt{v_0}$. On the upper part replace all small letters
by zero. Their kernels differ from the limiting kernel in integrated
absolute value by at most a constant times $\sqrt{v_0}$. On the lower
part put $y=u_0/((Z/W)v_0)$. All three nearby letters now tend
to $-1$, with error bounded by a constant times $v_0$. Their
kernels have the same integrated error bound along this ray since
it stays away from $-1$. The other nonzero finite letters before
scaling give integrated size bounded by a constant times
$\sqrt{v_0}$ here. This leaves constants at infinity for $0,-1$,
reduced to $0,1$ by $y/(1+y)$, and the scale logarithm.
The bounds continue to give zero error after multiplication by
any fixed power of the cutoff logarithm, which suffices since each
other singular kernel contributes at most logarithmic growth.
For fixed endpoint logarithms one obtains the same estimates
with powers of logarithms by splitting at the displacement size.

For the second limit split at distance $\sqrt{|x|}$ from one.
For the displaced $u_0$ letter use the distance to one divided
by $Qx/(1-x)$, giving letters $0,-1$. For the displaced $v_0$
letter use the distance divided by $Z/J$, giving letters $0,1$
on a ray below the positive real axis. The angle stays separated
from zero as $x$ starts on the prescribed curve. The same error
estimates apply. Constants at infinity on the latter ray use
a detour below one and inversion on the part beyond one, so only
$0,1$ words and $i\pi$ occur. The ray logarithms use the same
branches as the scale factors, hence cancel the cutoff direction.
In these arguments one needs the leading constants only for the
words. Any higher coefficients needed for rational poles are
computed from the logarithmic differential recursion by integrating
the series term by term. No new integration constants enter them.

Finally, apparent singularities on the open $t$ interval can
be passed above. Indeed the whole integral over the inner variables
is holomorphic near every positive real $D$ before any splitting.
Keep $x,u_0,v_0$ real on the normalized cube. Vary $D$ in a
small complex neighborhood of a fixed positive value. The factors
$Z,W,k$ and their positive sums and products in (1) again admit
the same sector estimates, uniformly on the cube. The absolute
integrating majorant at the fixed value is finite since variation
of positive $D$ on a compact interval gives two-sided comparisons
with any other point there, and the joint integral converges.
Thus analytic continuation of the sum from small positive $t$
along sufficiently small upper detours agrees with the original
integral. At zero and one keep the common endpoint constants as
in (4).

There is one letter from (2), at most one from the $j$ operation,
and at most four more from (4). Differentiating moving words
and restoring constants respects this budget. This proves the
weight-six bound for both channels.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
