# The opposite square gives only level-four periods through weight six

Take graph 4 in the [smoothed Wilson coefficient](../resistance.md).
The two spokes used by the order sign hit opposite corners. In the
convention there the $b$ channel vanishes. The $d$ contribution
multiplied by $\pi^3$ is a finite $\mathbb Q(i)$-linear combination of
the convergent words
$$
 \int_{0<t_1<\dots<t_n<1}
       \prod_{j=1}^{n}\frac{dt_j}{t_j-a_j},
 \qquad n\le6,\qquad a_j\in\{0,1,-1,i,-i\}.
 \tag{1}
$$
Here $i^2=-1$ in the alphabet. For a nonempty word the first letter differs from zero,
the last differs from one, and the empty word is one. These are cyclotomic multiple
polylogarithms of level four. Complex conjugation gives the real
form by averaging each coefficient times its word with its conjugate.

We give a finite formula below using partial fractions and word
primitives. The formula is kept in factored form. The
[check](check.py) reconstructs its 823 input coefficients, checks
both numerator symmetries, verifies the denominator substitutions,
replays the scalar primitives, and checks the allowed letters by
polynomial division. The [receipt](check.json) records three exact
rational evaluations of the four coefficient functions before word
integration. No numerical fitting of periods is used.

## Invert two triples

Use $a,b,c,d,e,f,g,h$ for the eight original resistances in edge
order $02,03,14,15,24,25,34,35$. Here $d$ also denotes a resistance
within the formulas. Write $P$ for the signed integer polynomial
after cancellation of one transverse determinant, so the density
for $\pi^3 J_4(P_d)$ is
$$
 \frac{P}{2359296\,X\sqrt{H}\,Y^{7/2}}.
$$
In this edge order let $p_{\alpha\beta ijefgh}$ be the coefficient in $P/192$ of the
monomial with exponent tuple $(\alpha,\beta,i,j,e,f,g,h)$. In the
coefficient formulas $i$ is a nonnegative integer, and the last four
indices are used only as exponents. Equivalently
use the pairs of eight-tuples and signed integers returned by
the function **square** in the [replay](check.py). All exponents on
the first four letters are at most two, on the last four at most
three, and $\alpha+e+f,\beta+g+h\le5$.

Divide $(a,e,f)$ by $ae+af+ef$ to obtain $(A,E,F)$, and
$(b,g,h)$ by $bg+bh+gh$ to obtain $(B,G,T)$. The inverse is of the
same form. Define
$$
 \begin{array}{lll}
 M=E+F,& N=G+T,& Z=E+G,\quad W=F+T,\\
 R=AM+EF,& S=BN+GT,& J=MS+NR.
 \end{array}
$$
The absolute inverse Jacobian is $(RS)^{-3}$. Indeed a triple
divided by a quadratic has the scalar derivative factor to the
third power times the absolute determinant of identity minus a
rank-one matrix of trace two. Fix the projective section $A+B=1$.
The original scaling vector differentiates $\log(A+B)$ to $-1$,
so the measure after this substitution is obtained by setting
$B=1-A$ and using $0<A<1$, with no further factor. Let
$$
 D=\sqrt{Z+W+ZW},\qquad Q=1+D^2,\qquad k=1+Z .
$$
The determinant substitutions give
$$
 X=\frac J{RS},\quad H=\frac{D^2}{RS},\quad
 Y=\frac{1+(1+W)c+(1+Z)d+D^2cd}{RS}.
 \tag{2}
$$
In particular $J=MN+MGT+NEF$ is independent of $A$. Including
the Jacobian leaves $(RS)^2$ multiplying $P$ at the inverse arguments.

## Three elementary integrations

For exponents $i,j$ on $c,d$, define
$$
 C_{ij}=2\,\mathrm B(j+1,5/2-j)(Q/k)^{j-i}
 \sum_{m=0}^i(-1)^{i-m}\binom im
 D^{-2l-1} V_{l,j+1}(D),\qquad l=m+j-2.
 \tag{3}
$$
In this sum $l$ depends on the summation index. The three beta
factors for $j=0,1,2$ are $2/5,4/15,16/15$. To compute $V_{l,n}$,
take partial fractions of $z^l/(1+z)^n$ and replace each power by
$$
 z^{-p}\mapsto D^{1-2p}/(2p-1),\qquad
 (1+z)^{-p}\mapsto U_p,\qquad
 U_1=\arctan(1/D),\quad
 U_p=\frac{(2p-3)U_{p-1}-D/(1+D^2)^{p-1}}{2p-2}\quad(p>1).
$$
These are the primitives from $D$ to infinity with $z=t^2$ and
measure $dt$, as follows by differentiation. Here $l<n$ so there
is no polynomial part. Indeed integrating $d$ first in the last
denominator of (2) yields the beta factor times
$(1+(Q/k)c)^{j-5/2}/(k+D^2c)^{j+1}$. Setting
$t=D\sqrt{1+(Q/k)c}$ in the remaining $c$ integral gives (3).
The endpoint at infinity uses the positive real arctangent.

For the $A$ integral put $\mu=\alpha+e+f-2$, $\nu=\beta+g+h-2$
and use the ordinary partial fractions
$$
 \frac{A^\alpha(1-A)^\beta}{R^\mu S^\nu}
 =\sum_{m\ge0}u_m A^m+
   \sum_{m=1}^\mu v_m R^{-m}+\sum_{m=1}^\nu w_m S^{-m}.
$$
Define a folded expression
$$
 L_{\alpha\beta\mu\nu}
 =\sum_{m\ge0}\frac{u_m}{m+1}
 +2v_1\log\frac{M+EF}{EF}\,\frac1M
 +2\sum_{m=2}^\mu v_m\frac{(EF)^{1-m}-(M+EF)^{1-m}}{M(m-1)} .
 \tag{4}
$$
An absent coefficient is zero. The factor two uses the simultaneous
exchange $(A,E,F)\leftrightarrow(B,G,T)$ in the complete numerator.
It exchanges the two families of poles and preserves the rectangle
$0<E<Z,\ 0<F<W$ with $G=Z-E,T=W-F$. Thus the contributions after
integration of the $S$ family equal those of the $R$ family.
The polynomial part is integrated just once.

For this step the separate integrals in the rectangle exist at
fixed $Z,W>0$. To see this normalize the pole factors to
$A+\rho,1-A+\sigma$, with $\rho=EF/M,\ \sigma=GT/N$.
Their separation $1+\rho+\sigma$ is at least one. After division
by $J=MN(1+\rho+\sigma)$ the outer powers at the first corner
are bounded by $M^{1-\alpha}$, and at the other by $N^{1-\beta}$.
The polynomial part has bounded normalized coefficients. At a pole
of order $m$ at $-\rho$ the factor $A^\alpha$ supplies at least
$\max(0,\alpha-\mu+m)$ powers of $\rho$ by Taylor expansion.
The integrated terms thus add at worst a logarithm and the power
$\min(0,3-e-f)$ of $\rho$. If $e+f>3$, multiplying back the
angular factors $(E/M)^e(F/M)^f$ leaves exponents $3-f,3-e\ge0$.
The total radial power is then $4-\alpha-e-f\ge-1$ against $M\,dM$.
The other corner obeys the same estimate. Elsewhere only integrable
endpoint logarithms can occur. This justifies the exchange before
the later changes of variables.

## A finite word formula

The second symmetry exchanges $E,F$ and $G,T$ simultaneously
and also exchanges $c,d$. It preserves the folded integrand after
the finite sum. Thus take just $F/W<E/Z$ with factor two and set
$$
 k=Q-D^2u,\quad Z=k-1,\quad W=Q/k-1,\qquad
 E=Zy,\quad F=Wyv,\quad G=Z-E,\quad T=W-F .
$$
Here $u,v,y$ vary independently on $(0,1)$ and $0<D<\infty$.
The absolute Jacobians are $2D/k$ from $Z,W$ to $D,k$ in the
measure, then $D^2$ from $k$ to $u$, and $ZWy$ in the rectangle.

Write $\mathcal P_x$ for the word primitive operation in $x$
described below, at zero and one for $y,v,u$, and at zero and
infinity for $D$, taking upper value minus lower. Then the result is
$$
 \boxed{\displaystyle
 \pi^3 J_4(P_d)=
 \mathcal P_D\mathcal P_u\mathcal P_v\mathcal P_y
 \left[
 \frac{D^2 Z W y}{3072\, k J}
 \sum_{\alpha,\beta,i,j,e,f,g,h}
 p_{\alpha\beta ijefgh}\ E^e F^f G^g T^h\,
 C_{ij}\, L_{\alpha\beta\mu\nu}
 \right].}
 \tag{5}
$$
The multiplier uses $4\cdot192/2359296=1/3072$. The function
**kernel** returns the four rational coefficients in the bracket,
in order $1,\log((M+EF)/(EF)),\arctan(1/D)$ and their product
for the last two. For example at $(D,u,v,y)=(1,1/2,1/3,2/3)$ they
are respectively
$$
 -\frac{3137098386431}{10078333392758400},\quad
 \frac{2331526297}{172210529494080},\quad
 \frac{2837015083151}{16797222321264000},\quad
 -\frac{6134270239}{28701754915680}.
$$

Use the [finite word rules](../../../../circuit-general/rational-pole-closure/wilson/hyperlogs/README.md#2-rules-for-the-finite-integration)
with the same order as (1). More explicitly, start a word at zero,
shuffle products, and take partial fractions of its rational
multiplier in the current variable. A simple pole $1/(x-a)$ appends
$a$. A polynomial or higher pole has a rational primitive, so integrate
by parts and differentiate the last letter of the word. This reduces
the word length. Retain endpoint constants of the power-log expansions
using a common cutoff within each sum, expanding words through the
pole order before extracting the constant. When an endpoint word has
moving letters, convert it to words in the next variable by deleting
each letter in turn and multiplying the shorter word by the logarithmic
differential of the ratio of successive differences,
$$
 d I(a_0;\,a_1,\ldots,a_n;\,a_{n+1})
 =\sum_{j=1}^n I(a_0;\,a_1,\ldots,\widehat a_j,\ldots,a_n;\,a_{n+1})
     \ d\log\frac{a_{j+1}-a_j}{a_j-a_{j-1}} .
$$
Here the hat indicates omission. This follows by differentiating the
ordered integral and integrating a double pole by parts. Omit the
differential of any identically zero difference, or use fixed endpoint
cutoffs and extract their constants. Partial fractions of these
logarithmic differentials append single letters in the new variable.
The starting constants for this recursion are specified below.
Consequently (5) is a finite expression in (1), with no auxiliary
periods to determine. The procedure keeps the sum at each endpoint,
as required by the original [absolute convergence](../resistance.md).

## Why the letter set closes

Put $r=F/E$, $\lambda=kr$ and $B_*=(Q-k)/(k-1)$, so
$\lambda=B_*v$. The only necessary nonconstant affine factors
in $E$ are
$$
 E,\quad Z-E,\quad
 J/E=(1+r)D^2-E\big((1+W)+2r+(1+Z)r^2\big)
$$
and **one** of
$$
 N=Z+W-(1+r)E,\qquad (M+EF)/E=1+r+rE .
$$
The polynomial part in (4) is obtained by division at infinity
and only needs the first extra factor. The $R$-pole coefficients
come from Taylor expansion at $R=0$ with $A=(R-EF)/M$,
$1-A=(M+EF-R)/M$, $S=(J-NR)/M$. Only $M,J$ occur in
their denominators before taking (4), so these terms use only the
second extra factor. This distinction avoids an unnecessary
quadratic resultant. The logarithm in the $R$ part is
$\log((1+r)/(rZ))-\log y+\log(1+rZy/(1+r))$ on the positive path.

The following table gives a closed list containing all poles and
endpoints in each variable. The two middle columns use the indicated
rational coordinates instead of their normalized unit variables.
All entries on an open integration path are regular.

| Coordinate | Finite letters and endpoints |
|---|---|
| $\lambda$ | $0,\ B_*,\ -k,\ -1,\ -Q,\ -1\pm iD$ |
| $k$ | $0,\ 1,\ Q,\ 1\pm iD$ |
| $D$ | $0,\ i,\ -i$ |

To verify the first row, factor the slopes and pairwise differences
of the roots in $E$ for each of the two lists. For instance
$k((1+W)+2r+(1+Z)r^2)=(1+\lambda)^2+D^2$,
and $J$ at $E=Z$ has factors $Z,W-rZ,1+r(1+Z)$.
The other rows are obtained by factoring differences of the previous
list and the poles of its entries. For example
$(k-1)(B_*+k)=(k-1)^2+D^2$. The
[division check](check.py) verifies all three steps symbolically,
including the leading coefficients. Scaling the finite intervals
to the unit variables adds only factors of their lengths.

Here are the starting constants when differentiating moving words.

* At $v=0$ the nontrivial finite $y$ letters, besides 0 and 1,
  are $1+W/Z$ from $N$ and $1+W/(Z(1+W))$ from $J/E$.
  The root from $1+r+rE$ escapes to infinity.
  The explicit initial logarithm supplies $\log((1+r)/(rZ))$,
  with $rZ=Wv$, whose constant after removing $-\log v$ is
  $-\log W$.
* At $u=0$, namely $k=Q$, all $v$ letters other than zero
  and one go to infinity. In the remaining $y$ words both extra
  finite letters approach one from above. They may be replaced
  by $1+\delta$ for the constant term, where $\delta=W/Z$.
  Indeed the two displacements differ by $\delta W/(1+W)$.
  The integral of the absolute difference of their two kernels
  on $[0,1]$ is at most $W$, by integrating the difference of
  reciprocal positive distances. Extra endpoint logarithms still
  leave zero limit, since each additional singular kernel costs
  at most a power of $1+|\log\delta|$. To make this estimate first
  remove endpoint letters by shuffling on the unit interval. Any
  powers of the fixed endpoint logarithms satisfy the same bound
  by splitting $1-y$ at $\delta$ and integrating their absolute
  powers below that point. With equal displacements, rescaling by
  $1+\delta$ or taking the endpoint expansion gives only the
  letters $0,1$ and $\log\delta$, as detailed below. Since $\delta=u/(k(1-u))$, its logarithm contributes
  $-\log Q$ to the constant term. The factor $-\log W$ from the
  previous step has constant $\log Q-2\log D$ by $W=D^2u/k$.
* At $D=0$ the normalized $u$ letters beyond 0 and 1 are
  $Q/D^2$ and $1\pm i/D$, all escaping to infinity. A word
  containing an escaping letter has zero limiting constant.
  Its differential on the unit path is bounded by the reciprocal
  distance to the path, and after shuffling off endpoint letters
  the other kernels introduce at most logarithmic growth. The
  explicit arctangent has initial value $\pi/2$ and differential
  $-dD/(1+D^2)$, again using the last row of the table.

For clarity, when the fixed letter 1 occurs internally along with
$1+\delta$, the endpoint expansion used above can be performed
by cutting the $y$ path at $1-\sqrt\delta$. On the first part
replace $1+\delta$ by 1. The absolute integrated error per kernel
is at most $\sqrt\delta$. On the second part use $(1-y)/\delta$.
The two nearby letters become $0,-1$ on a reversed path from
$1/\sqrt\delta$ to zero. A letter originally at zero contributes
a kernel of integrated absolute size at most $2\sqrt\delta$ for
$\delta<1/4$ on this part. Endpoint logarithms cost only powers
of $1+|\log\delta|$ as above. The constants at infinity for
$0,-1$ reduce to letters $0,1$ by $x\mapsto x/(1+x)$. This gives
the stated constants also for interleaved letters.

Every new primitive adds at most one to the weight. Moving-word
differentiation preserves the weight budget and endpoint constants
do not increase it. There is one initial letter each from (3) and
(4), followed by four primitives in (5). In the final variable
$D$, put $t=(D-1)/(D+1)$. The path is now $[-1,1]$ with letters
$\pm1,\pm i$. Split at zero and reverse and negate the first part.
The resulting words are on $[0,1]$. Cutoff changes can supply
$\log2$, itself the letter $-1$ on this interval. Similarly $\pi$
is obtained from the two letters $\pm i$ by the arctangent.
Shuffle products and remove any leading zeros and trailing ones
by the unit-interval rule. This proves (1).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
