# Twelve integrations on the bridged core

The two [core 61 sums](bridge61.md) admit formulas with only the
two terminal ratios $G,H$ remaining. Integrate the pendant arm
before the two remaining star splits. This produces five quadratic
equations for moving poles. By using each current pole separately
as coordinate, one can work throughout with double covers of the
sphere, of genus at most ten. We give a bound of fifteen successive
differentials in the last split, with complete periods of those
curves in their coefficients.

## The pendant arm first

Use the [parallel network](bridge61.md#one-box-on-the-parallel-network)
at $K=1$. Thus $T=H(G+1)+G$,
$$
 D_1=(v+w)z+vw,\quad
 D_2=(G+1-v-w)(H-z)+(G-v)(1-w),\quad
 P=z/D_1,\quad U=(H-z)/D_2 .
$$
Use the same six inner lengths and the two rectangle lengths.
Now integrate $a>0$ followed by $0<z<H$, $0<w<1$, $0<v<G$.

For the first triangle take the unit apex after rescaling the
response by $T$. The shifted lower arms in the
[inner list](paired_thirteen.md#inner-list) are $G,H+aT$.
Keeping all factors depending on $a,z,w,v$, its classes are
constant or $a+c$ for
$$
 c\in\mathcal C=
 \left\{\frac H T,\frac{H+1}T,\frac{H-1}T,
             \frac{H+G}T,\frac1{G+1}\right\}.
$$
These include all finite pole locations $-c$. The last member
comes from the pole of the shifted variable at $-G/(1+G)$.
The functions have depth at most three. Coefficients algebraic
in $G,H$ alone are allowed throughout.

For the second triangle use the [rectangle primitive](paired_triangles.md#a-one-arm-integral-and-its-full-primitive).
Restoring the factor $a$ inside square roots, the classes in the
[bridge table](bridge61.md#one-box-on-the-parallel-network) and
the allowed finite poles are as follows. Define
$$
   Q=(H-z)D_1+zD_2,\qquad Z=PU/(P+U)=z(H-z)/Q.
$$

| Class including both star determinants | Function | Finite poles in $a$ |
|---|---|---|
| $az(H-z)$ | 1 | $0,-P,-U,-Z$ |
| $aD_1D_2$ | $\pi$ | $0$ |
| $D_1(H-z+aD_2)$ | first angle | $0,-U$ |
| $D_2(z+aD_1)$ | second angle | $0,-P$ |

Indeed the first angle comes from a power primitive at $U+a$.
Its coefficient has no division by $P+a$. At zero the same
primitive gives the second row. The second angle comes from the
simple fraction at $-Pa/(P+a)$, with $U$ only in polynomial
coefficients. Differentiating either angle passes to the first
row. Differentiating an inner function introduces only inner
poles. Thus the restrictions on the last three rows persist
through the recursive reductions. Each pair of an inner and
a rectangle class has degree at most two in $a$.

## A second conic

Apply [conic transport](paired_twelve.md#tracking-a-conic-integral)
in $a$. We claim that every class obtained is of degree at most
two **in each of $z,w$ separately**. At an inner pole, at zero
or at infinity this follows by evaluating the table, including
leading coefficients at infinity. At $-P,-U,-Z$ only the first
row needs an ordinary simple fraction. The other applicable
rows have branch points there. For the first row the classes
without and with a factor $a+c$ are respectively
$$
\begin{array}{c|cc}
 a & 1 & a+c\\\hline
 -P & (H-z)D_1 &(H-z)(z-cD_1)\\
 -U & zD_2    &z(H-z-cD_2)\\
 -Z & Q       &z(H-z)-cQ .
\end{array}
$$
Constant signs are immaterial here. At a branch endpoint or an
artificial split apply the [recursive endpoint calculation](paired_thirteen.md#evaluation-of-the-conics-and-the-last-moving-parameter),
so only lower classes with ordinary evaluations are required
for the extra constants. This proves the claim.

The finite $z$ poles are among the zeros of
$$
 \begin{gathered}
 z,\ H-z,\ D_1,\ D_2,\ z-cD_1,\ H-z-cD_2,\\
 Q,\quad (H-z)D_1-zD_2,\quad z(H-z)-cQ
                 \qquad(c\in\mathcal C).
 \end{gathered}                                                    \tag{1}
$$
The list follows from the original rectangle factors and leading
coefficients and differences of $0,-P,-U,-Z,-c$. For example
$P-Z=P^2/(P+U)$ and $U-Z=U^2/(P+U)$.
It includes the roots of the classes and accounts for endpoint
motion. Split at any changes of the $a$ pole ordering using
these same factors.

Every polynomial in (1) is affine in $w$ or independent of $w$.
For $c=1/(G+1)$ the last entry is linear in $z$. For $c=H/T$
it splits as
$$
                Tz(H-z)-HQ=-(Gz-Hv)(z-Hw).
$$
There remain seventeen linear entries and five quadratic entries
in $z$. This count lists possible equations, including poles that
may have zero coefficient. Write $\Delta_j(w)$ for the five
quadratic discriminants. They have degree at most two in $w$.

## Moving from one pole field to another

Apply conic transport in $z$, treating $w,v$ as parameters. The
resulting functions have depth at most $3+1+1+1=6$, including both
new integrations. We spell out the needed coefficient fields.

Let $L$ be the field of rational functions in $w$ over algebraic
functions of $v$ at the fixed terminal ratios, with all five
$\sqrt{\Delta_j(w)}$ adjoined. Every resulting class $B$ is
a polynomial of degree at most two in each of $z,w$, evaluated
at one site $z=p$ of (1), or its leading coefficient at infinity.
Thus $B$ belongs to the base rational field or a single quadratic
extension. A typical term is $R F/\sqrt B$ with $R\in L$.
The derivatives of $F$ have the relative-class rule over $L$.

To verify this, rational pole reduction over $L$ suffices
before simple-pole normalization. At a quadratic class in $z$
the velocity can be found without choosing its branch points.
Impose $\partial P+V\partial_z P\equiv0$ modulo the class
polynomial $P$, and impose the pole velocity. These are linear
conditions over $L$. At the infinite normalized pole take $V$
affine. Exact terms at endpoints and the remaining normalized
poles therefore need just one new root $\sqrt{B}$ each, with the
corresponding root ratio on differentiation. Partial fraction
coefficients involving several sites are elements of $L$.
The integrations are linear in the functions. No product of
different normalized $z$ integrals arises.

Here is a way to integrate in $w$ without passing to the full
simultaneous cover. For the current term, use $w$ as coordinate
if $p$ is rational in $w$ or the site is infinity. Otherwise
use $p$ itself. Its equation is
$$
                f(p)+w g(p)=0,\qquad \deg f,\deg g\le2.
$$
Thus $w=-f(p)/g(p)$ and the corresponding discriminant is a
square in this coordinate, since it is $(f'(p)+w g'(p))^2$.
Remove common factors first, treating constant roots separately.
On each branch split at critical values. The field $L$ can
now be spanned over rational functions of the chosen coordinate
by products of the other discriminant roots, by adjoining them
one at a time. Independence of these products is unnecessary.

Expand the rational multiplier in these products. Each summand
is a rational differential times $F/\sqrt{B D}$, with $D$ a
product of selected discriminants. In coordinate $w$ a rational
site is fractional linear, so $B$ has degree at most four after
clearing a squared denominator. The five discriminants add
at most ten. In coordinate $p$ the substitution for $w$ gives
degree at most six for $B$ after clearing $g(p)^2$. At most
four other discriminants remain, each of degree at most four
after that same clearing. Thus degree **22** suffices in
either case. The square-free representative gives a double
cover of genus at most ten, including the possible branch
point at infinity.

This procedure can be repeated on all lower terms. In the
[complete-period reduction](diagonal5.md#reduction-of-the-parameter-dependence)
each exact primitive has form $\sqrt{B D}$ times a rational
function of the current coordinate. Multiplication by a
derivative of $F$ with factor $\sqrt B/\sqrt{B'}$ therefore
leaves an element of $L$ divided by $\sqrt{B'}$, since
$\sqrt D\in L$. The same cancellation works when differentiating
the integral in $v$ at fixed moving coordinate. A basis form
or normalized simple pole has reciprocal radical and gives
the same conclusion. All period coefficients are independent
of the current coordinate. Pull the rational factors back to
$L$, then select the coordinate anew for $B'$. This proves
closure even if the next site uses a different quadratic
extension.

Use [the complete period construction](diagonal5.md#complete-periods-for-a-single-letter)
on each individual curve, sending one branch point to infinity
for the odd-degree normalization. Powers and logarithms in
the original local coordinate give the endpoint prescription
of that rule. Take all cutoff velocities before extracting the
constants. Split at collisions and critical values, retaining
every branch of the physical domain. At the last integration
take one-sided limits of the combined primitive. The convergence
argument of [the bridge calculation](bridge61.md#transport-of-the-normalized-integrals)
applies before changing the order by absolute integrability.
Thus $2(6+1)+1=15$ successive differentials in $v$ suffice,
including the last measure. The remaining positive variables
are $G,H$. The genus bound concerns individual curves in this
algorithm. The common algebraic field of all coefficients need
not have this genus.

## Positive test on the full chart

Use the [unmarked derivative test](paired_twelve.md#a-positive-twelve-length-control)
on the first triangle, with lower arms $G/T,H/T+a$ and apex $1/T$.
Its integral is
$$
      \frac{\pi T^{7/2}}{15(G+1)^{3/2}(1+(G+1)a)^2}.
$$
On the second triangle use side powers four and no outgoing
powers. The rectangle gives $4a^{3/2}(PU)^{5/2}/25$. Include
the chart factor $(D_1D_2)^{9/2}/T^{15/2}$ and the extra test
weight $1/(aD_1^2D_2^2)$. Together this leaves
$$
     \frac{4\pi\,[z(H-z)]^{5/2}\sqrt a}
      {375 T^4(G+1)^{3/2}(1+(G+1)a)^2}
          \,da\,dz\,dw\,dv .
$$
The $a$ factor integrates to $\pi/(2(G+1)^{3/2})$ and the
$z$ factor to $5\pi H^6/1024$. Integrate $w$ from zero to one
and $v$ from zero to $G$. The result is
$$
              \frac{\pi^3 H^6 G}{38400 T^4(1+G)^3}.
$$
Including the further positive test weight $T^4/(1+H)^8$
gives the two beta factors $1/7$ and $1/2$ and the complete
value $\pi^3/537600$. This is a test of the normalized formula,
not a physical coefficient.

The [replay](bridge_twelve.py) checks the symbolic class and pole
lists and evaluates the character degree bounds at
$(G,H,v)=(2,5,2/7)$. The [receipt](bridge_twelve.json) includes
the three beta integrations and the final value.

~~~sh
python3 -B bridge_twelve.py | cmp - bridge_twelve.json
~~~
