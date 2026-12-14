# Triangle integrals by conics alone

The [five-length calculation](five_lengths.md) for **20 core sums,
328 placements** admits a genus-zero formula. For fixed positive
exterior data, the result uses algebraic functions times $\pi$ and
at most two successive integrations of rational logarithmic
differentials. In particular ordinary logarithms and dilogarithms
suffice. The reduction applies to the physical numerator, including
[higher poles with nonzero residue](moving.md). The other 13 sums
use the [adjacent-edge formula](adjacent.md).

The main simplification is to integrate the opposite side of the
triangle before changing the outgoing length. Three normalized
integrals involving angles then have elementary answers. Keeping
their coefficients separate allows a different conic for each
summand.

## Rational reduction on the opposite side

Use the [five lengths and effective resistances](five_lengths.md#the-five-lengths).
Write $A=A_0+y$, $h=A+B$, $k=B+C$, $D=kA+BC$, $Q=x+h$.
The three terminal resistances and the four
[tripod functions](tripod.md#four-functions-for-all-moments) are
$$
 (a_1,a_2,a_3)=\frac{1}{Q}(Ax,Bx,Cx+D),\qquad
 L=\sqrt{\frac{Q}{Dx}},\qquad
 \alpha_i=\arctan\frac{Q a_i}{\sqrt{D x Q}} .
$$
Here $x$ is the length of the opposite side. All roots are
positive and angles take values in $(0,\pi/2)$.

Up to the exterior determinant factor, the density after the
three incident integrations has the form
$$
 \frac{R_0}{\sqrt{Dx}}+\sum_{i=1}^3 R_i\frac{\alpha_i}{\sqrt Q}.
$$
The coefficients $R_i$ are rational in $A,x$. For $i>0$ their
only possible finite poles in $x$ are $-h$ and $-b_i$, where
$b_1=b_2=0$ and $b_3=D/C$. Indeed the translated numerator uses
only $Q$ in denominators and the angle coefficient in each moment
uses only powers of the individual $a_i$. This argument also
works with the [sharper degree bounds](poles.md). For $R_0$,
the recurrences also involve the sum of reciprocal resistances
$xD/(Q a_1 a_2 a_3)$ and pair sums. The latter are
$$
 a_1+a_2=h x/Q,\qquad
 a_1+a_3=((A+C)x+D)/Q,\qquad a_2+a_3=(kx+D)/Q.
$$
Thus the possible pole shifts for the algebraic part are
$$
 0,\quad h,\quad D/C,\quad D/(A+C),\quad D/k.
$$
The last two shifts are less than $h$ by $A^2/(A+C)$ and
$B^2/k$, respectively, and $D/C-h=AB/C$. The only collision
inside the positive domain is at $A=B$.

Take partial fractions and form rational $r_i(x,A),c_i(A)$ by
$$
 \frac{R_i}{\sqrt Q}
   =\partial_x(\sqrt Q\,r_i)+\frac{c_i}{\sqrt Q(x+b_i)}.
$$
In fact the operator $r\mapsto Q\partial_x r+r/2$ sends $Q^n$
to $(n+1/2)Q^n$ for every integer $n$. On $(x+b_i)^{1-n}$ with
$n\ge2$ its leading coefficient at order $n$ is $(1-n)(h-b_i)$,
which never vanishes. This proves the rule by descending pole
order, leaving just the indicated simple pole. The $r_i$ need
no new poles.

After integrating by parts the extra term is
$-\sqrt Q\,r_i\partial_x\alpha_i$. For $T=Q a_i$,
$$
 \sqrt Q\,\partial_x\alpha_i
 =\frac{D x Q\,\partial_x T-D(x+Q)T/2}
 {\sqrt{Dx}(D x Q+T^2)}.
$$
The last parenthesis in the denominator factors as
$h x((A+C)x+D)$, $h x(kx+D)$ or $((A+C)x+D)(kx+D)$,
respectively. Thus the algebraic part keeps the same pole list.

At the upper limit the product $\sqrt Q\,r_i\alpha_i$ has no
constant term, since $\alpha_i$ is analytic in $1/x$ and the
powers from $\sqrt Q$ are half-integral. At zero $\alpha_1,\alpha_2$
are odd analytic functions of $\sqrt x$, so the only boundary
contribution is $-\pi\sqrt h\,r_3(0,A)/2$ from the third angle.
For the algebraic part, a monomial $x^n/\sqrt{Dx}$ with integer
$n$ likewise has zero constant term in its integrated difference.
For positive shifts $d$ and integers $n\ge1$ one obtains by
$x=d\tan^2\theta$
$$
 \int_0^\infty \frac{dx}{\sqrt{Dx}(x+d)^n}
   =\frac{\pi}{\sqrt{D d}\,d^{n-1}}
     \binom{2n-2}{n-1}4^{1-n}.
$$
These endpoint operations follow by first using the same lower
and upper cutoffs for every term. The simple angle integrals below
converge separately. All divergent endpoint powers cancel because
the combined density is [absolutely integrable](tripod.md#determinant-degree-and-convergence)
for almost every setting of the remaining lengths. The identities
extend by continuity at regular data.

## Three elementary integrals

For $i=1,2$ define
$$
 K_i=\sqrt h\int_0^\infty\frac{\alpha_i\,dx}{x\sqrt Q}.
$$
With $\rho=A/\sqrt D$ or $B/\sqrt D$, respectively, set
$r=\sqrt{x/Q}$. Then
$$
 K_i=2\int_0^1\frac{\arctan(\rho r)}{r\sqrt{1-r^2}}\,dr
     =\pi\operatorname{arsinh}\rho.
$$
Indeed differentiation in $\rho$ is dominated by $2/\sqrt{1-r^2}$.
Taking $r=\sin\theta$ and $s=\tan\theta$ gives the derivative
$2\int_0^\infty ds/(1+(1+\rho^2)s^2)=\pi/\sqrt{1+\rho^2}$.
The value at zero is zero.

For the third angle use $p=\sqrt{AB/C}$ and
$H=p/(\sqrt Q(x+D/C))$. Then
$$
 \boxed{\displaystyle
 \frac{K_3}{\pi}
 =\frac1\pi\int_0^\infty H\alpha_3\,dx
 =\arctan\sqrt{\frac{AB}{C h}}
 +\arctan\sqrt{\frac{AC}{B(A+C)}}
 -\arctan\sqrt{\frac{A k}{BC}}.}
$$
To prove it put $F=(x+B)/A$ and $W=\partial_A+F\partial_x$.
Both $Q$ and $x+D/C$ are multiplied by $1/A$ under $W$, so
$\partial_A H+\partial_x(F H)=0$. On compact positive intervals
of $A$ the integrand and its $A$ derivative are bounded near zero
and bounded by a constant times $x^{-3/2}$ at infinity. Integration
by parts, using $FH\to0$ at infinity, gives
$$
 \frac{d K_3}{dA}
  =\frac{\pi p BC}{2A D\sqrt h}
    +\int_0^\infty H W\alpha_3\,dx,\qquad
 H W\alpha_3=-\frac{p C}{2A\sqrt{Dx}}
 \left(\frac{k}{kx+D}-\frac{C}{(A+C)x+D}\right).
$$
The first term is the lower boundary $F(0)H(0)\pi/2$. Evaluating
the last two integrals by the positive-shift formula yields
$$
 \frac{d K_3}{dA}
   =\frac{\pi p C}{2A D}
      \left(\frac{B}{\sqrt h}+\frac{C}{\sqrt{A+C}}-\sqrt{k}\right).
$$
These are exactly the derivatives of the three displayed angles
times $\pi$, in order and with signs. Continuing $A$ down to zero
fixes the constant since $0\le H\alpha_3\le p\pi(x+B)^{-3/2}/2$
and all three angles vanish there.

## Fifth length on separate rational curves

The remaining angle terms are $c_1 K_1/\sqrt h$,
$c_2 K_2/\sqrt h$, $c_3 K_3/p$, integrated in $A$ from $A_0$
to infinity. The following substitutions rationalize the
coefficients and all logarithm arguments in each summand.

* The algebraic part uses only $\pi$ times rational coefficients
  multiplying $\sqrt h$, $1/\sqrt{D h}$, $\sqrt C/D$,
  $\sqrt{A+C}/D$, $\sqrt k/D$. The linear roots are immediate,
  and $r=\sqrt{D/h}$ gives $h=B^2/(k-r^2)$.
* For $K_1,K_2$ take $u=\sqrt h$, so $dA/\sqrt h=2\,du$.
  Use $\operatorname{arsinh}(t/\sqrt D)=
  \log(t+\sqrt{D+t^2})-\tfrac12\log D$ for $t=A,B$.
  The two new roots are $u\sqrt{A+C}$ and $u\sqrt k$.
  Only $v^2=u^2+C-B$ remains.
* For $K_3$ take $u=\sqrt A$, so $dA/p=2\sqrt{C/B}\,du$.
  Its three angles require $v^2=u^2+B$, $v^2=u^2+C$ and
  no additional root, respectively. Write
  $2\mathrm i\arctan z=\log(1+\mathrm i z)-\log(1-\mathrm i z)$
  on the continuous principal branches for $z>0$.

In every case $v^2=u^2+d$ is solved by
$r=u+v$, $u=(r-d/r)/2$, $v=(r+d/r)/2$, with $du/dr=v/r>0$.
This also works for $d\le0$ along the indicated positive path.
No joint square-root cover is required. After partial fractions,
polynomial factors and higher poles multiplying a logarithm reduce
by parts to rational integrals and boundary logarithms. A simple
pole multiplying a logarithm of a rational function gives an
iterated logarithm of length two by factoring its argument. For
distinct letters $a,b$, the substitution $t=(r-a)/(b-a)$ reduces
$\log(r-b)\,dr/(r-a)$ to a constant times $dt/t$ plus
$\log(1-t)\,dt/t$, continued along the integration path. Equal
letters give a logarithm squared divided by two.

Split the integration at $A=B$ if interior. Use a **common cutoff
in $A$**, also when $B=A_0$. In particular pull every transformed
primitive back before taking its constant term. The local
coordinates are the positive distance in $A$ at finite endpoints
and $1/\sqrt A$ at infinity. The rational and logarithmic factors
have convergent Laurent expansions with finitely many negative
powers and polynomial dependence on the logarithm of this
coordinate. Integration gives the same type of expansion, by
integrating the finite singular part and the convergent analytic
remainder separately. Absolute integrability on each piece
forces all divergent terms in the sum to cancel. This prescribes
the ordinary endpoint difference even at a collision. It gives
nine-dimensional formulas for the triangle sums and makes no
claim about periods after subsequent integrations.

## Exact checks

Take $B=C=A_0=1$ for a control using a simple angle pole. Then
$$
 \int_1^\infty\!\int_0^\infty
    \frac{\alpha_2\,dx\,dA}{D x\sqrt Q}
 =\int_1^\infty\frac{K_2}{D\sqrt h}\,dA
 =\frac{\pi\log^2 3}{4\sqrt2}.
$$
Indeed at $u=\sqrt h$ put $J=\operatorname{artanh}(1/(\sqrt2u))$.
Equality of positive hyperbolic tangents gives $K_2=\pi J$,
and $J'=-\sqrt2/(2u^2-1)$. The primitive $-\pi J^2/\sqrt2$
then gives the value at $u=\sqrt2,\infty$.

The [replay](genus.py) checks ten transport and angle identities,
sixteen conic and pole identities, 54 instances of the reduction
operator, and this control. The coverage counts in the
[receipt](genus.json) import the [triangle census](five_lengths.json).
See the [alternate third-angle proof and control](../../../../notes/reviews/2026-12-13-cartan-genus.md)
and the [five-length scalar check](five_control.md).

~~~sh
python3 -B genus.py | cmp - genus.json
~~~
