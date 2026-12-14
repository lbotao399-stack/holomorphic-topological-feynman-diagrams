# Eleven integrations with two triangles joined by an edge

Core **64** has three triangles. For its three
[ordered sums](fold.md) one can leave just **three variables**.
The other two triangles share a single connecting length.
Exchanging each for a star gives one rectangular pair of
bounds and one simplex. One side of this simplex admits a
primitive involving two angles, and the combination with the
other side has only quadratic square roots for each successive
transport.

## Two exchanges

Keep the first triangle $0,7,8$ with exterior terminals $1,3,9$.
The exterior triangles on vertices $(1,5,6)$ and $(9,4,2)$
are joined by edge $26$. Exchange them for stars in these
orders with arms $(a,\alpha,s)$ and $(b,\beta,t)$ by the
[expanded-star rule](doubled.md#the-second-triangle).
The lengths between the left centre and $3$, between the two
centres, and between $3$ and the right centre are
$$
        A=\alpha+T_{35},\qquad B=s+t+T_{26},\qquad C=\beta+T_{34}.
$$
These form another triangle with arms $i,1,k$ at the left
centre, $3$ and the right centre. The middle arm is set to
one by homogeneity. Write $M=ik+i+k$. Then
$$
      A=M/k,\qquad B=M,\qquad C=M/i,\qquad
      A+B+C=M^2/(ik).
$$
The transformed domain is
$$
 a,b,i,k>0,\qquad 0<\alpha<A,\quad 0<\beta<C,\quad
                   s,t>0,\quad s+t<B.
$$
The response arms for the first triangle are $a+i,1,b+k$.

The three triangle exchanges give three successive cycle pivots,
each the sum of the respective sides. The last Jacobian is
$M^3/(ik)^2$ with unit radial factor. Thus the density after
pulling out the normalized first triangle and the polynomial
numerator has coefficient
$$
 \frac{(ik)^{11/2}}{M^{12}}\,
 \frac{(a\alpha s)^{11/2}}{D(a,\alpha,s)^{12}}\,
 \frac{(b\beta t)^{11/2}}{D(b,\beta,t)^{12}},
 \qquad D(x,y,z)=xy+xz+yz .
 \tag{1}
$$

## A one-arm integral and its full primitive

The following calculation will also apply to a rectangle
without the simplex coupling. For any positive $a,A$ take the
left triangle with powers $e_a,e_\alpha,e_s$ on the sides
opposite the respective arms, and set $e=e_a+e_\alpha+e_s$.
The [degree and convergence argument](doubled.md#the-second-triangle)
gives $e_i\le6,\ e\ge5$. Expand the three connector factors
as polynomials using $A-\alpha,B-s-t,C-\beta$.
The left coefficient multiplied by $\alpha^j s^\ell$ becomes
$$
       a^{11/2-e_a}\alpha^{11/2-e_\alpha+j}
           s^{11/2-e_s+\ell} D(a,\alpha,s)^{e-12}.
 \tag{2}
$$
Here $j,\ell$ are nonnegative integers. Integrate over $\alpha$
by setting $\alpha=sa v^2/(s+a)$. The differential becomes
$$
  2a^{e_s+j}s^{e_a+j+\ell}(s+a)^{e_\alpha-j-13/2}
             v^{12-2e_\alpha+2j}(1+v^2)^{e-12}\,dv.
$$
The last part is even rational and regular at zero, with poles
only at infinity and possibly $\pm i$. Its primitive consists
of an odd rational function and a constant times $\arctan v$.
Consequently the two types at the upper endpoint, up to rational
coefficients in $a,A,s$, are
$$
  \sqrt{Aas},\qquad
  \sqrt{s+a}\,\theta_A(s),\qquad
  \theta_A(s)=\arctan\sqrt{\frac{A(s+a)}{sa}} .
 \tag{3}
$$
The possible finite poles in $s$ of the first coefficient are
$0,-a,-Aa/(A+a)$, and the second has poles only at $-a$.
For example
$$
        \partial_s\theta_A(s)
   =-\frac{a\sqrt{Aa}}{2\sqrt{s(s+a)}\,[A(s+a)+sa]} .
$$
The total differential, allowing $A,a$ to vary, is rational
times the ratio of the second root in (3) to the first.

For any $U>0$, integration also over $0<s<U$ gives just four
types with rational coefficients in $U,A,a$:
$$
 \boxed{\displaystyle
 \sqrt{AaU},\quad \pi\sqrt a,\quad
 \sqrt{U+a}\,\theta_A(U),\quad
 \sqrt{A+a}\arctan\sqrt{\frac{U(A+a)}{Aa}}.}
 \tag{4}
$$
Indeed the angle coefficient with its root has a primitive
$\sqrt{s+a}$ times a rational function with no finite pole
except possibly $-a$. Expand the nonnegative powers of $s$
in $s+a$ to see this directly. Integrate this term by parts.
Its two endpoints give the middle two types of (4).
The remaining differential is rational times $\sqrt{Aas}$
with poles only at the listed factors and infinity.

There is no logarithmic residue at $s=-a$. To check it use
the local branch of the angle tending to zero. In the $v$
primitive starting from zero the series begins with exponent
$13-2e_\alpha+2j$. Since $v^2=A(s+a)/(sa)$, this order
cancels the prefactor $(s+a)^{e_\alpha-j-13/2}$ exactly,
and all further powers give integral exponents. Thus the
full one-arm answer is analytic at $-a$ on this branch.
The primitive multiplied by the angle in the integration by
parts is meromorphic there. Subtracting its derivative cannot
create a residue. The remaining algebraic differential is
independent of this branch choice. At zero and infinity half
powers exclude a logarithmic residue. The only other simple
fraction contributes the last type of (4) by using $\sqrt s$
as parameter and the shift $Aa/(A+a)$. Rational primitives
give the first type. Endpoint constants are taken in the
same $s$ coordinate. Absolute convergence follows from the
two-arm test of the [box rule](doubled.md#the-second-triangle).

## The simplex

Use (3) on the left. On the right use (4) with the replacements
$(a,A,U)\mapsto (b,C,B-s)$. This integrates $\alpha,\beta,t$.
As functions of $s$, the two left types have squared multipliers
$s,s+a$ up to constants. The four right types have squared
multipliers $B-s,1,B-s+b,1$ in that order. Each product thus
carries a square root of a polynomial of degree at most **two**.

The total differentials of the right angles are rational
multiples of their corresponding roots divided by the first
right root, over algebraic constants. This follows by
$d\arctan\sqrt f=\sqrt f\,d\log f/(2(1+f))$.
The same statement for the left angle was proved in (3).
In differentiating products the unused multiplier cancels
from each ratio. Thus ordering the terms by their number of
angles gives exactly the [conic transport rule](three_stars.md#a-conic-transport-rule)
in $s$. Integrate on $0<s<B$ while varying $a$ at fixed
$b,i,k$. There are at most two angles and the integration
adds one, giving at most three successive meromorphic
differentials on a finite algebraic cover in $a$.

At fixed $a,b,i,k$ the [six-length answer](six_lengths.md)
with its [residue cancellation](periods.md#which-logarithms-survive)
depends only on the first response. It contributes at most two
successive differentials in $a$ by the
[moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants).
Interleaving the two sets and integrating over $a>0$ costs
at most six. The remaining three variables are $b,i,k$.

For the separation, use [monomial interpolation](direct.md#two-separate-ratio-integrations)
and positive changes of variables first. At fixed remaining
coordinates each expanded simplex integral is bounded absolutely
by the corresponding two rectangular integrals with $s,t<B$.
The upper bounds are finite and the lower corner tests apply
to each. When passing to $a$ recombine the terms and use the
[common endpoint rule](ninth.md#paths-convergence-and-checks)
at all singularities. The combined limits exist for almost
all remaining data by Fubini.

## Checks

At $a=b=A=B=C=1$, take $e_a=e_\alpha=e_s=4$ on both sides
and all extra powers zero. With the first factor of (1) removed
the four-variable answer is
$$
 \left(\int_0^1 x^{3/2}\,dx\right)^2
 \int_{s,t>0,\ s+t<1}(st)^{3/2}\,ds\,dt
   =\frac4{25}\frac{\Gamma(5/2)^2}{\Gamma(6)}
   =\frac{3\pi}{4000}.
$$
This control uses unscaled middle arms $1/3$ each.
The [replay](paired_triangles.py) tests the substitutions and
angle primitives, verifies the three pivots and recovers the
response from the original network at 27 positive settings.
See the [receipt](paired_triangles.json).

~~~sh
python3 -B paired_triangles.py | cmp - paired_triangles.json
~~~
