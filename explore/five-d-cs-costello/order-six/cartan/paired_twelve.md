# Twelve lengths on the six-loop core with three triangles

The three [paired-triangle sums](paired_triangles.md) on core 64
reduce to **two remaining variables**. Keep the middle response
arms $i,1,k$ and integrate in both pendant arms $a,b$. The
calculation uses two triangular differential systems. Each
individual multiplier in each system needs at most one affine
square root in $a$. Pairing the systems thus uses only conics
for that integration.

## Tracking a conic integral

Use the [conic rule](three_stars.md#a-conic-transport-rule) with
both $a,b$ allowed to vary. A state of class $P$ means a term
$F/\sqrt P$ times a rational coefficient, with
$dF$ a sum of rational one-forms times $\sqrt P F'/\sqrt{P'}$
for lower states $F'$. In tracking degree in $a$, coefficients
may be algebraic in $b,i,k$. All classes are taken modulo squares.
For a product multiply classes, by the product rule.

Recall why the square classes after a conic integration in $s$
come just from endpoint and residue evaluations. For a pole at $p$
off the branch points the normalized integral has numerator
$\sqrt{P(p)}$ over $(s-p)\sqrt{P(s)}$. Its multiplier outside the
integral is of class $P(p)$. Its differential is given by
endpoint terms and the integral of the transported derivative
of $F$. The first has the numerator root divided by the endpoint
root. In the second, the denominator root cancels the root of
$dF$, so the next evaluation uses only the lower class. The
infinite pole uses the leading coefficient. Exact terms have
primitive $\sqrt P$ times a rational function and obey the same
rule by parts. This proves closure for total derivatives in the
two remaining arms by induction down the list of functions.
Include finite endpoint values of functions as lower states
with their endpoint classes.

## Exterior classes

Use $M=ik+i+k$, $A=M/k$, $B=M$, $C=M/i$ from the
[three exchanges](paired_triangles.md#two-exchanges). In the
simplex calculation put $U=B-s$. For the two left types of (3)
and four right types of (4) keep the squared multipliers
$$
       (Aas,s+a),\qquad (CbU,b,U+b,C+b).
$$
For all eight products the finite pole list in $s$ is contained in
$$
       0,\ -a,\ -Aa/(A+a),\ B,\ B+b,\ B+Cb/(C+b).
$$
Indeed these are the original poles, the zeros of the multipliers,
and the extra divisors $1+f=0$ from the three angles
$\arctan\sqrt f$. All are rational in $a$.
In particular at any pole independent of $a$ the left evaluation
is at most affine in $a$ and the right one is constant.
At $s=-a$ the first left factor is $-Aa^2$, while each right
factor is at most affine. At $s=-Aa/(A+a)$ the left factors are
$$
                  -A^2a^2/(A+a),\qquad a^2/(A+a).
$$
Each right factor is affine divided by $A+a$. Thus after removing
squares the product is again at most affine. The leading
coefficients have the same bound.

At the endpoint $0$ only the first left class vanishes, and its
left function is constant. At $B$ the same holds for the first
right class. All other angles on the singular side are constants
plus odd series in the local square root. Hence an exact term
at a branch endpoint has no constant there, and an ordinary
endpoint gives only the listed endpoint classes. For a normalized
pole at an endpoint use its transported expansion in the physical
cutoff, including its logarithmic coefficient. The velocity
difference vanishes at a moving pole and at a moving branch point.
Thus the endpoint terms obey the same class rule. The two angles
and this integration require at most three successive differentials.

## The inner triangle in the same coordinate

In the [unmarked six-length calculation](ten5.md#inner-integrals-depend-on-the-second-arm-by-the-same-rule)
order the shifted arms so that the first lower limit is $x=b+k$
and the **last** is $a+i$. The apex arm is one. Denote the last
shifted length by $y$. Expand outgoing powers of $y-a-i$ before
integration, retaining $a$ only in polynomial coefficients and
the final lower limit. After [residue cancellation](periods.md#which-logarithms-survive)
the classes before this final integral are among
$$
                 1,\ y,\ y+1,\ y-1,\ x+y,\ x+1,\ xy
$$
up to constant phases and squares. For example, the paired
logarithms use the two [squared pole lists](six_lengths.md#integrating-the-algebraic-terms)
and the endpoint classes $x+y,x+1$. The exceptional integral uses
class $y$ and differentiates into $x+y,y+1$. Allowing $x$ to vary
works by [the two-arm derivative](elliptic0.md#the-bound-on-the-last-integrated-ratio).
In particular the hyperbolic tangent of the first boundary
function has square $x^2/((x+y)(x+1))$, giving the transition
from $x+y$ to $x+1$.

The poles in $y$ are independent of $a$ after the polynomial
expansion. Every residue class and class from infinity is
therefore independent of $a$. All lower-limit classes are affine
or constant in $a$. At a collision use the physical distance
$y-(a+i)$ in the endpoint expansion and separate the two sides.
The exceptional function uses at most two successive differentials
before integrating $y$. Thus the bound of three also holds for
the entire inner system.

## Pairing and convergence

Every paired state has degree at most two up to squares in $a$.
The integration over $a>0$ is now the conic rule once more, with
$b$ moving. Including the $b$ integration requires at most
$3+3+1+1=8$ successive meromorphic differentials on a finite
algebraic cover of the $b$ line, with shorter integrals at regular
initial values. The variables left are $i,k>0$.

Use the [simplex separation and convergence argument](paired_triangles.md#the-simplex).
Apply all formulas to the expanded terms with common cutoffs and
recombine before assigning limits. Split at branch collisions,
poles and changes of endpoint order, merging identically coincident
divisors first. At each step the local series in the physical
coordinate have fractional powers and logarithms. The constant
terms are determined recursively by the transported differentials
and regular initial data. Nonconstant divergent parts cancel in
the sum by the original absolute convergence almost everywhere in
the remaining data.

## A positive twelve-length control

Use the two exterior triangles with side powers $(6,3,3)$ and
$(4,4,4)$ in the respective arm orders of the paired calculation.
Use no powers on the three connectors. For the normalized first
triangle use the [positive derivative test](triangle5.md#two-definite-controls)
with **no** extra square root. Its integral at lower shifted arms
$b+k,a+i$ is
$$
         \frac{\pi}{15(b+1+k)^{3/2}
              ((b+1+k)(a+1+i)-1)^2},
$$
since the two last beta factors are
$\mathrm B(1/2,3/2)=\pi/2$ and $3\mathrm B(2,2)=1/2$.

The remaining exterior differential before the first-triangle
answer is
$$
 \frac{(ik)^{11/2}}{M^{12}}
 a^{-1/2}b^{3/2}(\alpha s)^{5/2}(\beta t)^{3/2}
 \,d\alpha\,d\beta\,ds\,dt\,da\,db .
$$
The rectangle and simplex give
$4A^{7/2}C^{5/2}/35$ and $\pi B^6/512$ respectively.
Put $p=1+k$, $q=1+i$. Integrating $a$ gives the factor
$\pi/(2\sqrt{b+p}(q(b+p)-1)^{3/2})$ in place of
$a^{-1/2}((b+p)(a+q)-1)^{-2}$. The whole result is
$$
 \frac{\pi^3 i^3 k^2}{134400}
 \int_0^\infty \frac{b^{3/2}\,db}{(b+p)^2(q(b+p)-1)^{3/2}}
 =
 \frac{\pi^3 i^3 k^2\sqrt p}{134400}
 \left(\frac{1+3M}{\sqrt{1+M}}-3M\operatorname{arsinh}(1/\sqrt M)\right).
$$
Indeed put $u=1/(b+p)$ and $v=\sqrt{1-pu}$. The remaining
integral becomes $2\sqrt p\int_0^1v^4(M+v^2)^{-3/2}\,dv$.
For $i=k=1$ this test gives
$\sqrt2\pi^3(5-9\log(3)/2)/134400$. The control checks a
separate numerator in the normalized coordinates. The physical
sums still require integration over $i,k$.

The [program](paired_twelve.py) verifies the angle transitions,
all eight square-class rows, lower limits and the definite
calculation. See the [receipt](paired_twelve.json).

~~~sh
python3 -B paired_twelve.py | cmp - paired_twelve.json
~~~
