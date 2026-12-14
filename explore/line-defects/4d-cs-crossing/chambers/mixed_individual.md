# Individual mixed fourth-order Wilson diagrams at finite angle

Keep the spectral difference $\xi$, cosine $c$, positive sine
$\sigma$, and arbitrary holomorphic endpoint derivatives of the
[mixed sums](mixed_angle.md). The result here evaluates **each**
of the eighteen ordered scalars. It finishes the finite transverse
angle calculation for all [57 fourth-order chambers](../fourth/census.md)
together with the [paths](path_angle.md), [rings](ring_jets.md) and
[direct exchanges](../../../circuit-general/rational-pole-closure/wilson/hyperlogs/README.md).

We give a finite expression for the scalar multiplied by
$\pi^3\xi^{4+J}$, before color, coupling and connection corrections.
The following data suffice independently of all six derivative
counts and for each fixed $0<|c|<1$.

1. Ordinary rational iterated integrals through length five.
2. At a fixed initial parameter, iterated integrals through length
   six on covers by at most seven square roots, listed below.
3. One real variable $1<L<\infty$, with iterated integrals through
   length **nineteen**. Their coefficients use algebraic functions
   and matrices of ordinary **single** Abelian integrals on curves
   of genus at most **four**. The matrices and inverses needed
   have size at most eight.

The bound in the third item counts integration in $L$, treating
the indicated period functions as coefficients. The first two
items provide constants. We allow arithmetic over the algebraic
closure of $\mathbb Q(c)$ and the specified constants. No claim
that these functions are ordinary multiple polylogarithms is
needed. At $c=0$ use the stronger
[perpendicular result](path_jets.md#4-the-eighteen-interleavings).

## 1. Four extreme orders

By the three-position formula (4) of the mixed sums, it suffices
to give each of the four entries with the direct slot first or
last on each line. Indeed the missing positions in the four
outside rows and columns follow by subtraction,
and the central entry follows from the middle row sum. Another
relative order of the leaves on B follows by reversing that line,
replacing $c$ by $-c$ and negating the scalar. This follows by
negating both B gaps in the original quadratic forms, or directly
from [the full exponential](path_taylor.md#2-taylor-recurrence-for-the-mixed-chambers).
The derivative counts stay on their original labels.

Take both leaf orders forward. Simultaneously reversing both
lines and exchanging the two leaves on both sides preserves
the scalar if their jet labels are exchanged as well. Thus
take the direct slot first on A. Use the
[two-angle coordinates](double_angle.md#2-two-ratios-determining-the-angles)
$$
 \tau=L^2-1,\quad d=u+w,\quad \Delta=U+V,\qquad
 D=(1-uw)\tau-(U-u)(V-w).
$$
Here $L>1$, all $U,V,u,w$ are positive, $uw<1$,
$u<U<uL^2,\ w<V<wL^2$ and $D>0$.
Use $b=u,\ \epsilon=1$ when the direct slot is first on B,
and $b=w,\ \epsilon=-1$ when it is last. Set $q=\epsilon b$
and $z=L^2$ in this calculation. The six current fractions,
including both ends of the direct edge, are
$$
 (h_i)=\left(\frac D\tau\frac V\Delta,\frac D\tau\frac U\Delta,
              \frac D\tau\frac w d,\frac D\tau\frac u d,
                      1-\frac D\tau,1-\frac D\tau\right).
$$

Introduce a mass depending on two independent correlations,
$$
 I(U,b)=\int_{\substack{t,X>0\\p>Ut,\ y>bX}}
 e^{-zt^2-X^2-p^2-y^2+2\lambda tX+2\mu py}\,dt\,dX\,dp\,dy,
 \qquad
 \mathcal K=\left.\frac L2(c-\sigma^2\partial_\lambda)I
                       \right|_{\lambda=c,\ \mu=\epsilon c}.
                                                               \tag{1}
$$
The scalar is
$$
 \boxed{\displaystyle
  \frac{(-1)^{J_A}(3+J)!\,\sigma}{4\pi^3\xi^{4+J}}
    \int\frac{4 D^2(\tau-D)}{\tau^4 d^2\Delta^2}
                 \prod_i h_i^{j_i}\ \mathcal K\,
                    dV\,du\,dw\,dU\,dL .
 }                                                             \tag{2}
$$
Indeed choose the normalized axes of
[the one-plane calculation](mixed_angle.md#1-the-gaussian-and-the-actual-order-sums).
The first coordinates are $Lt,X$. Choose the two remaining
axes to point into the sectors with the direct exchange first.
The mixed coupling has entries $-1/L,-1$.
The angle from the second axis on A is $\arctan(L/U)$
and on B it is $\arctan(1/u)$ or $\arctan(1/w)$ from
the relevant signed axis. In the last case reverse the second
axis on B, changing the second correlation alone. These are
exactly the ranges of (1). The insertion becomes
$c/2-\sigma^2 t X$, and the change of first coordinate costs
$L$. The two plane determinants and resistance volume give
the same density as in (2) of the two-angle calculation.
For instance at zero cosine
$$
 \mathcal K=-\frac{\pi}{16L}
     \left(1-\frac U{\sqrt{z+U^2}}\right)
     \left(1-\frac b{\sqrt{1+b^2}}\right),
$$
in agreement with both extreme orders of the signed
perpendicular formula.

## 2. Differentiating the first boundary

In the next formulas $A$ varies from $U$ to infinity.
Use the positive roots and principal angles
$$
 \begin{aligned}
 E&=z-\lambda^2+(1-\mu^2)A^2,\\
 \Xi&=(z+A^2)(1+b^2)-(\lambda+\mu A b)^2,\\
 B_0&=\tfrac12\arctan(1/b),\\
 B_1&=\frac{\arccos(-\mu A/\sqrt{z+A^2})}
                   {2\sqrt{z+(1-\mu^2)A^2}},\\
 B_2&=\frac{\arccos(-(\lambda+\mu A b)/
                   \sqrt{(z+A^2)(1+b^2)})}{2\sqrt{\Xi}}.
 \end{aligned}
$$
The exact first boundary primitive is
$$
 \boxed{\displaystyle
 I(U,b)=\int_U^\infty
       \frac{B_0+\lambda B_1+(\mu A-\lambda b)B_2}{2E}\,dA .
 }                                                             \tag{3}
$$
To prove this, differentiate $I(A,b)$ at its moving boundary
$p=At$ and put $y=bX+Y$. Minus the derivative is the first
$t$ moment on the positive octant of precision
$$
 \begin{pmatrix}
 z+A^2&-\lambda-\mu A b&-\mu A\\
 -\lambda-\mu A b&1+b^2&b\\
 -\mu A&b&1
 \end{pmatrix}.
$$
The determinant is $E$, the first row of its adjugate is
$(1,\lambda,\mu A-\lambda b)$, and the three faces in
order have masses $B_0,B_1,B_2$. Integration by parts gives
the claimed derivative. The limiting mass at infinity is
zero by Gaussian domination. The partial derivative in (1)
is taken at fixed $\mu$ **before** setting the correlations.

For uniform bounds keep $|\lambda|,|\mu|\le r<1$.
Then $E\ge (1-r^2)(z+A^2)$ and
$\Xi\ge(1-r^2)(z+A^2)(1+b^2)$ by Cauchy–Schwarz.
The numerator terms in (3) and their $\lambda$ derivatives
are separately bounded by constants depending only on $r$.
After multiplying by $L$ the integral of $1/(z+A^2)$ is
bounded uniformly as well. Thus the separate pieces have
the integrable [bare majorant](path_taylor.md#2-taylor-recurrence-for-the-mixed-chambers),
including every derivative word. This also justifies the
differentiation and the separations of (3).

## 3. Three rational integrations

The first two integrations use $V$ and the variable opposite
$b$ among $u,w$. Keep $U,b,L$ fixed, so none of (1)
enters these steps. Exactly the first two integrations of
[the two-angle proof](double_angle.md#3-first-integration-and-the-two-domains)
give rational functions and ordinary iterated integrals of
length at most two. Here we may keep **all** the following
letter differences, with no restriction at the switch.
For clarity the $U$ lists including endpoints are

| $q$ | $U$ range | letters besides $\pm\mathrm iL$ and $q\pm\mathrm i\sqrt{\tau(1+q^2)}$ |
|---|---|---|
| $b$ | $b<U<bz$ | $0,q,zq,-1/q$ |
| $-b$ | $0<U<z/b$ split at $1/b$ | $0,q,zq,-1/q,-z/q$ |

One way to reconstruct them is to take the $V$ endpoints
$w$ and either $wz$ or
$w+(1-uw)\tau/(U-u)$, switching at $wU=1$.
The latter gives the linear divisor in the remaining variable
$$
          N=(U-u)(U+w)+(1-uw)\tau .
$$
If $q=b$, integrate the $V=w$ term over the **whole** $w$
interval $(0,1/b)$ using zeros of $d,U+w$. On the two upper
terms keep $(0,1/U)$ and $(1/U,1/b)$ separately, using the
zeros of $d$ and respectively $U+wz$ or $N$. This avoids a
spurious difference between $-U$ and $1/U$. If $q=-b$, use $u$ on
$(U/z,U)$ or $(U/z,1/b)$ according to the split.
The possible zeros are from $d,U-u,N$, with $N$ only on the
upper $U$ range. In both descriptions include factors
independent of the integration variable. Pairwise differences
give the table. In particular substituting $d=0$ in $N$
gives $(U-q)^2+\tau(1+q^2)$.

Here and below use the [ordinary moving-word rules](path_jets.md#1-two-projective-families).
A rational primitive with ordered logarithmic factors raises
the length by at most one. Polynomial and higher poles are
removed by integration by parts. One can either take local
interior base points or use endpoint expansions with a common
cutoff. When expressing these first two integrations as words
in $U$, an interior base point for $U$ can be taken at each
interval midpoint. The constants from the previous two
integrations then have rational positions in $b,z$, obtained
by that substitution in the first two primitives. When
changing to the conic below, use the same $U$ midpoint
also as a **path split only if needed**. To avoid adjoining
its conic root, one can instead take these ordinary words
at a limiting endpoint of their $U$ interval. We detail this
choice below.

### The term with $B_1$

This term of (3) has **no dependence on $b$**.
Exchange the graph lines by $(x,y)\leftrightarrow(t,s)$
in the resistance notation, exchanging their current labels.
The angles $\arctan(L/U)$ and $\arctan(1/u)$ exchange,
with $L$ fixed. Thus the old $U$ becomes $Lu$ on the
new graph. Since the term does not depend on which B boundary
was selected, take $b=u$ on the new graph. Integrate its
first three variables by the $q=b$ row of the table,
without any remaining $U$ factor from (3).
The letters now involve only $\sqrt{1+b^2}$ over
the field of the final variable specified below.

For (3) itself substitute $A=L t$. Its $B_1$ term has
lower endpoint $t=b$. At the physical parameters its only
root in $t$ is $\sqrt{1+\sigma^2t^2}$, since
$$
 \frac{d}{dt}\arccos\frac{-\mu t}{\sqrt{1+t^2}}
           =\frac{\mu}{(1+t^2)\sqrt{1+(1-\mu^2)t^2}}.
$$
The angle starts at $\arccos(-\mu)$ at infinity. This
contribution gives at most two letters on the $b$ path,
in addition to the three just obtained. Only
$\sqrt{1+b^2},\sqrt{1+\sigma^2 b^2}$ are required.

### The terms with $B_0,B_2$

After the derivative and physical substitution the rational
denominator $E$ adds the letters
$\pm\mathrm i\sqrt{z-c^2}/\sigma$. The $B_0$ term is
ordinary, with just a further angle on the $b$ line.

For the $B_2$ term keep $Y^2=\Xi$ as a conic in $A$
at fixed $b,L$. If $\phi=2Y B_2$, its two derivatives are
$$
 \partial_A\phi=\frac{\mu b z-\lambda A}{(z+A^2)Y},
                 \qquad \partial_\lambda\phi=\frac1Y.
$$
The initial angle at $A=\infty$ has cosine
$-\mu b/\sqrt{1+b^2}$, with the same differential in $b$
as in the previous display. In particular only $Y$ is needed
for both integrations in $A,U$, with $A=U$ at the common
endpoint. The point
$$
            A_*=\mathrm i L,\qquad
            Y_*=\mathrm i(\lambda+\mathrm i L\mu b)
$$
is on the conic and $Y_*\ne0$ at the given nonzero cosine.
Use the parameter $(Y-Y_*)/(A-A_*)$. Its inverse is rational,
by dividing the substituted quadratic by $A-A_*$. The first
two integrations, considered as words in $U$, also become
ordinary on this line. Use the image of the positive real
branch throughout. Pole preimages require the two sheets at
the indicated positions, infinity, and the zeros of $\Xi$.
The angle and the $A$ integration cost at most two letters.
Integrate also in $U$ on this same line using ordered products
and partial fractions. The result now has length at most five.

For precision about the endpoints of the ordinary words
under this substitution, use the following elementary
procedure. At a limiting $U$ endpoint all earlier positions
in the second integration, including its two endpoints, are
rational functions of $U,b,z$. Its alphabet by construction
uses only the linear factors in the remaining variable after
integrating $V$. Expand by differences at the endpoint
with parameter $\delta$ equal to its positive distance.
For separated positions use their limiting values. For
clusters take the first scale $\delta^k$ at which any
two positions within a cluster separate. Translate by the
common lower-order expansion and divide by $\delta^k$.
Repeat on the smaller clusters. Limiting letters are leading
coefficients of rational differences, hence rational in
$b,z$. To see that this determines the constant term, split
between consecutive scales $\delta^j,\delta^k$ at
$\delta^{(j+k)/2}$. Replacing a shrinking displacement by
zero on the larger piece or discarding an escaping kernel
on the smaller one costs at most a constant times
$\delta^{(k-j)/2}$ times a polynomial in $|\log\delta|$,
by integrating the difference of the simple-pole kernels.
Endpoint poles are first regularized by extracting their
logarithms. Translation and rescaling can themselves add
only logarithms of the indicated scales and leading factors.
The same argument works in reciprocal coordinates.
The finite Taylor-logarithm expansion needed with rational
prefactors then follows by differentiation of the words.
Thus changing the $U$ path introduces no square root at
an extra base point. In particular the ordinary constants
of the first two integrations can be kept as words with
rational positions, before pulling their $U$ differentials
back to the conic.

## 4. Seven radicals on the penultimate path

Let the coefficient field at this step initially contain
$$
 \mathbb Q(\mathrm i,c,\sigma,L,\sqrt{\tau},\sqrt{z-c^2}).
$$
The $b$ positions of ordinary words may be algebraic over
this field. All differentials when varying the $U$ words
in $b$ are rational on the cover specified by the following
radicals. Use $f_0$ to $f_5$ on the first row and all seven
on the second.

| index | polynomial under the square root |
|---|---|
| $0$ | $1+b^2$ |
| $1$ | $1+zb^2$ |
| $2$ | $z-c^2+\sigma^2 b^2$ |
| $3$ | $z-c^2+\sigma^2 z b^2$ |
| $4$ | $z-c^2+z b^2$ |
| $5$ | $1+\sigma^2 b^2$ |
| $6$ if $q=-b$ | $z(1+b^2)(z+b^2)-c^2\tau^2 b^2$ |

In fact $\Xi$ has leading coefficient $f_5$ and discriminant
$-4 f_0 f_3$. Its values needed in the conic substitution are
$$
 \begin{aligned}
 \Xi(0)&=f_4, &\Xi(-1/q)&=f_0 f_1/b^2,\\
 \Xi(q)&= f_0 f_2, &\Xi(zq)&=f_1 f_3,\\
 \Xi(-z/q)&=f_6/b^2 .
 \end{aligned}
$$
At $A=\pm\mathrm i L$ the value is $-c^2(1+Aq)^2$.
At $E=0$ it is $c^2(A-q)^2$.
At either zero of $(A-q)^2+\tau(1+q^2)$ it is
$\sigma^2(1+Aq)^2$. This accounts for the other positions.


The inverse conic parameter uses the derivative of $\Xi$
at $A_*$ for the tangent there. Its only poles are over
$A=\infty$. Constant terms from endpoint regularization may
therefore use the same field, including logarithms of its
nonzero leading factors. For instance at an ordinary endpoint
the derivative of the conic parameter is rational in both
coordinates, and at a pole one uses its reciprocal. Variations
of a logarithm of a leading factor use its logarithmic
differential. This proves the table without needing to
assume that a spurious difference cancels at $-z/q$.

More explicitly, start at any generic positive $b_*$ and
vary the ordinary words of Section 3 in $b$. Each variation
lowers the ordinary length by one and introduces a rational
differential on the displayed cover. This also holds for
the initial angle of $\phi$ by its differential in Section 3.
The constants at $b_*$ are still ordinary words with positions
algebraic over the field of $L$. Their later variation in $L$
lowers length by one as well. This two-stage rule preserves the
total length, including any ordinary word remaining at $b_*$.
Representing the actual $b$ integration simply adds the
outermost differential. Split its range at $b_*$ and take
the two ordered paths from that point, reversing when needed.
Thus the integral before $L$ has length at most **six**,
including any ordinary factors at $b_*$.

All positions on the $b$ line that have to be marked can
be obtained by the following finite rule. Take the zeros and
poles of the coefficients, positions, pairwise differences
and endpoint leading factors of Section 3 on the cover,
also the zeros of the seven polynomials, $0,b_*$ and infinity.
One can clear a radical by multiplying all its signed conjugates,
omitting identically zero functions. Keep all points above
the resulting positions. Include the corresponding specialized
positions in the ordinary initial words. This rule is independent
of the powers of the rational poles. Higher poles in a partial
fraction expansion only differentiate existing rational factors
and form powers of differences. For endpoint expansions only
the leading differences, orders of vanishing and their
higher Taylor coefficients occur, with denominators from
the same leading factors. One may enlarge the marked list
throughout by retaining intermediate uncanceled denominator
factors. Work at generic $L$ first. In case factors agree
identically use distinct positions and square-free products.
The branch choices and endpoint continuation are addressed
in Section 6.

## 5. From varying curves to a final single variable

We give details here because treating all the words on a
varying curve as ordinary logarithmic words would not justify
the last integration.

### Differential basis

Put $x=b^2$. Each radical in Section 4 is the root of a
polynomial in $x$. Expand every rational differential in
the radical field as a sum of rational functions of $b$
times $db/Y$, where $Y^2=f(b)$ is the product for some
subset of the seven indices. Remove repeated factors, putting
them in the rational function. We can keep $f$ even,
since the original polynomials have nonzero constant terms.
For nonconstant $f$ let $\deg f=2d$. Then $d\le8$.
The coefficient field permits a finite algebraic extension
in $L$ containing all marked positions and the required
values there of the radicals.

The following differentials suffice modulo exact
differentials in $b$:
$$
 \omega_j=b^j\,db/Y\quad(0\le j\le 2d-2),\qquad
 \eta_p=\frac{Y(p)\,db}{(b-p)Y(b)}\quad(f(p)\ne0).
                                                               \tag{4}
$$
For the trivial radical use ordinary simple-pole letters.
Indeed subtracting a multiple of $d_b(Y/(b-p)^n)$ removes
a pole of order $n+1$ of the rational function multiplying
$db/Y$ at a nonbranch point, with leading factor $-n f(p)$.
At a simple branch point it instead removes order $n$ with
factor $(1/2-n)f'(p)$. The polynomial part uses
$d_b(Y b^n)$ with leading factor $(d+n)$ times the leading
coefficient of $f$ at degree $2d+n-1$.
These reductions introduce no extra finite pole. A total
derivative in an ordered word takes an endpoint value or
multiplies its primitive against an adjacent slot, shortening
the word. The product of two radical factors is a rational
multiple of a radical from the same list. Repeating this
proves the reduction for every word including higher poles.
At infinity use the reciprocal coordinate, with the
unramified expansion since $\deg f$ is even.

### Matrices of single periods

For every nontrivial $f$ use the column $\omega$ of the
first $2d-1$ forms in (4). With differentiation at fixed $b$
there is an algebraic matrix $M(L)$ and a column of rational
functions $R$ on the cover such that
$$
                  \partial_L\omega=M\omega+d_b R.              \tag{5}
$$
One explicit row calculation for $P=b^j$ takes $g$ of
degree $<2d$ determined by
$$
             g f'\equiv P\,\partial_L f\pmod f .
$$
Subtracting $d_b(g/Y)$ from $\partial_L(P\,db/Y)$ leaves
the polynomial
$(-P\,\partial_L f+g f')/(2f)-g'$ times $db/Y$.
It has degree at most $2d-2$, so this gives (5).
The variation of $\eta_p$ is exact plus a combination of
the $\omega_j$. Indeed at its two simple poles the residues
are the constants $1,-1$. Thus removing the differentiated
double poles leaves no simple pole there. At a branch point
the reduction just given removes all poles of the rational
coefficient. There is no other finite pole. This argument
also works if that position branches on another square root.
Ordinary simple-pole differentials have exact variation.

Choose a period matrix $\Pi$ whose columns are the integrals
of $\omega$ on the closed curves going between two branch
points and returning on the opposite sheet. Use the $2d-1$
arcs of a tree joining the $2d$ finite branch points, with
the arcs disjoint except at endpoints. The matrix is
invertible. Indeed a combination $P\,db/Y$ with all these
periods zero has a primitive vanishing at all branch points,
starting at the first one. To see this, integrate along
the tree. Each arc gives zero, and each small loop around
one branch point acts on the primitive by negation.
The loops based using the tree generate continuation around
all finite branch points. Thus the primitive is single-valued
on the double cover and odd between the sheets. It is
holomorphic at the finite branch points and meromorphic at
infinity, since the differential is meromorphic there and
the primitive has no monodromy on either sheet about infinity.
Division by $Y$ gives an entire rational function in $b$,
hence a polynomial. But the differential of $Y$ times any
nonzero polynomial, differentiating the entire product,
has numerator degree at least $2d-1$ over $Y$. This proves
the assertion.

Transport the cycles locally, avoiding the branch points
by small deformations when differentiating. Then
$\Pi'=M\Pi$ by (5), so the column $\Pi^{-1}\omega$ has
**exact** variation. The required matrices can be made
smaller. Choose cycles of either parity under $b\mapsto-b$
by adding and subtracting their images. The rows with a
given parity of $j$ vanish on cycles of the opposite
differential parity. By invertibility one can select
$d$ and $d-1$ independent columns for these two blocks.
If $f(b)=F(x)$, the corresponding integrals reduce under
$x=b^2$ to ordinary integrals of polynomials divided by
one of
$$
                        \sqrt{x F(x)},\qquad\sqrt{F(x)}.
$$
Indeed $b^{2k} db/Y=x^k dx/(2\sqrt{xF(x)})$ and the
odd-power numerator gives $x^k dx/(2\sqrt{F(x)})$.
The branch count of a double cover with square-free
polynomial degree at most nine gives genus at most four.
Thus matrices and inverses of size at most eight suffice.
This constructs the period functions directly by single
integrals, without requiring the solution of an unspecified
higher order differential equation.

### Length bound

Express each $b$ word in the normalized differentials.
Retain multiplicative coefficients outside the words.
Give each slot of $\Pi^{-1}\omega$ and each ordinary rational
simple pole cost two, and each $\eta_p$ cost three.
An ordinary letter in an initial word at $b_*$ costs one.
When varying the normalized word in $L$, exact variations
remove a slot and at most change its neighbor from cost
two to three, after reducing that neighbor by (4).
Further exact reductions decrease the number of slots again.
The nonexact part of $\partial_L\eta_p$ replaces a slot of
cost three by one of cost two. Endpoint terms also decrease
cost. Thus the derivative of the word is a sum of words of
strictly smaller cost times differentials in $L$. Their
coefficients require only algebraic functions and the period
matrices and inverses constructed above. Factors already
outside a word need no differentiation when one integrates
the word recursively. At regularized endpoints take
constant terms with the same local parameter before and
after differentiation. Equivalently, keep the cutoff fixed
during differentiation and compute the finite endpoint
expansions of the shorter words. Their nonconstant expansion
coefficients use only shorter endpoint values, by successive
integration of the outermost differential.

Starting from a generic $L_*>1$ over the constant field,
these recursions give words of length at most $3\cdot6=18$
in $L$ before the last integration. Values at $L_*$ are
precisely the initial curve and rational integrals specified
at the beginning. The outer integration in (2) adds one.
This proves the stated bound.


## 6. Continuation and endpoint limits

Use the *combined* iterated integrals with a common cutoff at
the ends of the $L$ path. Their limiting values are ordinary
convergent sums in this convention. We spell out the
analyticity needed when the separate terms have singularities.

First keep $L,b$ in a compact positive subinterval of
$L>1,\ b>0$. Put
$$
 U=u(1+\tau h),\qquad V=w(1+\tau k),\qquad
           m=uw=\frac{M}{1+\tau h k}.
$$
For fixed $b=u$ or $b=w$ the remaining domain is exactly
$0<h,k,M<1$. Now
$$
 D=\tau(1-M),\qquad
 dV\,du\,dw\,dU=\frac{\tau^2 m}{b(1+\tau h k)}
                          \,dh\,dk\,dM\,db
$$
in absolute volume. All factors in (2) before $\mathcal K$
are products and quotients of positive terms, including
the sums $d,\Delta$. In a small complex neighborhood of the
parameters their absolute values are bounded by constants
times the same positive expressions at a nearby real point,
uniformly in the cube. This follows by the displayed formulas,
since varying $\tau$ or $b$ slightly changes each summand
of a positive denominator by a uniformly small relative amount.
For variation in $L$ alone the argument is uniform in $b>0$.

All the separate angular pieces have the same local bounds
as in Section 2. For (3) take $A=U+t$ with $t\ge0$.
Every change in $z+A^2,1+b^2$ is then uniformly small
relative to the positive values, and the two arguments of
$\arccos$ remain in a fixed complex neighborhood of a
compact subinterval of $(-1,1)$. The angles and derivatives
remain bounded there. Thus by the bare integrability after
(4) of the mixed recurrence and Fubini, one can use a nearby
real point giving an integrable majorant. This proves
analyticity of the combined inner integrals in $b,L$, also
after integration over $b$ for the remaining $L$ dependence.
The levels of integration inside $U$ use the real intervals
of Section 3. For the artificial switch there, combine the
two endpoint primitives before taking any necessary finite
parts. The original densities are bounded at fixed positive
$U,b,L$ on either side of that switch. In particular $\Xi$
never vanishes on a real $A$ path.

Consequently the $b$ path can be deformed locally around
apparent singularities from the algebraic reductions,
taking a common detour in the domain of analyticity.
Use continuous branches starting at positive $b$.
In the $L$ variable remove the finite exceptional locations
where branch points or marked points meet, a leading
coefficient vanishes, or a base point is exceptional.
The list is algebraic over the constant field by construction.
Identical coincidences for a given $c$ are handled before
continuation by using the reduced polynomials and distinct
positions. The variation formulas then hold along a path
avoiding these exceptional locations from $L_*$ to the two
ends, with cycles and words continued along the path.
Although individual words may have monodromy, common
sufficiently small detours leave the original real integral
unchanged by the analyticity just proved.

One can also see directly why inversion of the period
matrices is harmless. With $f=a\prod_r(b-r)$, where the
product runs over its distinct roots, (5) implies
$$
       \frac{d}{dL}\log\det\Pi
                   =-\frac{2d-1}{2}\frac{a'}a .                \tag{6}
$$
Indeed for variation of a single root $r$, take
$\ell=f/((b-r)f'(r))$. The polynomial map in (5) with
$g=-P(r)\ell$ is
$$
       P\longmapsto
       \frac{P(b)-P(r)}{2(b-r)}+
       \frac{P(r)}2\left(\ell'+\frac{1-\ell}{b-r}\right).
$$
Its first part lowers degree, and the coefficient of $P(r)$
in the second part vanishes at $r$. Both have trace zero.
Variation of $a$ gives just the scalar matrix in (6).
This proves the formula, also for the product of the two
parity determinants after a constant change of cycles.

The last integration may be defined directly by taking
$1+\delta<L<1/\delta$ and the common limit as $\delta$
decreases to zero in the finite expression. This limit
exists by the bare majorant. No individually divergent
word is assigned a value independently. Equivalently the
period entries themselves have local expansions in
fractional powers and logarithms. To see this, express a
transported cycle in arcs between roots at each end.
The roots here are explicit square roots of the roots of
linear and quadratic polynomials in $b^2$ with coefficients
rational in $L$. Near an endpoint they therefore have
convergent Laurent expansions in a common fractional power
of the endpoint parameter. Split the arc at the successive
scales of the root differences, allowing the reciprocal
chart at infinity. On each bounded rescaled part with
separated roots, the analytic factors have ordinary
convergent expansions after removing the explicit leading
power. A simple root at an end is handled by a local square
root parameter. On the annuli between consecutive scales,
center at the smaller cluster. Expand each factor from
that cluster in the ratio of its displacement to the
integration coordinate, and each more distant factor in
the inverse ratio. Use a fixed large and a fixed small
multiple of the bounding scales so that both ratios are
bounded strictly below one. The convergent Laurent series
integrate to powers and at most one logarithm. To any
specified order the same expansion follows by splitting
at an intermediate geometric mean, keeping the factors at
the nearer scale unexpanded and expanding the distant
ones to that order, then reversing the roles on the
other part. This gives power-logarithm expansions of
the period entries. By (6) the inverse of the full
matrix uses only minors divided by a constant and an
algebraic factor. The iterated integrations thus allow
the same common constant-term convention.

Finally the three-position sums used in Section 1 fit
the same bounds. Their last path coordinate in
[the separate calculation](mixed_angle.md#5-finite-curve-reduction-for-the-three-position-sums)
is $\sqrt{(L-1)/(L+1)}$. Its extra coefficient functions
are algebraic in $L$. The initial quartic there is obtained
from the fixed pair $\sqrt{1+b^2},\sqrt{1+\sigma^2 b^2}$
by $b=2t/(1-t^2)$. Its length bounds of five and eleven
fit those above. This completes the finite evaluation in
each ordering.

[Exact checks](mixed_individual.py) · [Recorded output](mixed_individual.json)
