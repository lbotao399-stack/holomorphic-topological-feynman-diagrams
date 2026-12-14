# A ninth integration at fixed terminal response

For all **twenty triangular six-loop sums** one further direction
in the [eight-length rule](fiber.md) can be integrated at fixed
terminal response. This gives **five-dimensional formulas**.
The extra step uses at most two successive integrations of
meromorphic differentials for the five split charts, and at most
three for the remaining charts. These lengths refer to the three
integrations on a response fiber. The six integrations at the
first triangle still use the [conic rule](six_lengths.md)
with the [residue cancellation](periods.md#which-logarithms-survive).

The issue for cores 50, 51 and 58 is that a moving elliptic
integral appears. We keep its curve fixed by trading one of the
four unused lengths for a ratio. This trade has a fractional
linear inverse. It allows movement of both the endpoints and the
poles. We do not require a constant elliptic integral or assume
independence of any integrated functions.

## A square in the discriminant

Use the notation of [the two affine coordinates](fiber.md#two-affine-coordinates).
Write $D$ for the three-by-three matrix defining $\alpha$,
$m$ for the bivalent vertex and $y,z$ for its two lengths. Orient
the edges through $m$ so that the two columns of $E$ are the same
column $u$. Reversal of a column reverses every path coefficient
on that edge. Put
$$
 \alpha=a+g(y+z),\qquad
 \delta_m=b+d y+e z-g y z .
 \tag{1}
$$
Here and below the entries $a,b,d,e,g$ are independent of $y,z$
and multiaffine in the other four lengths.

To see the last coefficient and an additional identity, use two
paths from the other neighbours to $m$ as rows of $V$. Keep
$J=VLE^{\mathsf T}$. Then
$$
 \delta_m=J_1\operatorname{adj}(D)J_2^{\mathsf T}
              -\alpha(VLV^{\mathsf T})_{12},
$$
where $J_i$ denotes row $i$. At fixed $y+z$ the matrix $D$
is fixed. As $z$ increases, both $J_i$ have the same derivative
$\sigma u^{\mathsf T}$ with $\sigma=1$ or $-1$ by unit inflow at
$m$. Also $u^{\mathsf T}\operatorname{adj}(D)u=g$ by varying
one length. Thus the coefficient of $z^2$ at fixed sum is $g$,
proving (1) by multiaffinity.

Let $w$ be the coefficient of the path difference $V_1-V_2$
on $y$, also its coefficient on $z$ with these orientations.
Put
$$
 h=(J_1-J_2)\operatorname{adj}(D)u-w\alpha,\qquad c=a+d+e .
$$
The vector $\operatorname{adj}(D)u$ is independent of $y,z$ by
the rank-one update formula, or by expansion of determinants with
one column replaced by $u$. Hence $h$ is independent of $y,z$.
It is multiaffine in the other lengths because the first term,
up to sign, is the determinant bordered by column $u$ and row
$J_1-J_2$ with zero last diagonal entry. Each length acts by an
update of rank at most one. The [replay](ninth.py) uses the
original edge orientation, with $u$ taken from the $y$ column
and $w$ from the same edge. This may reverse the sign of $h$.

At fixed $\alpha$ substitute $y=(\alpha-a)/g-z$ in $\delta_m$.
Its discriminant in $z$ is
$$
 \Delta(\alpha)=(\alpha-c)^2-4(de+gb)
               =\alpha^2-2c\alpha+h^2 .
 \tag{2}
$$
For the second equality set $\alpha=0$ in this substitution.
Then $D$ has rank two since $g\ne0$, so the rank-one adjugate
gives
$$
 \delta_m=\frac{(J_1\operatorname{adj}(D)u)
                   (J_2\operatorname{adj}(D)u)}{g}.
$$
The two factors are linear in $z$ with identical slope $\sigma g$
and difference $h$. Thus the discriminant at zero is $h^2$.
This evaluation is purely algebraic, outside the physical domain.
The variable $\beta$ differs from $z$ by an affine change at fixed
$\alpha$ with nonzero slope. Consequently this discriminant gives
exactly the square root needed for that step, up to rational factors.

## Keeping the curve fixed

Use the following other four lengths in the order of zero-based
edge indices. Call the first two $r,t$ and fix the last to one
for scale. The third remains an exterior variable throughout.

| Core | $r$ | $t$ | Third | Scale |
|---:|---:|---:|---:|---:|
| 50 | 4 | 5 | 9 | 11 |
| 51 | 3 | 4 | 6 | 7 |
| 56 | 3 | 5 | 7 | 8 |
| 58 | 4 | 6 | 7 | 13 |
| 59 | 3 | 5 | 8 | 10 |
| 61 | 1 | 2 | 4 | 5 |
| 62 | 6 | 7 | 9 | 12 |
| 64 | 3 | 4 | 10 | 13 |

For the five split cases 56, 59, 61, 62 and 64 keep $t$ fixed.
The discriminant is a square in these cases by the [direct edge
calculation](../../../../notes/reviews/2026-12-13-cartan-fiber.md#field-and-control-boxes).
The two response integrations at fixed $r$ therefore need only
rational functions in $\sqrt{\alpha}$, with logarithms removed
by parts. They give algebraic functions of $r$ and algebraic
multiples of logarithms of algebraic functions. Their integral
in $r$ requires at most two successive meromorphic differentials.

In the other three cases, work on each sign of $h\ne0$ separately.
Trade $t$ for $k=c/|h|$, keeping $k$ fixed while integrating $r$.
The inverse follows by solving the linear equation
$c-k\operatorname{sign}(h)h=0$ in $t$. Its coefficients are
affine in $r$, so $t$ is fractional linear in $r$. Include the
absolute Jacobian $1/|\partial_t k|$. The shape derivatives at
the [test points](ninth.json) are nonzero, proving generic
invertibility. These points use the original positive scale for
each core. Homogeneity transfers nonvanishing to the indicated
sections. In fact $c,h$ both have length degree three when the
response is scaled too. Retain both signs wherever admissible,
testing $r,t>0$, the sign and all requirements of the affine
chart. Exclude $k^2=1$ as another proper algebraic exception.

Set $\alpha=|h|v^2$ with $v>0$, including
$d\alpha=2|h|v\,dv$ at fixed $r$. The only curve needed in $v$
is now
$$
             Y^2=P(v),\qquad P(v)=v^4-2kv^2+1 .
$$
This follows from (2) after dividing by $h^2$. The curve is
smooth after completing the two points at infinity and has
genus one. Crucially it is independent of $r$. The physical
intervals and all rational functions in the integrations still
vary with $r$. Use the [fiber primitive](fiber.md#the-two-primitives)
in $\beta$, and remove the single logarithms by parts in $\alpha$
as there. What remains consists of algebraic and logarithmic
endpoint terms and single meromorphic integrals on this fixed
curve. All coefficients, poles and endpoints are algebraic in
$r$.

## Transporting the poles

The following reduction gives the last integration explicitly.
Work on a regular interval of $r$ and choose continuous branches.
Write any differential on the fixed curve as
$$
             R(v)\,dv+T(v)\,\frac{dv}{Y(v)}
$$
by rationalizing the denominator. Here $R,T$ are rational in
$v$ with algebraic coefficients. The first part integrates to
rational functions and logarithms. For the second subtract
derivatives of $Y(v)f(v)$, subtracting $Pf'+P'f/2$ from $T$.

* At a root $p$ of $P$, $f=(v-p)^{-n}$ removes order $n\ge1$
  with coefficient $(1/2-n)P'(p)$.
* At a finite nonroot use the same $f$ to remove order $n+1$
  with coefficient $-n P(p)$.
* For $f=v^n$, $n\ge0$, the leading term is $(n+2)v^{n+3}$.

It remains to integrate the three fixed forms
$\omega_j=v^j\,dv/Y(v)$ for $j=0,1,2$, and at each remaining
simple pole $p=p(r)$ the normalized form
$$
             \nu_p=\frac{Y(p)}{v-p}\frac{dv}{Y(v)}.
$$
All multipliers, including $1/Y(p)$ in the last case, are
algebraic. At fixed $v$ one has exactly
$$
 \boxed{\displaystyle
 \partial_p\nu_p
  =d_v\!\left(\frac{-Y(v)}{(v-p)Y(p)}\right)
        +\frac{\omega_2-p^2\omega_0}{Y(p)} .}
 \tag{3}
$$
Indeed multiplying the difference of the left side and the exact
differential by $Y(v)Y(p)/dv$ gives
$$
 \frac{P(p)-P(v)}{(v-p)^2}
     +\frac{P'(p)+P'(v)}{2(v-p)}=v^2-p^2 .
$$
Thus even a moving simple pole needs no new family of elliptic
curves.

For endpoints $l(r),u(r)$ on the chosen path initialize each
integral at a regular interior value of $r$. The derivatives
of the integrals of the three $\omega_j$ are the upper minus
lower endpoint differentials. For $\nu_p$ use the same endpoint
rule and add $dp$ times the integrated right side of (3), using
the exact primitive at the two ends. This system is triangular.
Integrals of $\omega_j$ require one meromorphic integration in
$r$. The moving-pole integral requires at most two. Finally
multiply by the algebraic coefficients and integrate in $r$.
This gives at most three successive differentials. Initial values
are at most single meromorphic integrals on the fixed curve.
Equivalently prepend each differential to the previously computed
words, starting with the constant initial values.

## Paths, convergence and checks

Split the $r$ path at algebraic branch values, zeros of denominators,
changes in signs, endpoint collisions and changes in order of
the finitely many distinct algebraic functions used. For a
polynomial with repeated factors first take its square-free part.
Locally continue each required algebraic branch. A common finite
cover on which all these functions are meromorphic exists by
successively adjoining the finitely many algebraic functions.
No genus bound for this last cover is needed.

At a singular or coincident endpoint of an individual term use
a common cutoff in $v$ along the real integration interval, with
a reciprocal parameter at infinity. A singularity introduced by
partial fractions inside an interval can first be made an endpoint
by splitting there. For fixed $r$ take constant terms only after
all primitives have been expressed in the common coordinate.
The expansions are in powers or fractional powers of distance
and logarithms. The transported equations remain valid for these
constant terms. Indeed on a compact regular subinterval of $r$
the local series converge uniformly in a sufficiently small
punctured sector after removing their finite singular parts.
Differentiate at fixed cutoff distance and then take the constant
term. This includes the motion of the cutoff endpoint as well as
the pole motion in (3). The endpoint expressions are algebraic
after taking the constant term, since they come from meromorphic
forms and algebraic primitives. In the case of $\omega_j$ there
is only the endpoint differential. For $\nu_p$ the additional
integrals are exactly the two already initialized forms in (3).
This gives the same bound even at a persistent coincidence.

Use the [common subtraction prescription](adjacent.md#the-alphabet-and-the-genus-bound)
at endpoints in $r$ on the algebraic cover. Absolute convergence
of the original polynomial sum, the positive changes of variables
and Fubini give cancellation of all divergent terms in the
combined primitives almost everywhere in the remaining data.
As in the eight-length formula, one can apply interpolation in
the six lengths meeting the first triangle after removing their
common denominator. The response stays fixed throughout the
three integrations, so this denominator in normalized form stays
fixed. The remaining five exterior variables are the three
entries of the response, the third length in the table, and
either $t$ or $k$.

The [replay](ninth.py) computes (1) and the signed square identity
in (2) simultaneously in $y,z,r,t$ for each response control by
multiaffine interpolation. On the three nonsplit cases it verifies
the inverse trade, the derivative and the recovered length.
It also checks (3) symbolically and tests all three reduction
multipliers. The [receipt](ninth.json) lists the rational functions
and the witnesses in the table order.

~~~sh
python3 -B ninth.py | cmp - ninth.json
~~~

## A positive nine-variable control

Use core 50 at the [same test response and scale](fiber.md#an-eight-variable-scalar-control)
with edges 9 and 11 fixed to 10 and 12. Keep $k=-443/37$, $h>0$.
Put $\epsilon=1/100$, $\alpha_*=547600/5469$ and use the box
$$
 5\le r\le5+\epsilon,\qquad
 \alpha=\alpha_* u^2,\quad \beta=-148r w,\qquad
 1\le u,w\le1+\epsilon .
$$
Integrate the same density $x_1\partial_x\partial_b U^{-5/2}$
as in the eight-variable control, with $b$ here denoting the
outgoing length at the second triangle vertex. The other six
integrations are the full positive lengths at the first triangle.
Include the change-of-variables Jacobians, per unit response
volume and unit $k$. Write $F$ for the [five-length control](five_control.md)
at exterior determinant one and the three ordered response arms.
The exact value on this domain is
$$
 \boxed{\displaystyle F\sqrt{\alpha_*}
   \,\frac{202353}{1771787248000000}
   \log\frac{542573}{542082}.}
$$

Indeed $t=6r/5$, $1/|\partial_t k|=1369r/81200$,
$g=20(1573r-2455)/5469$, $\beta=-2r(6r+11z)$.
At fixed $r$ the absolute affine Jacobian from $y,z$ to
$\alpha,\beta$ is $22rg$.
The [replay](ninth.py) proves strict positivity of
$y,z,\delta_i$ by multiplying each by $g$ and expanding in
$u-1,w-1,r-5$. Subtract from the constant each absolute
nonconstant coefficient times $\epsilon$ to the corresponding
total degree. The five positive lower bounds are in the receipt.

After the six triangle integrations the length factor is
$\alpha^{-1/2}|\beta|^{-2}$ as in the eight-variable control.
At fixed $r$ the $\alpha,\beta$ integrals therefore give
$2\epsilon^2\sqrt{\alpha_*}/(148r(1+\epsilon))$.
After including the two Jacobians the remaining factor is
$$
 \frac{2\epsilon^2\sqrt{\alpha_*}\,1369\cdot5469}
 {148(1+\epsilon)\,81200\cdot22\cdot20}
 \int_5^{5+\epsilon}\frac{dr}{r(1573r-2455)} .
$$
The primitive is $\log((1573r-2455)/r)/2455$, giving the
stated value. This tests the full dimension and the shape
Jacobian on a positive subdomain. The kernel was chosen to
exercise the existing triangle control independently of possible
relations among the meromorphic integrals.
