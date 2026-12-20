# Returning the separated intervals to the physical sources

**[P]** Here is an all-rank existence statement in symmetric
coordinates. Work with $k,h>0$ at generic sources. Count pairs
of monic colour polynomials $Q_0,Q_1$ for which **all**
the [octahedron iterates](octahedron.md) are Laurent polynomials
with the extreme coefficients prescribed by the recurrence.
Use the original Bethe equations in their polynomial form
(divisibility at steps $0,1$). In addition require the
original roots nonzero. Count distinct polynomial pairs.
Then the generating function is exactly

$$
 \boxed{\displaystyle
 \prod_{j\ge0}(1+X^{j+1}Y^j)^{k+(j+1)h}
 (1+X^jY^{j+1})^{|k-jh|}
 \prod_{\ell\ge1}(1-(XY)^\ell)^{-2h\ell}.}
 \tag{1}
$$

This count allows collisions. We will prove it for the
solutions with no roots escaping or entering from a boundary
of the holonomy torus at the reciprocal degeneration.
Below we check that the recurrence itself excludes those
boundaries. For the regular Bethe trace one must still check
off-diagonal and off-pole conditions. These hold in particular
[through three mobile pairs](intersection.md).

## The boundary and rank conditions from the recurrence

Use the Puiseux parameter $q=p\exp(\epsilon)$.
For an original nonzero root valuation $\lambda$, take all
roots of valuation $\lambda$ in each row. Let $N_m$ count
them with multiplicities. Substitute $z=\epsilon^\lambda Z$
in the recurrence and divide each polynomial by its minimum
coefficient power of $\epsilon$. The surviving Laurent
polynomial has $N_m$ roots in $Z\ne0$ by the Newton polygon
rule. The same rule follows by factoring into linear factors,
retaining only those of order $\lambda$.

If $\lambda\ne0$, the two terms on the right of the
recurrence have different minimum valuations for $k+mh\ne0$.
If $k+mh=0$ the shifts agree in reduction and the coefficient
$1-t_m$ is nonzero. Thus $N_{m+1}+N_{m-1}=2N_m$ for every
$m$. Nonnegativity in both directions makes $N_m$ constant.
For $\lambda=0$ the difference of consecutive slopes is
$|k+mh|$ as for the total degree. We must rule out a constant
positive number of mobile pairs at a nonzero valuation.

Refine the nonzero leading coefficients into alternating
$p$-orbits as in [the recurrence](octahedron.md).
At a nonzero valuation the limiting multiplicities in an
orbit satisfy the homogeneous wave equation, since even
at $k+mh=0$ the coefficient has no root. Use the coordinates
$u,v$ and separation $e_{u,v}=f_v+g_u$ of
[the displacement calculation](mobile.md). The two terms
in (2) there now have relative coefficient

$$
 \epsilon^{\lambda(k+h(u-v))}\,T_{u,v}(x).
$$

Choose large fixed $u$ with $g_u=g_{u+1}=0$ so this is
small throughout the finite $v$ support and its neighbours,
using the appropriate sign of $u$. Sum (5) of that calculation
over $v$, here using the **unscaled** logarithmic displacement
$x$. The left side telescopes. At each link, division by the
unshifted product gives a logarithm whose negative powers
start no earlier than order $1+\lambda(k+h(u-v))$.
Indeed the shifted divided by the unshifted product equals
one up to positive order, and at order one its singular
part is $(f_{v+1}-f_v)/x$, from the shifts $\pm\epsilon$.
All factors without a root at the site contribute regular
terms. The same computation can be done as a residue in
$x$ after expanding in Puiseux powers.

The order $1+\lambda(k+h(u-v))$ is strictly monotone in
$v$. At the extreme link attaining the smallest order,
exactly one of $f_v,f_{v+1}$ is positive, giving a nonzero
residue times $-T_{u,v}(0)$. This contradicts telescoping
unless $f$ is zero. Use sufficiently large $v$ of the other
sign for $g$. Thus there are no nonzero valuations.

At valuation zero an orbit has either no source or one source
in the multiplicity recurrence. Two distinct sources would
require equal exponent ratios $(s,s-1)$ in the two independent
topological fugacities after eliminating the centre, and then
the same site. With no source the classification of
[mobile intervals](mobile.md) applies unchanged. With a
source at time $s$, the two total slopes on either side
are $-1,0$ or $0,1$ by nonnegativity. Subtract the unit
odd interval solution supported on the side of nonzero
slope, with vertex at the source. What remains satisfies
the homogeneous equation and has constant row total.
Its two finitely supported families are nonnegative by
reading them arbitrarily far into the other half of the
lattice, where the subtracted interval is absent.

In this orbit no two $V$ values can coincide and no two
$U$ values can coincide in (3) of [the bound](mobile.md).
Either coincidence would fix $B$ up to a power of $p$
and a root of unity, incompatible with the odd source by
independence of the two fugacities. In the half without
the odd interval take $u$ far enough to see the entire
finite $f$ support with an empty site on each side.
Use the unscaled residue just computed. Now the order
one residue equation is

$$
 \sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}
 \frac{U_u}{U_u-V_v}(f_{v+1}-f_v)=0 .
$$

Here the sum is over the finite strip containing the support
and its boundary links, with zero terms extended outside.
It holds for infinitely many $U_u$. All poles are singletons,
hence $f=0$. The analogous argument gives $g=0$.
Only the unit odd interval remains. The source is then on the
side giving the appropriate orientation if the original
orbit is occupied. In rows zero and one each occupied odd
interval is thin. Its relevant original roots necessarily
avoid exact matter poles. A neighbour on a pole or zero
would force a zero of
the other type at another neighbour by divisibility. Continuing on a finite
path reaches an endpoint, where this is impossible.
Its prefix proof therefore applies. These arguments establish
the same upper bound for all polynomial pairs in the
statement, including uniqueness as in (9)–(10) of the bound.

## Splitting the centres independently

For existence fix the intended odd and mobile occupations.
Use $\delta^2=\epsilon$. For each mobile orbit choose two
finite sequences of independent constants $\alpha_i,\beta_i$,
extended by zero, covering its occupied sites and endpoints.
Locally change the coefficient $T_{u,v}(x)$ in the recurrence
by the factor

$$
 \exp\big(\delta(\alpha_u-\beta_v)\big).
 \tag{2}
$$

This is an auxiliary deformation of the equations. On the
initial rows the first classical factor at site $2j$ changes
by $\exp(\delta(\alpha_j-\beta_{j-1}))$ and the second
at $2j+1$ by $\exp(\delta(\beta_j-\alpha_j))$. Therefore
the logarithmic changes divided by $\delta$ sum to

$$
 \beta_w-\beta_v\quad\text{on an interval }v+1,\ldots,w
 \text{ of }f,\qquad
 \alpha_w-\alpha_u\quad\text{on }u+1,\ldots,w
 \text{ of }g .
$$

The endpoint pairs are disjoint within each family, since a
value of $V$ or $U$ has at most two preimages. Thus the
changes for different intervals are independent. Denote the
change on a given interval by $b$.

The [stack equations](mobile_lift.md) become

$$
 h\ell z_i+b+2\sigma
 \sum_{\substack{j\ne i\\\mathrm{identical\ copies}}}
 (z_i-z_j)^{-1}=0 .
 \tag{3}
$$

Here the force from any two **different** intervals vanishes
at this order. For site sets $I,J$ of the two strings it
has coefficient

$$
 \sum_{\substack{i\in I\\\mathrm{sites}}}(-1)^i
     (\mathbf1_{i+1\in J}-\mathbf1_{i-1\in J}).
$$

In the same direction different intervals on an orbit are
strictly nested by the common midpoint. Sum on the smaller
one. In opposite directions the two boundary contributions
at each end of $J$ have opposite signs and $I$ contains
both sites or neither, by parity. In either case the
coefficient is zero.

For generic auxiliary parameters the shifted Hermite root
sets of different intervals are disjoint. All proper prefix
equations have the same limits as in the separated calculation.
Their derivatives and (3) give a nonsingular triangular
system. Thus the deformed equations have a unique simple
lift near these strings. Leading order root permutations
only permute identical copies. At each subsequent order
the linearized system has constant invertible diagonal blocks
in these parameters. Coefficients are rational functions of
the auxiliary parameters, with possible finite poles only
from differences of the shifted leading centres. We now
remove those poles **in symmetric coordinates**.

## Local recurrence for the deformed equations

Only the initial two rows use global colour polynomials.
At later times use analytic germs at each site obtained
by the local version of (2) of [the bound](mobile.md),
with change (2) above. All such germs are regular at every
nearby point, including shifted copies of the initial zeros.
To see that the [stepped-surface proof](octahedron.md)
still works, recall its grid $p^i q^j$ based at any point of
the orbit. Write $s$ for the site after those shifts,
so both positive moves increase $s$ by one. Add to the
logarithm of the multiplier at row $m$ the term

$$
 \delta j\big(C_{(s+m)/2}+D_{(s-m)/2}\big),\qquad
 C_{u+1}-C_u=\alpha_u,\quad D_{v+1}-D_v=-\beta_v .
$$

The centred second differences in time and in the $p$
direction coincide. The second difference in the $q$
direction minus that in the $p$ direction is precisely
$\delta(\alpha_u-\beta_v)$ at the exchange. This gives
the same unit-coefficient Laurent formula on the shifted
grid. The exchange at each initial zero still vanishes in
its numerator and the original zeros are simple and
off-pole for generic auxiliary parameters. The local
regularity proof therefore applies.

Equivalently one may work on a small disc about each
limiting site for any finite number of steps, shrinking
the discs to accommodate the translations. On a circle
avoiding the limiting zeros all quotients in the recursion
are analytic in the deformation parameter. Regularity
inside and the Cauchy integral give analytic germs in the
disc through $\delta=0$. The limiting multiplicities stay
$f_v+g_u$ there. Thus the two projected log equations
(5) and (7) of [the bound](mobile.md) are valid to every
order. At zero auxiliary parameters the initial polynomial
divisibilities and all further local divisions specialize
once the poles in the coefficients have been removed.

## Removal of the auxiliary denominators

The leading scaled monic factors are translated Hermite
polynomials. Their coefficients are polynomial in the
auxiliary variables. Use the logarithms at infinity of
the local scaled factors, so regular coefficients of the
monic factors through any order are equivalent to regular
log coefficients through that order. Suppose a finite
irreducible divisor of the auxiliary parameters supports
a pole. Choose the first positive $\delta$ order $r$ with
such a pole in the scaled logs of the two initial rows
on any mobile orbit, and its maximal pole order $d$.
Let $D$ be a local defining equation for the divisor.
Take the coefficient of $D^{-d}$ at its generic point.

The scaled displacement has an additional factor $\delta$,
so all unscaled monic coefficients through order $r$ are regular.
The odd intervals are regular through that order by the
invertible prefix equations with external unscaled factors.
For every fixed number of steps the analytic unit factors
in the local recursion are also regular through order $r$.
For example compute the local factors by contour moments
on the above circles, where the limiting denominator
is independent of the auxiliary variables. In each subsequent
row (5) propagates regularity below scaled order $r$, and
at order $r$ propagates the pole coefficient by the homogeneous
wave equation. There is no larger pole order there.
Thus this leading polar part is a sum of two finite families
of rational functions of $z$, vanishing at infinity.

For precision, in the region of large positive $u$ write
$A_v(z)$ for the polar part just extracted on the $f$
lines, and $b_v=A'_{v+1}-A'_v$. Use the sum of (5) over
$v$ at order $r+1$. Only the linear variation of the shift
can contribute a pole, giving

$$
 \sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}
 c_{u,v}b_v=0,\qquad c_{u,v}=U_u/(U_u-V_v).
$$

Consequently $b_w=-b_v$ for a matched pair and $b_v=0$
for a singleton. At order $r+2$ the coefficient of
$D^{-d}$ in the summed equation has exactly the linear
variation of (8) of [the bound](mobile.md), with
$(k+h(u-v))z$ replaced by

$$
 (k+h(u-v))z+\alpha_u-\beta_v.
$$

To check the order bookkeeping, the linear shift carries
one $\delta$, so at this order the still unknown log
coefficient of order $r+1$ enters without any auxiliary
factor. Its increments are fixed at pole order $d$ by
the order-$r+1$ unsummed equation, exactly as in (7)
there. Any higher pole at order $r+1$ thus need not be
assumed absent. The second shift and the quadratic term
each carry two powers of $\delta$ and give the derivative
and the bilinear terms of the linearization. Two polar
variations in a quadratic term would need order at least
$2r+2>r+2$. The shifted analytic units carry $\delta^2$
in addition to their unscaled order. Hence their varying
polar part cannot contribute.

The $\alpha_u$ term cancels in a pair. At $V_v=V_w$, $v<w$,
the double pole in $U_u$ gives

$$
 b'_v+2a_v b_v+(h(w-v)z+\beta_w-\beta_v)b_v=0 .
$$

Here $a_v$ is the logarithmic derivative of the leading
translated Hermite polynomial at the generic point of
the divisor. No projection term remains since
$b_v=O(z^{-2})$. The $zb_v$ term rules out a nonzero
rational solution at infinity. The other direction gives
the same conclusion with coefficient of $z$ equal to
$-h(w-u)$ for a pair $U_u=U_w$. Starting at the empty
ends, all the $A_v$ and their counterparts in the other
direction vanish. This contradicts the choice of $r,d$.

Thus every symmetric coefficient is regular in the auxiliary
parameters, including at their common zero. In fact rational
coefficients with no finite divisorial pole are polynomials.
After setting the auxiliary parameters to zero the original two polynomials
satisfy divisibility with multiplicities, by taking the
monic remainder locally on each site. The later local
divisions on the mobile orbits remain regular in the
variable $x$, since their expansions on the circles through
every fixed order now specialize. On odd orbits the initial
zeros are simple with no adjacent poles and the original
Laurent argument applies. Away from occupied orbits a first
possible denominator zero can arise from a pure source.
There the initial germs are units, and the Laurent formula
on the initial surface suffices. Hence every rational
iterate is a Laurent polynomial at zero auxiliary parameters.

One can make the last passage purely formal. For
each finite step work over the power series ring in
$\delta$ at each nonzero limiting site. A local divisor
has a unit times a monic Weierstrass factor there.
Division on the circle gives the expansion in Laurent
series in the local variable. Regularity through every
order means that all negative powers vanish, which is
exact local divisibility in the completed ring.
The extreme coefficient calculation at zero and infinity
prevents additional zeros of the denominators with
nonzero valuation. These local tests suffice for global
Laurent-polynomial division over the Puiseux field.

The specializations keep their distinct multiplicity profiles,
so give one pair for each occupation. Conversely any pair
satisfying the recurrence was bounded above by one per
occupation. This gives (1). For an algebraic presentation,
divide recursively by Laurent polynomials
after clearing the monomial at zero. Each nonzero extreme
coefficient is predetermined by the two preceding extremes.
The conditions on remainders generate an ideal in a
localization of the finite initial coefficient ring, which
is Noetherian. The generic count may thus be computed after
the Puiseux extension, or on the corresponding dense open
parameter set.

## Which specialization has been counted?

With generic auxiliary shifts all the constructed roots
are regular. After removing the shifts, simple separated
centres and [the first intersection](intersection.md)
stay regular. At a remaining possible collision one must
test the two discriminants and the four shifted resultants.
The polynomial count alone does not imply these are units
of the Puiseux field. The [inner spectrum](inner.md) gives a
finite sufficient test at the next scale. In particular no singular-root
prescription for a localization integral has been imposed.
