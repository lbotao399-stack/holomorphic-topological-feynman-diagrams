# Mobile Bethe roots and a bound by the conifold product

For generic sources, let the coefficient of $X^rY^n$ count
distinct [regular Bethe vacua](complement.md) at ranks $r,n$,
levels $(k+h,-k)$ with $k,h>0$. The coefficient is bounded
above by the same coefficient of

$$
 \boxed{\displaystyle
 \prod_{j\ge0}
 (1+X^{j+1}Y^j)^{k+(j+1)h}
 (1+X^jY^{j+1})^{|k-jh|}
 \prod_{\ell\ge1}(1-(XY)^\ell)^{-2h\ell}.}
 \tag{1}
$$

The first product counts [the odd intervals](vacua.md).
The second is the $2h$th power of the MacMahon function.
It comes from the two directions of motion in the
[octahedron recurrence](octahedron.md), with $h\ell$ choices
of centre for a string of $\ell$ pairs in each direction.
We prove here that each occupation has **at most one** lift.
[Constructing lifts](mobile_lift.md) is a separate step.

## Two families of lines

Put $q=p\exp(\epsilon)$ in the recurrence. This invertible
change of deformation parameter preserves all Puiseux orders.
Consider an orbit with equal positive ranks at $\epsilon=0$.
By (2) of [the count](vacua.md), no $t_m$ can be one at
a site of this orbit. Its source would require $R(s-1)=Ss$
with $R=S>0$. Use integer coordinates $u,v$ on the lattice
of polynomials and sites. For logarithmic displacement $x$
write

$$
 A_{u,v}(x)=Q_{u-v}(\omega p^{u+v}e^x).
$$

The recurrence is exactly

$$
 \begin{aligned}
 A_{u+1,v}(x)A_{u,v+1}(x)
 ={}&A_{u+1,v+1}(x)A_{u,v}(x)\\
 &-T_{u,v}(x)A_{u+1,v+1}(x+\epsilon)A_{u,v}(x-\epsilon).
 \end{aligned}
 \tag{2}
$$

To factor $T_{u,v}(x)=t_{u-v}(\omega p^{u+v+1}e^x)$ put
$B=\xi_1\xi_2(\omega/\sqrt P)^{k+h}\omega^{-k}$. Then

$$
 \begin{aligned}
 U_u&=\xi_2^{-1}(\omega p)^k B^u p^{hu(u+1)+ku},\\
 V_v&=B^v p^{hv(v+1)-kv},\\
 T_{u,v}(x)&=\frac{U_u}{V_v}\exp\big((k+h(u-v))x\big).
 \end{aligned}
 \tag{3}
$$

At $x=0$ the $U$ and $V$ sets are disjoint. Within either set
a value can occur at most twice. For example, equality at
$v<w$ requires $B^{w-v}p^{(w-v)(h(v+w+1)-k)}=1$.
Two distinct partners of $v$ would make $p$ a root of unity.

Write $e_{u,v}$ for the limiting number of roots at this
site. The source-free recurrence is
$e_{u+1,v}+e_{u,v+1}=e_{u+1,v+1}+e_{u,v}$, hence

$$
 e_{u,v}=f_v+g_u
 \tag{4}
$$

with $f,g$ of finite support and nonnegative integral entries.
Indeed the increments in either direction are independent of
the other coordinate, and have finite support by the two
initial rows $u-v=0,1$. The tails on each side are constant.
The two equal row totals force the jump between the tails
to vanish, by summing $e_{u+1,u}-e_{u,u}$ over $u$. The
two constants can thus be set to zero simultaneously. Take
the other coordinate far away to get nonnegativity.

## Equations for the first displacement

Here are the details controlling collisions. Work at scale
$x=\eta z$ where $\eta$ is a positive power of $\epsilon$ and
$\delta=\sqrt{\epsilon}$. We will take $\eta=\delta$, after
excluding displacements of larger magnitude in the sense of
Puiseux order. Let $\tau=\epsilon/\eta$. At each site take
the monic polynomial in $z$ with roots the scaled logarithmic
displacements of its $e_{u,v}$ roots. Write $L_{u,v}$ for
its logarithm expanded at infinity, with leading term
$e_{u,v}\log z$. The other roots give analytic units in $x$
at the site. Write $[\,\cdot\,]_-$ for removal of all
nonnegative powers of $z$ in a Laurent expansion at infinity.

If the original two rows have bounded scaled displacements,
so does every fixed row. To see this, divide the local
expression for $A$ by $\eta^{e_{u,v}}$ and use (2) in
successive rows. At leading order the two shifted products
on the right have the same monic factors, with nonzero
relative coefficient $1-T_{u,v}(0)$. The orders are additive
on products of polynomials. More explicitly, the minimum
coefficient valuation of the scaled local monic polynomial
is nonpositive and equals zero exactly when every scaled
root is bounded. The three known sites have minimum zero,
so the fourth has minimum zero as well. Analytic units reduce
to constants here. The limiting monic factors therefore
satisfy the multiplicative version of (4).

Use $L^0$ for the order-zero logarithm. By the same separation
as in (4),

$$
 L^0_{u,v}=F_v+G_u .
$$

Each term is the logarithm of a monic polynomial, read on
a line far from the other family. In particular their supports
are finite. In the next calculation a prime denotes
$d/dz$. Put $a_v=F'_{v+1}-F'_v$ and

$$
 c_{u,v}=\frac{U_u}{U_u-V_v}.
$$

Keep $u$ outside the support of $g$ with $u+1$ also outside.
Take logs in (2), moving the unshifted product on the right
to the left. Project onto negative powers. The left side is

$$
 L_{u+1,v}+L_{u,v+1}-L_{u+1,v+1}-L_{u,v}.
 \tag{5}
$$

The right side is the negative part of
$\log(1-T_{u,v}(\eta z)\exp(\Delta))$, where

$$
 \begin{aligned}
 \Delta={}&L_{u+1,v+1}(z+\tau)-L_{u+1,v+1}(z)\\
 &+L_{u,v}(z-\tau)-L_{u,v}(z)
 +\text{analytic unit contributions}.
 \end{aligned}
$$

The unit contributions are $O(\epsilon)$, with polynomial
coefficients in $z$ at each order. At order $\epsilon$
they are constant in $z$. Thus they cannot affect the
first two orders below. All expansions are formal.
Summing (5) over $v$ gives zero. The order $\tau$ yields

$$
 \sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}
 \frac{U_u}{U_u-V_v}\,a_v=0 .
 \tag{6}
$$

Since infinitely many different $U_u$ occur, this is a
rational identity in $U_u$. Each singleton $V_v$ has
$a_v=0$. Each pair $V_v=V_w$, $v<w$, has $a_w=-a_v$.
The same argument in the other direction interchanges
$F,V$ with $G,U$, keeping the coefficient $U_u/(U_u-V_v)$.

## The larger scale cannot occur

Suppose the smallest positive order of a nonzero displacement
in the two original rows is less than $1/2$. Use that power
of $\epsilon$ for $\eta$. Thus $\tau$ has strictly higher
order than $\eta$. Through order $\eta$ equation (5) is
homogeneous. In the region of large positive $u$, all
corrections through this order are independent of $u$,
since they have finite support in $v$.
Divide the summed equation by $\tau$ and take its
$\eta$ coefficient. Corrections to the logarithms give only
simple poles in $U_u$. The sole possible double poles come
from differentiating the coefficient,

$$
 \sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}
 c_{u,v}(1-c_{u,v})(k+h(u-v))[z a_v]_- .
$$

For each pair the $k+hu$ part cancels by (6). A double
pole then forces $h(w-v)[z a_v]_-=0$. Hence $a_v$ has
only a $1/z$ term. Starting at the empty end shows that
every polynomial in $F$ has only zero roots. Interchange
the directions to obtain the same assertion for $G$.
This contradicts the chosen scale. All displacements are
therefore of order at least $1/2$.

## The double poles fix the occupations

Now $\eta=\tau=\delta$. Use $L^1$ for the coefficient of
$\delta$ in $L$. Fractional intervening powers can occur
in a Puiseux calculation. In the sum over $v$ the right
side already has a factor $\delta$, so at order $\delta^2$
only $L^0,L^1$ enter. For sufficiently large positive $u$,
the order-$\delta$ version of (5) gives

$$
 L^1_{u+1,v}-L^1_{u,v}
 =-\sum_{\substack{j<v\\\mathrm{sites}}}c_{u,j}a_j .
 \tag{7}
$$

Set $b_{u,v}=(L^1_{u,v+1}-L^1_{u,v})'$.
The order-$\delta^2$ equation after summing is

$$
\begin{aligned}
0={}&\sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}
 c_{u,v}\left(
 b_{u,v}-\sum_{\substack{j\le v\\\mathrm{sites}}}c_{u,j}a'_j
 +\tfrac12(F''_{v+1}+F''_v)\right)\\
 &+\sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}
 c_{u,v}(1-c_{u,v})
 \left((k+h(u-v))[z a_v]_-+\tfrac12 a_v^2\right).
\end{aligned}
\tag{8}
$$

The first line follows by using (7) on the translated
logarithms. The second uses the first and second derivatives
$c,c(1-c)$ of $\log(1-T e^\Delta)$ with respect to $\Delta$
at zero, also differentiating the exponential in (3).
All $u$ dependence in the grouped $b$ terms drops out.
Indeed by (7) $b_{u+1,v}-b_{u,v}=-c_{u,v}a'_v$ and the
increments cancel within each group of equal $V$. The
$k+hu$ in the second line again cancels. Thus (8) is a
rational identity in $U_u$.

At a pair $V_v=V_w$, $v<w$, the double pole from the nested
sum is the coefficient of $c_{u,v}^2$ times
$-(a'_v+a'_v+a'_w)=-a'_v$. The second line contributes
$-h(w-v)[z a_v]_--a_v^2$. Therefore

$$
 a'_v+a_v^2+h(w-v)[z a_v]_-=0 .
 \tag{9}
$$

Write $H=\exp(F_{v+1}-F_v)$, a monic rational function,
$d=f_{v+1}-f_v$, $\ell=w-v$. Since $a_v=H'/H$ and
$[z a_v]_-=z a_v-d$, this is

$$
 \boxed{ H''+h\ell(z H'-dH)=0. }
 \tag{10}
$$

A finite pole would give an uncancelled highest pole in
$H''$. Thus $H$ is polynomial and $d\ge0$. There is exactly
one monic polynomial for each $d$, with simple roots by
uniqueness for the differential equation. Its coefficients
satisfy, for $j<d$,

$$
 [z^j]H=\frac{(j+2)(j+1)}{h\ell(d-j)}[z^{j+2}]H.
$$

This is the Hermite equation after rescaling the argument.
The same calculation with large $v$ and a pair $U_u=U_w$
replaces $h\ell$ by $-h\ell$, from the difference of
$k+h(u-v)$ at the two endpoints. The coefficients
$c_{u,v}$ have the same nonzero double-pole test in either
variable.

For the first family one obtains $d$ copies on the consecutive
sites $v+1,\ldots,w$ of $f$. These sites supply $d$ copies
of an interval of $\ell$ pairs in the two original rows.
The second family supplies the intervals in $g$. To count
the first family take $v=0,w=\ell$, shifting $\omega$ by
an even power of $p$ to translate to this position. Then

$$
 (B p^{h(\ell+1)-k})^\ell=1.
$$

There are $h\ell$ different values of $\omega$. The second
family gives $(B p^{h(\ell+1)+k})^\ell=1$, also $h\ell$
values. This counts individual intervals even when several
lengths are allowed on a single orbit. For a specified
direction and length a translation changes the indicated
location, so no interval is counted twice.

## Why a multiplicity profile cannot have two lifts

Suppose two solutions have the same occupations, including
the odd intervals. Equation (10) fixes the leading monic
polynomials in the scaled coordinate on every equal-rank
orbit. If both original rows there agree to all orders,
the odd intervals agree by the invertible prefix equations
in [the odd-interval proof](vacua.md), treating the other
roots as external symmetric polynomials.

Otherwise let $\gamma>0$ be the first difference order in
$\delta$ of the scaled monic coefficients on any equal-rank
orbit in the original rows. In the unscaled variables the
first difference is at least of order $\gamma+1$, since any
changed coefficient carries a displacement. This also holds
for the odd intervals by their implicit equations. It persists
for fixed later rows by (1) of [the recurrence](octahedron.md),
using Laurent-polynomial division with a unit extreme
coefficient. Local factors in disjoint neighbourhoods preserve
this order by coprime factorization.

At the chosen orbit take the difference of the logarithmic
equations and divide by $\delta^\gamma$. All scaled log
differences stay bounded in every fixed row by (5). Indeed
the unshifted left side propagates these differences, the
shifted right side starts one order higher, and differing
analytic units there contribute at order at least three after
division. At leading order we have the homogeneous relation,
so the leading log differences again separate into two
finitely supported families. They are rational functions
vanishing at infinity, because the leading monic polynomials
agree. For clarity, the next two orders of the difference
calculation work as follows.

* In the sum over $v$, at order one after division, (6)
  holds with $a_v$ replaced by its variation. The variation
  is the derivative of the difference of the two successive
  separated log variations.
* At order two, (7)–(8) are replaced by their linearizations.
  The difference of the squared first-order shifts divided
  by $\delta^\gamma$ gives twice the common leading shift
  times its variation. The terms from (7) again cancel in
  pairs or give the derivative double pole.

Consequently a leading variation $b$ of $a_v$ at a paired
endpoint satisfies

$$
 b'+2a_v b+h\ell z b=0 .
$$

Here $b=O(z^{-2})$ at infinity because degrees are unchanged.
For the other direction change the sign of $h\ell$. A nonzero
rational $b$ is impossible since $zb$ has strictly higher
degree at infinity than both other terms. Thus all variations
vanish, starting at the unoccupied ends. This contradicts
the definition of $\gamma$. The proof also covers shared
zeros of the different Hermite polynomials, since it used
their logarithms at infinity throughout.

Each interval of length $\ell$ pairs therefore contributes
at most one choice for every nonnegative occupation, giving
(1). The argument works over an algebraic closure of the
generic parameter field, including any algebraically closed
extension of the coefficient field. It bounds the number of
distinct solutions without assuming the fibre finite in
advance. It does not count scheme multiplicities at a
singular solution.

[Existence tests](mobile_lift.md) · [Classical mobile blocks](mass_vacua.md)
