# Two Bethe polynomials and the octahedron recurrence

**[P]** The two [node complements](complement.md) can be
iterated even for counting purposes at a collision. One must
prove divisibility at each step. An unselected multiple root need
not be a new regular vacuum.

Use the same $a,b,c,d$, $P=ab=cd$ and topological fugacities
$\xi_1,\xi_2$. Choose either square root of $P$. In a common
coordinate $z$ the first-node roots are $\sqrt P x_i$ and the
second-node roots are $v_i$. Write $p=a/\sqrt P$ and $q=c/\sqrt P$.
Thus $b/\sqrt P=p^{-1}$ and $d/\sqrt P=q^{-1}$. Take the two
monic root polynomials in this coordinate to be $Q_0,Q_1$.
In this calculation $m$ labels successive polynomials and
has no relation to the genus. Put

$$
 t_m(z)=\big[\xi_1(z/\sqrt P)^{k+h}\big]^m
         \big[\xi_2 z^{-k}\big]^{m-1}.
$$

For generic parameters and **any** distinct, off-pole solution,
the following recurrence gives nonzero Laurent polynomials at
every positive and negative step,

$$
 \boxed{\displaystyle
 Q_{m+1}(z)Q_{m-1}(z)
 =Q_m(pz)Q_m(z/p)-t_m(z)Q_m(qz)Q_m(z/q).}
 \tag{1}
$$

In particular, if $d_m$ is the number of roots in $\mathbb C^\times$
with multiplicity, then

$$
 d_0=r,\qquad d_1=n,\qquad
 d_{m+1}-2d_m+d_{m-1}=|k+mh|.
 \tag{2}
$$

At $m=1,0$ divisibility is precisely the first and second Bethe
equation, respectively. The reciprocal appearing in $t_0$ is
essential. At zero and infinity the two terms of (1) have
different orders unless $k+mh=0$. In that case $t_m$ is a
constant different from one. At either end the shifted leading
monomials in each pair have product independent of the shift.
Thus every rational iterate is nonzero. Subtracting lowest from
highest exponent gives (2) once there are no other poles.

## No poles at a nonzero point

We use the [Laurent theorem of Speyer, §2.1](https://arxiv.org/abs/math/0402452),
with all edge variables one. For the octahedron recurrence
with a plus sign and both coefficients one, values above a
bounded stepped surface are Laurent polynomials in its initial
values. The surface assigns a height to each lattice point,
of the required parity, differing by one between neighbours.
Time reversal gives the statement below the surface.

To apply it to (1), fix $z$ near a nonzero point. Use the grid
$p^i q^j z$ with $i,j$ integers. Take either parity of $m+i+j$.
Local logarithms give

$$
 \log(-t_m(p^i q^j z))=C_m+iD_m+jE_m
$$

with $C_m,D_m,E_m$ affine in $m$, using one fixed logarithm of
$-1$ and the monomial formula for $t_m$. Multiply the value
of $Q_m$ at this grid point by $\exp L$ where

$$
 L=\tfrac12 j^2(C_m+iD_m)+\tfrac16 j^3E_m.
$$

Its second differences in $m,i$ vanish, and the second difference
in $j$ is $C_m+iD_m+jE_m$. The two coefficients in the new
recurrence are therefore both one. These multipliers are units.

Take the initial surface with alternating heights $0,1$.
Regard its entries as analytic germs in $z$ at the point in
question. The zeros are simple. No two neighbouring sites
vanish because all four matter divisors were excluded.
At every zero the numerator for its exchange vanishes by
the corresponding Bethe equation.

Change the first derivatives of the **nonzero** initial germs
independently, leaving their values fixed. The exchanged germ
at each zero is now generically a unit. Indeed the numerator
still vanishes and its derivative has nonzero coefficient in
each of the four neighbouring derivatives. Exchange the zero
sites, raising $0$ to $2$ or lowering $1$ to $-1$. These moves
commute since no two sites are neighbours. They give a bounded
stepped surface of units. Only finitely many sites in the cone
of any requested entry matter. The Laurent theorem on this
surface makes that entry regular for generic perturbed germs.

Finally use the Laurent formula on the **original** surface.
All initial orders and their leading coefficients stayed fixed.
Every negative Laurent coefficient at the point is polynomial
in the derivative changes, with only fixed nonzero denominators.
It vanishes generically, hence also at zero change. The two
formulas agree by the reversible recurrence as rational
identities in independent initial data. This proves regularity
even if an exchanged germ originally vanished. A rational
function with poles only at zero and infinity is a Laurent
polynomial, proving (1)–(2).

## Degeneration of the matter doublets

Keep $p,\sqrt P,\xi_1,\xi_2$ independent and generic. Let
$q=p(1+\epsilon)$ and take Puiseux series in $\epsilon$,
allowing algebraically closed extensions of the constant
field. All original roots have order zero. Indeed, group
together the roots of any fixed nonzero order. Matter ratios
between different orders tend to one, while those internal to
the group cancel in the product of its Bethe equations.
For a group of ranks $R,S$ this forces $(k+h)R-kS=0$.

At a fixed order, after removing its common power, group the
leading coefficients in alternating orbits. In an orbit with
representative $\omega$ the first-node coefficients are
$\omega p^i$ for even $i$, the second-node coefficients
$\omega p^i$ for odd $i$. Only adjacent sites have a surviving
interaction. Therefore for the ranks $R,S$ of each such orbit
of nonzero order, multiplication first gives $(k+h)R-kS=0$,
then $\xi_1^R\xi_2^S$ times a monomial in $p,\sqrt P$ equal
to one. Independence excludes this. The refinement to orbits
is needed because different leading coefficients need not
agree within an order group.

Every $Q_m$ has a nonzero Laurent-polynomial reduction at
$\epsilon=0$. In fact (1) inductively reduces its numerator
to $(1-t_m)Q_m(pz)Q_m(z/p)$, nonzero as a polynomial.
The minimum coefficient valuation is additive on products,
so the new minimum is zero. The extreme coefficients also
remain units by the same argument at zero and infinity as
in (2).

For any orbit let $e_{m,i}$ be the limiting multiplicity in
$Q_m$ at $\omega p^i$, using $i$ of the same parity as $m$.
By (1), when $i$ has the parity of $m-1$,

$$
 \boxed{\displaystyle
 e_{m+1,i}+e_{m-1,i}=e_{m,i-1}+e_{m,i+1}
                 +\mathbf1_{t_m(\omega p^i)=1}.}
 \tag{3}
$$

Indeed the last term comes from a simple root of $1-t_m$.
If $k+mh=0$ there is no such root. The multiplicities are
nonnegative at **all** times, without a simplicity assumption
on any of the later polynomials.

[Counting the orbits](vacua.md) · [Finite checks](vacua.py)
