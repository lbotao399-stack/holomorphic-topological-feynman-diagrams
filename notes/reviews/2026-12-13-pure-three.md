# Independent check of the relative degree-three calculation

I checked the [one-partner argument](../../explore/physics/3d-induced-level/pure_three.md)
at zero bare level with both flavours neutral and $uv(u^2-v^2)\ne0$.
The classical formula holds at all counts $a\ge4$. I also checked
the two curl tests and derivative argument in the
[following two-loop bounds](../../explore/physics/3d-induced-level/pure_three_d2.md)
for $a\ge6$. This leaves open the exact intervening two-loop
dimensions where the displayed bounds differ.

## Curl and localization

The shift from degree three to degree one on double poles is an
isomorphism at $a=4$ since $3<4$. The cohomology at positive
ghost number on the row with no partners reduces degree by degree
to the dual of the Koszul complex of $uX^j+vY^j$. The two
lowest relations are coprime. After subtracting their multiples,
the other generators have zero differential. Hence the one-ghost
series and the minimum degree nine for two ghosts follow.

For the one-partner row, the symmetrized cycle equations include
every pair of distinct marked positions. They give the displayed
formula for $C_j+C_k$ by commuting the scalar and momentum derivatives.
Three distinct positions suffice to recover each $C_j$ as half a
signed sum of these pair sums. Consequently the leading curl lies in
the ideal of the first two positive scalar jets, coefficient by
coefficient in $\zeta,Z$. Integrating a split of these coefficients
in $\zeta$ at fixed $Z$ gives the leading terms of actual cycles.
When the leading curl vanishes, the compatibility with linear
relations among derivative directions needs the antisymmetry
argument. A difference of the two weighted components is both
constant along $z_j-z_k$ and odd on interchanging these positions.
It vanishes. On either first-jet localization the primitive is now
unique after normalization at $x=0$ and all $z_j=Z/a$. These
normalizations agree on the intersection. Coprimality gives a
polynomial and descent in degree terminates. For total derivatives
the commutator of the slot operator with multiplication by the sum
of momenta cancels against the shift of the scalar jets and the
derivative of the poles. In particular there is no additional
relation mixing different orders of total differentiation.

Symmetric averaging of the four possible mergers has annihilator
the intersection of their four linear ideals on symmetric tests.
In the full polynomial ring divisibility by each linear form implies
divisibility by their product, and a symmetric multiple has symmetric
quotient. The two power-sum substitutions, the overlap with
coefficient $(b+2)(2b+1)/36$ and both exceptional specializations
give the stated series. The fifth lift at $b=-2$ uses the full
series including the constants. This is essential for cancellation
of the $c_1\psi_1$ term. The mixed monomial with exponents
$2,m-2$ in one scalar pair proves independence from the other four
lifts for $m\ge5$. Together these lifts remove the only possible
obstruction in the two-ghost group.

## Independent finite calculation

[The replay](2026-12-13-pure-three.py) works on the polynomial
curl images themselves. In total degree $m$ take all binomial
expansions of
$$
 (\zeta+X_1)^k X_2^aY_1^bY_2^c,
 \qquad
 (\zeta+Y_1)^k Y_2^aX_1^bX_2^c
$$
with $k+a+b+c=m$ and $b\le c$, averaging the two pairs separately.
Apply every positive gauge derivative directly by binomial
coefficients on these monomials. Since the action commutes with
averaging, sorting the two pairs encodes the exact normalized orbit
sums. The rank lost from the merger matrix to this image is the
kernel dimension. Appending the terms containing $\zeta$ as
additional constraints computes the kernel with no dependence
on the partner momentum. This avoids elimination of the power
sums or a choice of leading monomials.

All 40 rational ranks at $0\le m\le9$ and charges
$(1,2),(2,3),(1,-2),(2,-1)$ give the asserted dimensions.
In degree nine, for example, 250 columns span 195 dimensions.
The gauge images have ranks 191 generically at the two ordinary
samples and 190 for the two exceptional samples. Appending the
partner constraint raises these to 195 and 194. For $5\le m\le9$
the lift columns belong to the merger image, vanish under gauge
differentiation and have the full required rank.
The [receipt](2026-12-13-pure-three.json) includes every rank.

I also replayed the original polynomial and ordinary-jet tests
byte for byte. Run from the repository root.

~~~sh
python3 -B notes/reviews/2026-12-13-pure-three.py | cmp - notes/reviews/2026-12-13-pure-three.json
cd explore/physics/3d-induced-level
python3 -B pure_three.py | cmp - pure_three.json
~~~

## Two-loop scope

At $a=6$ the target comparison from pole degree two to ordinary
degree four is injective, sufficient in both directions for the
image of an actual source by naturality. The no-ghost term from
the three-$B$ fan inserts the new partner first. Exchanging the
two odd partners negates the coefficient. Applying both curls
produces $(v^2-u^2)(C(z_k)-C(z_j))$ times the stated common
scalar and two first jets. This permits an independent leading
total derivative comparison because at least one momentum slot
is free. For the ghost-only test, the corrected Koszul generators
starting at index five and their first-coordinate multiples map
onto the higher generators modulo corrections in indices three
and four. The bound is valid by taking the kernel on the
one-ghost subspace before bounding its possible quotient.

Finally the lowering derivation kills the two scalar constants
and preserves the single-pole subspaces and the ghost filtration.
On the quotient by classes represented with a ghost the positive
spin lower bound is still $a-2$. The commutator with total
differentiation therefore proves injectivity there, which gives
the saturation used to lower the unrestricted source. For the
stable range the target boundary test needs the classical map
starting in degree three at count $a-2$, derivative degree at
most ten. Divided powers of the undifferentiated $B$ absorb all
ordered choices and the indicated threshold $a=16$ suffices.
