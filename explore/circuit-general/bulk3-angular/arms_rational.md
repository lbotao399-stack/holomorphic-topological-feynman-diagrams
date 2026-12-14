# Rational charges on the twelve triangle subdivisions

[Exact test](arms_rational.py) · [All two-graph cases](arms_rational.json)

For the [twelve graphs with a doubled triangle side](arms.md),
require the prescribed nonzero charges to be rational, still
independently in every graph and slot. Use the same conservation
criterion on common labels and allow repeated labels in products.
**Exactly 141 six-sets give all five formal coefficients for
every such nonempty list.** Six is still minimal. Of these sets,
79 first lose the guarantee over an extension of degree nine.
For each of the 79 such a field can be chosen real.

The five-label obstruction is rational since it uses only
linear kernels. A six-set with a single usable graph cannot
suffice either. At length one fix a rational charge. The three
independent conservation sums lie in the bare line, leaving
at most three further dimensions, hence rank at most four.
The 62 six-sets with at least three usable graphs work in
every characteristic-zero field. It remains to decide all
101 six-sets with exactly two usable graphs.

## Two simultaneous cubics

A failing functional at length one must annihilate both
bare rows. These have rank two in all 101 cases. In the
three-dimensional annihilator, use the basis obtained by row
reduction in coefficient order, setting each free coordinate
to one in turn and the other two to zero. Write $(s,x,y)$
for the weights of the resulting three basis rows.

On a fixed edge, applying this functional to the three signed
injection rows gives a row of three linear forms. Regard it
as nine rational coefficients. Select a basis among the six
rows this way, scanning labels in increasing order. The three
cut relations leave at most three basis rows. A nonzero
charge annihilates the readings under the chosen functional
precisely when the evaluated basis has rank below three.
With three basis rows, this requires one cubic determinant
to vanish. The two graphs use the same functional and can
take independent kernel vectors.

In 22 cases these rational functional weights give a rank
drop on both sides, checked directly by rational elimination.

| Usable graphs | Six-sets | Weights |
|---|---:|---|
|78, 81|13|$(0,1,0)$|
|153, 169|5|$(0,1,0)$|
|81, 87|3|$(0,1,0)$|
|87, 90|1|$(0,199312155,930628)$|

The last six-set is $(8,11,12,13,14,15)$. Its nontrivial
cubic on $s=0$ has the factor $(930628x-199312155y)^2$.
Only rank failure at the displayed rational point is needed.

## The other 79 six-sets

Both graphs give three rows and both determinants have nonzero
$y^3$ coefficient. Eliminate $y$ by the Sylvester resultant,
a homogeneous polynomial of degree nine in $s,x$ by the
degrees of the two cubics. At $x=1$ compute it at
$s=0,1,\ldots,9$ and interpolate by forward differences.
The [resultant implementation](pair_orbits.py) verifies
degree nine and clears content, taking positive leading
coefficient. Thus the leading coefficient excludes $x=0$
with $s\ne0$, and at $s=x=0$ the two nonzero $y^3$
coefficients rule out the remaining projective point.

The receipt supplies a prime per case where the degree stays
nine and the reduction is irreducible. This proves rational
irreducibility. Every field of finite degree supporting a
failure contains a root and therefore has degree divisible
by nine. Conversely, each root gives exactly one common
$y$ over its root field. Indeed at a simple resultant root
the Sylvester matrix has corank one, since corank at least
two would kill its determinant derivative. The polynomials
have unchanged degree in $y$, so their greatest common
divisor is linear there. Taking a real root of the odd-degree
resultant produces a real field of degree nine and nonzero
kernel charges in that field. Thus the bound is attained
already at length one.

Over any field where the first rows succeed, normalized cut
sums fill all other prescribed slots as in the twelve-graph
proof. In particular $62+79=141$ gives the rational count.

Reproduce from this directory with
`python3 -B arms_rational.py | cmp - arms_rational.json`.
