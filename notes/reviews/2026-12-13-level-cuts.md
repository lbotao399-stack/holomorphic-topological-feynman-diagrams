# Independent component and binary form counts at level one

[Program](2026-12-13-level-cuts.py) · [Receipt](2026-12-13-level-cuts.json) ·
[Level-one theorem](../../explore/circuit-general/twistor-completion/first/level_one.md)

The intersections over all 196 graphs give **18** rational
triples, **451** quadruples over the algebraic closure and
**271** nine-sets with constant padding. No eight-set survives
through graph 319. All four sorted lists, including the empty
list, agree by digest. There are **1663** nested chains. One is
$$
 (0,3,5)\subset(0,1,3,5)\subset(0,1,3,5,6,8,12,13,15).
$$

For a triple use the [four determinant evaluations](2026-12-13-level-one.md)
and retain exactly the degree-three polynomials irreducible over
the rationals, excluding a root at infinity. For a quadruple,
keep all four homogeneous cubic minors, including zeros. Multiply
each by the three degree-two monomials. The twelve products must
span the six binary forms of degree five. A common projective
root precludes this. Conversely if there is no common root,
fix one nonzero cubic and take a linear combination of the
others missing all its roots. This is possible over an infinite
field by avoiding finitely many proper subspaces. The two
coprime cubics have no relation with quadratic coefficients,
by divisibility, so their six products are independent. The
replay tests full rank first modulo $2147483647$ and rechecks
any lower rank over the integers.

For padding delete the selected edges and count the remaining
components, including isolated vertices. A combination of selected
currents giving a pointwise constant must kill every cycle
variation, hence is a difference of vertex potentials constant
on each remaining component. The constant values are exactly
the span of the component source sums. Their rank must be three.
With $m$ selected edges and $c$ components, the cuts supported
on the selection have dimension $c-1$, leaving restricted cycle
rank $m+1-c$. After the source test, cancel the bare coefficient
pair $(a,b)$ using the row combination $bA-aB$ on the two current
matrices. It has to detect every nonzero charge, so its rank is
three. This already requires restricted cycle rank at least three.
The component test and this last matrix rank therefore suffice
without constructing a fundamental cycle basis.

~~~sh
python3 -B 2026-12-13-level-cuts.py | cmp - 2026-12-13-level-cuts.json
~~~
