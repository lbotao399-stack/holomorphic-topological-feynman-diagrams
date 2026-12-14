# Two independent first-current failures

[Replay](2026-12-14-z5-pair-orbits.py) · [Receipt](2026-12-14-z5-pair-orbits.json) · [Fifteen graphs and budget table](../../explore/circuit-general/bulk3-angular/pair_orbits.md)

I checked the 105 pairs directly on the five formal channels of
the archived current tensors. Throughout this review the charge
is projective. The two graphs may receive different charges.

## Independent quotient test

Use the dual coordinates of the functional annihilating the
available bare rows, with these rows eliminated by the first
columns. For a pair supplied both bare values, form the three
linear charge equations on each side using labels $0,1,3$.
Their determinants are the two ternary cubics in the functional.
For an individual graph quotient by its own bare value and take
five independent rows from the flattening of all responses.
The five maximal minors in the charge are ternary quartics.

For both problems set the middle homogeneous coordinate to one.
I reduced the generators times all monomials up to total degree
five, in decreasing total degree, and used the free monomials as
basis. The degree-five leading columns have full rank six. This
rules out infinity and reduces every monomial of higher degree
inductively. Multiplication by the first and last coordinates
commutes, and the replay checks the action on every remainder
through degree four against the next degree. Consequently the
constant vector generates the full space and the defining
polynomials annihilate it. This realizes the quotient exactly.
Its dimensions are nine on the pairs and ten on the individuals.

In all 120 cases the first multiplication has squarefree
characteristic polynomial of full degree. The reductions certify
a transitive group, a point stabilizer transitive on the
remaining points, and a permutation whose unique even cycle
is a transposition. An odd power removing the odd cycles leaves
that transposition. Double transitivity then gives the full
symmetric group. Using quadratic characters starting at
$1000003$ gives 120 independent signs by prime $1001549$.
In a symmetric group of either degree every proper normal
subgroup lies in the alternating group, so a nontrivial common
Galois quotient would share the quadratic field. Induction
gives the direct product $S_{10}^{15}\times S_9^{105}$.

The pair characteristic polynomials agree with the archived
primitive resultant digests. I counted real roots using the
[Descartes subdivision](2026-12-14-z5-side-joint.py). The
multiplicities for $1,3,5,7,9$ real roots are $7,32,26,25,15$,
giving 543 real failure pairs. Every individual orbit also
has a real point.

## Distinct charges and simultaneous failures

Each determinant has rank two at each simple common zero.
A lower rank would make its differential zero. A kernel line
therefore lies in the nonic root field. A rational line would
annihilate the three rows over all nine conjugate points.
Any linear form vanishing there is identically zero, since a
line through all nine would divide both cubics. This would
make a determinant identically zero. Maximality of the point
stabilizer now gives degree nine for either kernel line.

There is a further separation test. For each of the 105 pairs
the twenty minors of the stacked six-by-three matrix span
**all ten ternary cubics**. Thus even if both graphs are given
the *same* arbitrary charge these three labels always suffice
with both bare rows. Two labels cannot suffice for this
equal-charge problem over the algebraic closure. The resulting
four-by-three linear matrix in the charge has a nonzero rank
defect by the codimension-two bound. This bound applies also
when the linear map itself has a nonzero kernel.

In particular the two kernel lines over one common zero are
different. Nor can the two sets of nine lines intersect after
different choices of the zero. An identification would give
an equivariant bijection of two natural nine-point actions.
A point stabilizer fixes only the corresponding point in the
second action, contradicting the stacked test. For different
pairs, nonrational kernel lines cannot coincide by independence
of the splitting fields. Thus **all 1,890 individual charges
in the exceptional pairs are distinct**, including 1,086
real ones. A real line in a conjugate orbit forces the
underlying root to be real by the degree calculation.

Consequently one assignment can fail only on disjoint pairs,
and none of these vertices can be assigned an individual
degree-ten defect. Conversely choose a real root in each desired
factor and rational charges on unused graphs. This realizes
every such choice with no additional failures. For $s$
individual defects and $r$ pairs the joint field degree
$10^s9^r$ follows by multiplying orbit sizes in the independent
factors. This degree divides every field degree of realization.

## Label budgets

For all entries of the budget table I used evaluations on
the integer simplex of the indicated degree, setting the last
coordinate to one. The remaining coordinates are nonnegative
integers with sum at most that degree. The falling factorial
basis makes interpolation triangular with nonzero diagonal
modulo $1000000009$. Evaluating all minors times monomials at
these nodes gives full rank in each of 4,200 tests. This
includes both orientations and all 23 sets supporting constant
insertions by separating the four injection sites. No
seven-label set separates those sites on every graph.

For necessity, $k$ linear equations in three charges impose
codimension at most $\max(k-2,0)$ on the dual functional.
Intersect the image with the rank-at-most-two cone and include
the kernel when taking its inverse image. The two bounds add,
so their sum must be at least $5$ minus the number of supplied
bare rows. The remaining endpoint exclusions follow from the
single-graph decics when the other side contributes at most
two equations. For the three-label real obstruction with both
bare rows, two odd real ternary forms have a real projective
intersection by odd multiplicity after removing any even
common factor, or directly on an odd common factor.

Run from this directory with
`python3 -B 2026-12-14-z5-pair-orbits.py | cmp - 2026-12-14-z5-pair-orbits.json`.
