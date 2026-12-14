# Four direct paths by homogeneous multiplication

[Independent program](2026-12-14-four-direct.py) ·
[Receipt](2026-12-14-four-direct.json) ·
[Main result](../../explore/circuit-general/bulk3-angular/direct_four.md)

The inputs are the four original current tensors and the reported witness
tables. I used the original three injections throughout, including graph
169. The calculation below does not use the resultant or its intermediate
polynomials.

## Rows and annihilators

In each tensor a row is the list of three readings at unit injections,
each reading having five formal coefficients. Flattening gives 15 entries.
Adjoining the three possible single-injection copies of the bare row to
the 16 flattened rows leaves the rank unchanged. Thus every nonzero charge
recovers the bare row from the full set. Taking that row and any pair of
high-free labels gives a determinant in the three low coordinates. Its
coefficients as the pair varies have rank six on the charge quadratics.
Hence every nonzero charge gives the whole low space.

For the two high coordinates, both the high-coordinate and the injection
flattenings have rank one in each graph. The four resulting high lines are
pairwise distinct. The only label meeting every high support is 15. Any
three bare rows are independent.

Fix three labels. For each graph separately, pair the three low
coordinates with \((x,y,z)\) and the two high coordinates with \((u,v)\)
in the three by three matrix of labels against injections. At most one
column of a nonzero determinant term can use the high part, by rank one.
The program computes \(F+uD+vE\) by the constant term and the two
single-column replacements summed over the three columns. Thus \(F\) is
cubic and \(D,E\) are quadratics. A joint obstruction requires a nonzero
low functional once all four high supports are met. Each graph admits its
own nonzero charge exactly when its determinant vanishes.

Of 560 triples, 355 miss a high support and 49 more admit rational
solutions. The program verifies each of the latter by equality of ranks
for the full four rows \((F,D,E)\) and their last two columns at the
specified rational direction.

## Independent length and field test

In 154 cases take the four maximal minors of these rows. In two cases a
high row is identically zero. Take its cubic and the remaining determinant.
The forms are homogeneous in \(x,y,z\). For each ideal take homogeneous
quotients in degrees eight and nine by exact row reduction modulo 100003.

The following bounds explain why this much computation suffices in
characteristic zero. In the four-minor case the signed minors have three
relations given by the three columns. The relations are independent over
the polynomial ring since a minor is nonzero. Each multiple of each relation
subtracts a dependence from the count of available equations. In degree
\(d\ge8\) the dimension of the quotient is therefore at least

\[
 \binom{d+2}{2}-4\binom{d-5}{2}
       +2\binom{d-7}{2}+\binom{d-8}{2}=33.
\]

Here a binomial with top index below two vanishes. In the other case use
the product relation of the cubic and septic to get

\[
 \binom{d+2}{2}-\binom{d-1}{2}-\binom{d-5}{2}
                      +\binom{d-8}{2}=21.
\]

Both bounds are attained in degrees eight and nine modulo the prime.
Primitive integer forms lift the same ranks by nonzero minors. Multiplication
by \(y\) from degree eight to nine is invertible modulo the prime, hence
also over the rationals in these quotient bases. Surjectivity persists
by multiplying by each variable. The bounds then give equality and
invertibility in all higher degrees. There are no points with \(y=0\)
since all forms in degree nine already vanish there on the zero set.
Localizing at \(y\) and taking degree zero now identifies the affine
algebra with the degree-eight quotient.

The commuting matrices of multiplication by \(x/y,z/y\) are obtained by
dividing the two corresponding maps by the \(y\)-map. The characteristic
polynomial for \(x/y\) is squarefree modulo 100003. For each nonzero high
row take one nonzero quadratic from that row. The vertical stack of
multiplication matrices for all pairwise products of those quadratics at
\(y=1\) has full column rank. Both properties lift. Consequently the affine
algebra splits over the algebraic closure into one-dimensional eigenspaces,
and at each point at least two distinct high lines survive. The last two
columns there have rank two, so the equations for \(u,v\) are consistent.
The simple spectrum also makes \(x/y\) a generator of the algebra, so the
second affine coordinate, both high coordinates and a kernel vector in
each graph can all be obtained over the field of that root.

## Integer reconstruction and arithmetic

Write \(n=33\) or \(21\). Take \(55-n\) independent degree-nine relation
rows and append the \(n\) rows
\((x-Ty)b\) for monomials \(b\) in the degree-eight quotient basis. The
determinant is the characteristic polynomial up to a nonzero rational
scalar. Eliminate the last rows with unit pivots by replacing \(xb\) by
\(Tyb\) repeatedly, strictly decreasing the \(x\)-exponent. The remaining
integer determinant has size 22 or 34. Its polynomial degree is at most
\(n\) from the original determinant. Values at \(T=0,\ldots,n\) therefore
recover it by finite differences. Normalize to primitive coefficients
with positive leading entry.

All integer factor digests and all monic samples modulo 100003 agree.
The program independently isolates complex roots by rigorous balls,
requires simple roots and exactly one matching conjugate ball per root,
and counts the matches with the root itself. With multiplicity across
label triples, the count is

\[
 154\cdot33+2\cdot21=5124,\qquad 1371+533+30=1934
 \quad\text{real}.
\]

Every factor has the listed squarefree prime reductions. A full cycle
gives transitivity, a cycle fixing just one point gives double
transitivity, and raising the unique-even-cycle permutation to the odd
common multiple of its odd cycle lengths yields a transposition. Thus each
group is symmetric. The program reconstructs the earlier 499 septics in
their original affine coordinate and computes every discriminant directly.
The quadratic-character matrices on the new and joint collections have
ranks \(173\) and \(672\) over the field of two elements. This proves
independence of all discriminant square classes. Each nontrivial quotient
of a symmetric group here admits a sign quotient, so adjoining splitting
fields successively gives the full direct product.

With a single bare row, the program factors common divisors on its
annihilating line and checks the omitted point separately. For **each**
irreducible candidate factor it compares the two matrix ranks again by
testing the minors in its residue field. With two bare rows it checks
the single perpendicular direction. The ten complete tables including
their per-triple digests agree.

Run from this directory with Python and python-flint.

~~~sh
python3 -B 2026-12-14-four-direct.py | cmp - 2026-12-14-four-direct.json
~~~
