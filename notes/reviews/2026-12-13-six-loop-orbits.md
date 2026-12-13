# Signed symmetry reduction of the sixth-order bare integrals

The [original census](../../explore/five-d-cs-costello/order-six/census/README.md)
contains 4,420 graphs. Exactly 4,373 have nonzero full color. The
[original determining input](../../explore/five-d-cs-costello/order-six/quadratic/README.md)
leaves 4,371 of these graphs. On that input the four momenta, in order, are
\((1,0),(0,1),(1,1),(-2,-2)\). Each matrix is the corresponding cyclic
matrix unit, with the last unit closing the four-cycle.

| Stage | Remaining geometric evaluations |
|---|---:|
| 24 assignments per graph of nonzero color | 104,952 |
| Pair by exchanging the two holomorphic directions, cancel zero color weights | 50,308 |
| Check all four splitting columns for linear dependence | 46,488 |
| Group under original graph automorphisms | 42,144 |
| Remove the five orbits integrated on graphs 0, 1, 2 | 42,139 |

The last line covers 4,368 graphs. Each evaluation is one geometric integral
times a polynomial in the rank. This counts the remaining requests and
allows further cancellations. No nonvanishing premise on these integrals is
needed.

## Assignment weights

For each trace word, multiplying the matrix units imposes one Kronecker
delta per consecutive index, including the last and first. The
[checker](verify_20261213_bare_orbits.py) evaluates these deltas on every
assignment of the original matrix inputs, retaining the permutation sign.
The two assignments differing by the exchange of the holomorphic directions
have equal geometric densities because the determinant multiplier is raised
to the sixth power. Add the two signed weights. The zero pairs include all
directions on graphs 1844 and 2030.

In a chain of series edges each independent splitting differential occurs
only in a holomorphic row. Its column equals the common oriented cycle
column tensored with the cumulative charge just before its segment, up to
the common chain resistance. The four such columns must have rank four.
The checker builds a spanning tree of the original graph and forms the
integer columns using all six chord coordinates. For all 50,308 pairs of
nonzero weight, rank loss occurs exactly when sources 2 and 3 lie on the same
chain. This gives an independent check of the splitting criterion on this
finite census.

## Orientation under graph automorphisms

Let an original graph automorphism induce permutations of the vertices and
edges with signs \(s_V,s_E\). Write \(r\) for the product of the signs
recording the reversals of directed edges. On oriented edge chains the
determinant is \(s_E r\). The boundary map takes these chains onto the
sum-zero space of vertex chains, where the determinant is \(s_V\).
The kernel is the cycle space, so on this space the determinant is
\(s_E r s_V\).

On the geometric side the two holomorphic blocks contribute the square
of the cycle determinant, which equals one. The topological Pfaffian
contributes one cycle determinant by congruence. Reordering the projective
edge differentials contributes \(s_E\), since the radial vector defining
the projective contraction is invariant. The signed geometric multiplier
therefore equals
\[
s_E(s_E r s_V)=r s_V.
\]
The code also reconstructs the six-by-six cycle action from its chord
columns, verifies all nineteen columns, and checks its determinant. The
permutation of the four external positions sends each paired color weight
to \(r s_V\) times the original one. This last equality is checked exactly
in every rank channel for every surviving assignment and every enumerated
automorphism. Thus every term in an orbit contributes the same product.
The original automorphism divisor remains in force.

The [result](2026-12-13-bare-orbits.json) includes the digest of a reproducible
stream. Each line contains the original graph index, its automorphism
order, and a list of triples. Each triple gives a representative permutation,
its orbit size, and the signed rank coefficients after source pairing.
Multiply the representative's geometric integral by the orbit size and the
rank polynomial and divide by the automorphism order once.

## Check on all three series-parallel graphs

The [ladder check](verify_20261213_ladders.py) uses the original chart
and graph orientation and a fresh rational point. It expands the full form
in a different slice, omitting the first resistance differential. For the
oriented cycle matrix \(C\), put
\(M=C\operatorname{diag}(t)C^{\mathsf T}\),
\(U=\det M\), and \(B=C^{\mathsf T}M^{-1}C\).
The twelve holomorphic rows are the cycle rows multiplied edgewise by the
two original current coordinates, in coordinate-major order. Denote this
matrix by \(\Psi\). For six columns \(J\) among indices 1 through 18,
write \(J^c\) for the remaining twelve in that slice. The density times
\(\sqrt U\) equals
\[
-\frac1{8t_0 U^2}
\sum_{|J|=6}(-1)^{\sum_{j\in J}j-21}
\det C_J\,\operatorname{haf}(B_{J,J})\,\det\Psi_{J^c}.
\]
Here the hafnian sums over the fifteen perfect pairings. Expanding the
three Pfaffian factors pairs the six chosen columns. The exterior signs
turn the six cycle-row assignments into the determinant of those columns.
The other sign is the permutation putting \(J\) first. This calculation
uses all complementary minors and no holomorphic pivot selection.
The [receipt](2026-12-13-ladder-review.json) records 729, 972 and 1,296
nonzero complementary determinants, respectively, on terms with nonzero
cycle minor. All three original signs and squared densities agree with the
[analytic formula](../../explore/five-d-cs-costello/order-six/ladders/README.md).
This is a pointwise check of that derivation.

After removal of the powers of \(\pi\), the radial factor is \(2/315\).
The common arm moment is \((2/5-2/7)(1/2-1/3)(2/5)\).
For the two shapes the remaining tail and endpoint products are
\((1/12)(3/8)\) and \((1/6)(-1/8)\), giving \(1/4200\) and
\(-1/6300\) for the complete arms. The two, two and one orbit
representatives reproduce the full alternating rank weights and each
individual graph contribution. Their combined detector value divided by
\((\epsilon\pi\nu)^3\) is
\[
-\frac{32}{17364375}
-\frac{11N^2}{104186250}
-\frac{N^4}{46305000}
-\frac{N^6}{185220000}.
\]

## Sharp physical period span at each insertion length

Fix one of the three graphs, balanced rational momenta, a nonnegative
word length, and any ordered sequence of holomorphic indices of that
length. Allow the original edges to vary, including repetitions. The
rational span of these geometric current moments is \(\mathbb Q\pi^3\)
if both external pair determinants are nonzero and is zero otherwise.

Indeed the [ladder density](../../explore/five-d-cs-costello/order-six/ladders/README.md)
contains the cube of both determinants, and every original current is a
polynomial in the integration coordinates. The zero case follows before
integration. In the nonzero case the beta formulas give the upper
inclusion. Each prescribed holomorphic index has a nonzero source entry
at some external vertex since the first two momenta are independent.
Choose such a vertex for each occurrence. Sum the corresponding original
outgoing currents, subtract the incoming currents and divide by that
source entry. Conservation makes the result exactly one. Expand the
product of these identities against the density. The nonzero bare
period is now a rational linear combination of words of the prescribed
length with precisely the prescribed indices, proving equality.

The [independent moment calculation](verify_20261213_current_words.py)
uses the original current polynomials. It integrates the second simplex
coordinate as a fraction of the available interval, evaluates the
resulting two one-dimensional beta integrals in succession and expands
the square tail weight directly on the product interval. All 228 first
words and six cubic words with a repeated edge agree with the archive.
The [receipt](2026-12-13-current-words.json) covers 8,655 distinct
shape and monomial pairs and 48 external polynomial conservation identities.

## Reproduction

From the repository root run

```sh
python notes/reviews/verify_20261213_bare_orbits.py
python notes/reviews/verify_20261213_ladders.py
python notes/reviews/verify_20261213_current_words.py
```

The first command also accepts `--emit /tmp/six-loop-orbits.jsonl`.
