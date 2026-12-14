# A direct sum check of all 410 insertion series

[Replay](2026-12-13-share-cones.py) · [Receipt](2026-12-13-share-cones.json) ·
[Generating spaces](../../explore/circuit-general/bulk3-angular/share-hilbert/README.md)

I checked the conversion from the unit-frame original slots to all
affine polynomials and the integer lift of the bare generators. The
unit jump supplies one, and the four inverse rows apply at each
chosen resistance vector before taking spans. The omitted-edge
rescaling contributes just the pivot length. After clearing the fifth
power of the Kirchhoff polynomial the sampled determinant is integral
by the primitive Kirchhoff denominator and the projective cofactor
formula. The complex unit-circle bound of three per mean-current
component then gives the stated $2^{151}$ coefficient bound. This
suffices for all six-prime checks of the column relations.

Starting with the [integer rows](../../explore/circuit-general/bulk3-angular/share-hilbert/bases.jsonl.gz)
I independently calculated the series with a different proof of
completeness. I used no critical-pair enumeration. In particular the
test compares every graph before adding the series.

## Polynomial cones

Use the smallest monomial in lexicographic order of exponents
$(w,s_3,s_2,s_1,s_0)$ as the leading term within a fixed degree.
Start with the 48,752 degree-eleven polynomials. Eliminate all
their products with the five variables by ordinary integer row
operations and primitive rescaling. Among the 98,833 independent
rows of degree twelve, eleven have a leading monomial beyond the
shifts of the degree-eleven leading monomials. Adjoin their full
polynomials. This leaves the homogeneous ideal unchanged.

For each graph, partition the multiples of the resulting leading
monomials into disjoint sets $x^a\mathbf Q[x_j:j\in F]$ at the
monomial level. Here $x$ is the ordered five-variable list and
$F$ the free coordinates of the set. Process coordinates from left
to right. Keep just the candidate divisors fitting the prefix.
If one has zero remaining exponents, take the full suffix free.
Otherwise split on the next exponent up to the largest candidate
exponent there. Give the top branch all larger exponents as well
and declare that coordinate free on the branch. Discard empty
branches. This construction partitions the required monomials
because beyond the last split the list of eligible divisors cannot
change.

At each base $a$ choose the multiple $f_a$ of one input polynomial
whose leading monomial is $x^a$. Consider the direct sum of
$f_a\mathbf Q[x_j:j\in F]$. Its displayed monomial multiples are
independent by disjoint leading supports. It contains every input
generator because the distinct input leading monomials are minimal
under divisibility. To check that the sum is the ideal, for every
fixed coordinate $i$ of a leaf reduce $x_i f_a$ by leading terms of
the displayed sum. The unique cone containing the current leading
monomial determines the shifted reducer. Only scalar multiples and
exact subtractions are used. When the chosen input polynomial agrees
on both leaves, a single shift already gives equality.

Here is why these finite tests suffice. At a given total degree take
an arbitrary monomial multiple of an $f_a$. Induct on its leading
monomial in decreasing lexicographic order and, at equal monomial,
on the leaf base in decreasing order. If the multiplier includes
a fixed coordinate $i$, use the checked expression for $x_i f_a$.
After restoring the other factors, all terms except the first have
strictly larger leading monomials. The first uses a strictly larger
leaf base, since incrementing the fixed coordinate passes to the
next branch at that position. The prefix up to that position was
unchanged. Both inductions terminate in each finite degree. If the
multiplier uses free coordinates only, the term already belongs
to the sum. This proves closure at every degree.

The 178,467 leaves have 631,038 fixed-coordinate tests, with
1,464,477 elimination steps beyond the automatic equal shifts.
Each leaf contributes $z^{|a|-11}/(1-z)^{|F|}$. All 410 series
agree with the separate leading-ideal calculation. The sum is
$$
 \frac{48752-144927z+162953z^2-81696z^3+15326z^4+2z^5}{(1-z)^5}.
$$
This concerns polynomials before integration. It gives no dimension
claim for numerical periods after length integration.

~~~sh
python3 -B 2026-12-13-share-cones.py | cmp - 2026-12-13-share-cones.json
~~~
