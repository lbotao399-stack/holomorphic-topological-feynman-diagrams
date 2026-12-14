# One matrix of sharp current measurements for nine degree-ten orbits

The [integer matrix](inert.json) has eight rows and sixteen columns.
Multiply it into the original oriented edge readings, in historical
edge order. The *same* matrix works separately on each of
76, 90, 95, 96, 127, 144, 149, 156 and 157. These are the
[earlier irreducible orbits](one_square.md) and the
[next three](z5_end.md). A charge is
$(a,b,c,-a-b-c)$ on vertices $8,9,10,11$, with $(a,b,c)\ne0$.

The first rows give the following sharp thresholds. Measurements have
rational coefficients fixed independently of the charge. First rank
means the rank of the coefficient rows on
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.
At the ten geometric defects the full first rank is four. Elsewhere it
is five.

| Initial rows | Task |
|---:|---|
| 4 | Full first rank given the bare row, over every odd-degree number field |
| 5 | Full first rank without the bare row, over every number field of degree indivisible by five |
| 5 | Full first rank given the bare row, in every complex direction |
| 7 | Full first rank without the bare row in every real or every complex direction |
| 8 | Linear recovery of all sixteen pointwise currents in every direction and consequently all ordered words |

Each bound is necessary even for a single graph. The last statement
concerns recovery with no additional constant reading, with coefficients
allowed to depend on the charge but independent of the resistances.

## The current basis

Put the nonzero bare row $K$ last in a channel basis, using the four
other coordinate rows after the rational coordinate. Thus a row with
coordinates $x_j$, numbered from zero, has final coefficient
$\ell=x_0/K_0$ and four other coefficients $x_j-\ell K_j$ for $j>0$.
For $v=(a,b,c)^{\mathsf T}$ we have the eight-row basis
$$
             \begin{pmatrix} A(v)&0\\ 0&v\end{pmatrix}.
$$
Here $A$ has five rows of four ternary linear forms. Its rows are
obtained by cancelling $\ell K$ in five independent currents, then
clearing content. The last three rows are supplied by the three
incidences at $8,9,10$. The [replay](inert.py) checks rank eight
on the flattened coefficients, reconstructs the original readings and
checks the reverse map. The maximal minors of $A$ vanish exactly on
the degree-ten orbit. In particular that orbit avoids every rational
line, since one point on such a line puts all its conjugates there,
whereas in the chart $b=1$ their third coordinate is a polynomial
of degree strictly between one and ten in their first coordinate.

## Constructing the first four and five rows

For each graph choose two distinct primes of good reduction, also
disjoint across graphs, with the degree-ten polynomial irreducible
modulo each prime. All primes and residue computations are in the
receipt. Existence here is by explicit tests. In the extension field
the ten projective points are cyclically permuted by Frobenius.

At the first prime, take the conic through the five even positions
of this cycle. Its five conditions have rank five. Normalize one
coefficient to one. Its conjugate passes through the five odd positions.
Their product is a quartic over the prime field. Solve for it as a
constant linear combination of the five maximal minors of $A$.
In order of omitted row, multiply the five coefficients by alternating
signs to obtain a kernel vector $k$. For any nonzero $k_i$, the
four rows $k_i e_j-k_j e_i$ for $j\ne i$ give this determinant up
to scalar by expansion in minors. Here $e_j$ denotes a coordinate
row of length five. Applying these combinations to the first five
basis rows gives the required four measurements modulo the prime.

The product has no projective zeros even over any odd-degree extension
of the residue field. A zero there would lie on **both** conics, since
the odd power of Frobenius interchanges them. After a cyclic coordinate
change and substituting $X=U-kY$, write the two conics as
$A Y^2+B Y+C$ and $D Y^2+E Y+F$, with coefficients homogeneous
in $U,Z$ of degrees zero, one and two. The replay requires $A\ne0$.
A common point would have $(U,Z)\ne(0,0)$ and
$$
 (AF-CD)^2-(AE-BD)(BF-CE)=0.
$$
Indeed this is the determinant of the four multiples of the two
quadratics by $1,Y$ in the cubic basis. It is invariant under
interchanging the quadratics and thus defined over the prime field.
The replay checks its degree-four coefficients by interpolation and
rules out every rational projective root. Its factors have degrees
four or two, which excludes a root over any odd-degree extension.

At the second prime, join opposite points of the ten-cycle. The five
resulting lines are conjugate. The replay exhibits three independent
linear equations among the lines. Their product, meaning the product
of all five line equations, is a quintic over the prime field. Any
zero over a field of degree indivisible by five would lie on all
five lines by Frobenius, impossible by independence. Solve for this
quintic as a combination of the five maximal minors with *linear*
coefficients. In omitted-row order with alternating signs these are
the five entries of a last column added to $A$. Each is an available
linear combination of the three incidence rows.

Translate each modular choice to the sixteen original edges. Lift
the first four or five rows as prescribed at each prime by the Chinese
remainder theorem. The replay recomputes both actual determinants
of the lifted matrix up to a nonzero factor. For degree $d$ the tests
at $(1,i,j)$ for $i,j\ge0$ and $i+j\le d$ suffice by successive
interpolation on $i=0,1,\ldots,d$ and division by the corresponding
linear factors. All the primes exceed five.

For a number field of degree indivisible by $r$, where $r$ is two
or five, there is a prime above the chosen prime with residue degree
indivisible by $r$. Otherwise the sum of ramification indices times
residue degrees would be divisible by $r$. See
[Sutherland, Number Theory I, Theorem 5.43](https://math.mit.edu/classes/18.785/2025/LectureNotes5.pdf).
Divide a representative charge by a coordinate of minimal valuation
at that prime. A determinant zero would now give a nonzero projective
residue zero, excluded above. The sharp lower bounds four with the
bare row and five without it follow by counting rows at a rational
direction. The first five chosen rows also span all five rows of $A$
modulo the bare line, by a nonzero determinant at the second prime.
Thus with the bare row they work even at geometric defects.

## Seven rows and the real obstruction

For the first seven mixtures take their coefficient matrix in the
eight-row basis. Its kernel is generated by $(u,w)$ with five and
three coordinates respectively. The replay verifies
$\det[A(w)\ u]\ne0$ by reduction at one further prime. Consequently
$w\ne0$. At any direction where rank dropped, this kernel vector
would occur in the column space of the displayed eight-row basis
evaluated at $v$. This forces $v$ proportional to $w$ and $u$ in the
column space of $A(w)$, a contradiction.

Six rational rows cannot work even over the reals. If their
coefficients on the first five basis rows have rank at most four,
keep at most four independent rows there. To reach rank five one
needs a nonzero constant row at every direction. When the rank is
four the two remaining linear forms in $v$ have a common nonzero
rational zero, and smaller rank never suffices. Otherwise there are
five independent rows and one remaining scalar linear form after
elimination. On its rational zero line, or any rational line if the
form vanishes identically, the other five rows have an odd homogeneous
determinant. Its restriction to the real unit circle in that plane has
a zero by sign reversal. Every point there needs rank five because
the defect orbit avoids every rational line. The same argument on
the full real unit sphere, using that the complement of finitely many
points is connected, applies to odd determinants generally. For four
rows *with* the bare row the determinant is quartic. Over the complex
numbers its restriction to a rational line always has a zero, proving
the indicated complex lower bound of five.

## Eight rows and pointwise recovery

All linear combinations of electrical currents, as functions of the
charge and resistances, span at most eight dimensions by conservation.
Indeed choose the five cotree currents, then every tree current is
determined by them and the three injections. The integrated rank-eight
test proves equality and the first eight measurements give a basis.
In particular one may apply the same inverse independently at each
slot of a word. This transfers all the ordered spans from length two.

For sharpness even allowing the inverse to depend on the charge, fix
a nonzero direction. The affine span of pointwise currents is the
whole five-dimensional solution set of the incidence equations. To
see this, choose a source with nonzero injection. The receipt gives
five independent oriented cycles through that source, and verifies
that deleting it leaves a connected graph. For each cycle extend it
by a forest attaching the other vertices to the cycle away from the
chosen source. Such a forest is obtained by growing from all other
cycle vertices in the connected deletion. Remove either of the two
cycle edges at the chosen source. The two resulting tree currents
differ by a nonzero circulation around the cycle, since the sole
remaining source edge carries the prescribed nonzero injection.
Tree currents are limits of electrical currents as all off-tree
conductances go to zero, by invertibility of the grounded tree
Laplacian. The five differences therefore span the circulation space.

Pointwise recovery needs five independent coefficients on the
circulations. After eliminating those columns one also needs a
nonzero constant at every direction, since the original readings
generate the injections. With at most seven rows the remaining two
linear forms have a common nonzero rational zero. At this direction
the preceding affine-span argument rules out recovery. This proves
sharpness without assuming that the recovery coefficients are fixed.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B inert.py | cmp - inert.json
~~~
