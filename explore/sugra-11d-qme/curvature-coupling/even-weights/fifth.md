# No mass-five tangent deformation on the flat vacuum

In the [engineering grading](engineering.md) there is no even,
translation-invariant, \(SU(5)\)-invariant tree cohomology of
residual charge zero and mass dimension **five**. This is for the
full component complex, at nonzero cubic coupling and also for formal
series in it. In particular if a cubic root of the loop parameter
is available with mass dimension \(-3\), it gives no independent
infinitesimal change before the [mass-eight class](engineering.md).
Indeed the common gravitational coefficient has dimension \(-9\)
and after stripping it the tree density has dimension two. A
term linear in the root must therefore have dimension five after
stripping that root too. This determines the tangent class. It
does not fix a nonlinear change of fields or a convention for
the second-order coefficient after such a change.

## The five exterior types

Use the [component resolution](engineering.md#reduction-of-arbitrary-components)
including field-independent constants before the Cartan changes,
as in [the smooth calculation](components.md#2-replacing-the-entire-cocycle-before-forming-brackets).
In the original resolution one can always choose lifts in
positive field arity and discard constants on returning. No
field-independent term contributes at positive mass and charge
zero in the exterior resolution, since each exterior generator
has strictly negative charge.

Write \(l,r,t\) for the counts of holomorphic, antiholomorphic
and real exterior generators. The bottom holomorphic cochain
before insertion has ordinary degree \(D\), potential count \(w\)
and character \(\det^{-k}\). Its holomorphic derivative count is
\(h=5k+D-2w\). The tests are
\[
 2h-D-w+l+r+t=10,\qquad
 5(D+w-2k)-7l-3r-5t=0,\qquad
 3(D-l)=5+r+2t .
\]
Invariance of the exterior factor requires \(l=r\) or
\(\{l,r\}=\{0,5\}\). These give all rows below. Use the strict
absolute quotient on the first four rows. Keep the unrestricted
potential and vector fields on the last row until returning to an
integrated density.

| \((l,r,t)\) | \(D\) | \(k\) |
|---|---:|---:|
| \((1,1,0)\) | 3 | \((w+1)/2\) |
| \((4,4,0)\) | 7 | \((w-1)/2\) |
| \((2,2,1)\) | 5 | \(w/2\) |
| \((0,5,1)\) | 4 | \(w/2\) |
| \((5,5,1)\) | 9 | \((w-2)/2\) |

For the first four rows filter by potential count, then by the
count \(b\) of scalar potentials. A positive count \(w\) requires
at least five vector letters by the
[marked momentum calculation](engineering.md#positive-potential-counts-on-the-first-four-rows).
It leaves all five translations and an undifferentiated marked
slot. Thus \(D-w-b\ge5\), leaving just \((D,w,k)=(7,1,0)\).
After the translation volume there is at most one vector jet
and at most one covector polarization. Scale the common kernel
of the remaining momentum by a single parameter. Its dimension
is at least four. The required residual character \(\det^{-1}\)
would have a pole of order at least four, while the covector
allows at most one. The pure transverse jets used here span by
the linear divisibility test in the marked momentum calculation.
This excludes all positive counts on those four rows.

At count zero, only the exponent-zero vector groups in ordinary
degrees four and five can contribute. Use the filtration of
[the vector calculation](engineering.md#vector-cohomology-at-degree-eight)
by the number of non-linear-frame slots. Its horizontal invariants
are products of traces of powers of
\(A^i_j=X^a(0)\partial_a\partial_jX^i(0)\) and the scalar linear
cohomology uses odd traces of \(\theta^i_j=-\partial_jX^i(0)\)
starting with the third power. In particular lower horizontal
degrees one, two and three vanish. The only candidates are
\(\operatorname{tr}A^2\) in degree four and
\(\operatorname{tr}\theta^5\) in degree five.

For \(j=2,3\) the transgressions
\[
 T_j=j\int_0^1\operatorname{tr}
 \left(\theta (uA+(u^2-u)\theta^2)^{j-1}\right)\,du
\]
satisfy \(QT_j=\operatorname{tr} A^j\) and start respectively
with \(-\operatorname{tr}\theta^3/3\) and
\(\operatorname{tr}\theta^5/10\). The first kills the degree-four
candidate. The second has nonzero image at horizontal degree
six. Indeed evaluate \(\operatorname{tr}A^j\) on the \(j\)
ordered translations followed by the fields
\(z_i^2\partial_{i+1}/2\) for \(i=1,\ldots,j\), cycling the last
index back to one. The only surviving permutations are the \(j\)
cyclic rotations of the matched pairs with trace order fixed,
giving \((-1)^{j(j-1)/2}j\), hence \(-2,-3\).
There is no earlier incoming differential at the horizontal
six-slot target, since a degree-five source with positive
horizontal degree would have to contain a scalar linear
degree-one factor or use an absent horizontal degree. Thus the
degree-five candidate also dies.

## The full-wedge row

The five holomorphic insertions reduce the bottom degree from
nine to four. Appending and undoing the six remaining exterior
generators takes the full wedge. As in the
[mass-eight calculation](engineering.md#identifying-the-surviving-line)
this identifies the summand inside integrated cohomology.
Insertion of five **constant** vectors does not change \(h\).
It therefore increases \(k\) by one, since \(D\) decreases by
five in \(h=5k+D-2w\). At degree four the possible triples of
potential count, integrated exponent and derivative number are
\[
            (0,0,4),\qquad(2,1,5),\qquad(4,2,6).
\]
In strict restriction the first space is zero by the
[alternating row character](../../../../notes/reviews/2026-12-13-even-current.md#strict-vector-ranks).
The kernel of strict restriction at count zero is acyclic at
this arity by the same calculation. Remove that term with a
full tree boundary. The second term is now closed under the
count-preserving differential. On strict fields the only two
possible symbols give the two outgoing rows \((0,2),(-1,-1)\)
of the [degree-four test](README.md#the-opposite-terms-of-small-degree).
Their determinant is two, so the strict term is zero.

For the last triple all four strict slots are the commuting
potential one-form. Use momenta \(p_i\) of sum zero and covector
polarizations \(a_i\). All ten indices are lower. Each of the two
volume contractions needs at least two polarizations, as the
momenta span at most three dimensions. Hence each uses exactly
two. Every triple of distinct momenta gives the same exterior
product up to sign. Thus every symbol is a sum of products of the
form
\[
 \det(p_1,p_2,p_3,a_i,a_j)
 \det(p_1,p_2,p_3,a_k,a_l)
\]
with four distinct labels. Each product has zero symmetric part
by swapping \(i,j\). Both momentum triples acquire the same sign
and the first pair of polarizations reverses. This proves vanishing
even without imposing exact one-form shifts. The
[positive-count kernel homotopy](../density.md#the-kernel-of-restriction)
removes the discarded density terms, applying full tree
boundaries in increasing potential count. This proves the
vanishing without division by the coupling.

The [integer check](fifth.py) enumerates the grading rows and
tests the two transgressions and four-form symmetrization by
signed permutations. In [the output](fifth.json) the exponent
in the full-wedge row is taken after the five holomorphic insertions.

~~~sh
python3 -B fifth.py | cmp - fifth.json
~~~
