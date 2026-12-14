# One label on six side graphs over number fields

[Exact arithmetic](2026-12-13-z5-side-fields.py) ·
[All 1,344 certificates](2026-12-13-z5-side-fields.json) ·
[Original chart checks](2026-12-13-z5-side.md)

Take any six of $82,83,84,94,95,96,144,170,185$.
Choose **any one common edge label** from 0 through 15.
At a common nonzero balanced charge $(a,b,c,-a-b-c)$ on sites
$8,9,10,11$ take the integrated first response on that edge in
each chosen graph. The five columns are the formal coefficients
of $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$. No bare rows are
supplied.

* The six responses have rank five over **every number field whose
  degree is not divisible by 15**. This includes all rational charges.
  Six is the sharp uniform minimum over this class of fields.
* Each of the $16\binom96=1344$ choices has exactly fifteen exceptional
  projective charges over an algebraic closure, all of rank four.
  Their fields arise from a single irreducible polynomial of degree
  fifteen for that choice. Its splitting group is $S_{15}$. The joint
  group is the full product of all 1,344 groups.
* Thus among all choices at most one loses rank at a given nonzero
  charge. The $20,160$ exceptional points are all distinct. Exactly
  14,534 are real. Even over the reals every choice of six fails
  somewhere. Every choice of seven works everywhere by taking
  two different six-subsets.

For the lower bound on the stated class of number fields, five
measurements yield a homogeneous determinant of degree five.
Restrict to any rational projective line. If this vanishes identically,
pick any point of the line. Otherwise a root is defined over an extension
of degree at most five. With charges restricted to the rationals,
[five integer mixtures](2026-12-13-z5-side-five.md) will suffice.

## Degree fifteen without elimination assumptions

For a fixed choice write $M$ for the $6\times5$ matrix with entries
linear in $a,b,c$. A defect is a common zero of its six maximal
minors. Clear denominators and common content on each original
response row before taking minors. Evaluate each determinant at
the 21 triples of nonnegative integers summing to five. The
inverse evaluation matrix on the degree-five monomials recovers
the coefficients, which are again divided by their content.

On the line $b=0$, these six quintics have invertible coefficient
matrix on the six monomials of degree five in $a,c$. This excludes
any exceptional point on that line. In the graded quotient by the
minors one can therefore replace every monomial of degree five
in $a,c$ by a linear combination with positive $b$-powers.
The degree-$d$ part for $d\ge5$ is spanned by the fifteen classes
$$
            b^{d-i-j}a^ic^j,\qquad i,j\ge0,\quad i+j\le4.
$$

They are independent. Give the minors alternating signs before
content removal. The columns of $M$ then give five linear relations
among them by expanding a determinant with a repeated column.
Since $M$ has rank five over the fraction field, all multiples of
these five relations by monomials of the same degree are linearly
independent over $\mathbb Q$. Hence the dimension of the degree-$d$
quotient is at least
$$
 \binom{d+2}{2}-6\binom{d-3}{2}+5\binom{d-4}{2}=15.
$$
Multiplication by $b$ is an isomorphism between successive degrees
from degree four on. In the chart $b=1$ the fifteen monomials
$a^ic^j$ with $i+j\le4$ are therefore a basis. Indeed any relation
there would homogenize to one in sufficiently high degree.
The calculation builds the matrix of multiplication by $a$ in
this basis, with rows recording the outputs. Only the five
degree-four rows require reduction.

## A real lower bound with arbitrary linear readings

In fact **any** six real linear readings with five channels have
a real projective defect, even if arbitrary mixtures are permitted.
Interpolate their matrix linearly with one of the verified matrices
below. At the verified end, the determinant of the top reduction
matrix is nonzero and the characteristic polynomial in the chart
$b=1$ has nonzero discriminant. The two nonvanishing tests hold
away from finitely many interpolation parameters, since the first is
polynomial and the second rational with powers of the first as
denominators. All dimension arguments above apply there. The
degree-fifteen characteristic polynomial has at least one real
root. Multiplication by $c$ commutes with multiplication by $a$
and hence preserves the real eigenline of any such root. It acts
on this line by a real scalar. Every minor evaluates to zero on
the two scalars and $b=1$, by applying its multiplication relation
to that line. Choose parameters converging to the prescribed
matrix, avoiding the finite exceptional set. Compactness of the
real projective plane and continuity of the minors give a limiting
defect. This proves sharpness at seven over the reals.

## Arithmetic and rank

Let $f$ be the characteristic polynomial of that matrix, scaled
to a primitive integer polynomial with positive leading coefficient.
At each recorded prime its reduction has full degree and is
squarefree. If $f$ were reducible there would be a factor of
degree between one and seven. Its degree would occur as a subset
sum of factor degrees at **every** recorded prime. The subset sums
computed in the receipt exclude every such degree. Since $f$ is
irreducible, the minimal polynomial equals the characteristic
polynomial, and the whole quotient is $\mathbb Q[a]/(f)$.
In particular every root determines exactly one value of $c$,
and yields a distinct projective point. No field with degree
indivisible by fifteen can contain any of these points.

At a matrix of rank at most three, every differential of a
five-row determinant would vanish, since all four-row minors
are zero. That is impossible in the chart of a reduced isolated
point. Explicitly, the ideal contains $f(a)$ with nonzero
derivative there. The rank is thus exactly four. Counts of real
points use Sturm remainders with only positive rescalings.

| Real exceptions | Six-graph and label choices |
|---:|---:|
| 3 | 2 |
| 5 | 18 |
| 7 | 135 |
| 9 | 302 |
| 11 | 469 |
| 13 | 327 |
| 15 | 91 |


Here is the cycle criterion used in the computation. At a prime $p$
where the leading coefficient is a unit and the reduction squarefree,
adjoin all the roots $\alpha_i$ to the localization of the integers
at $p$. This finite integral ring has a finite residue field over $p$,
since $1/p$ cannot be integral there. The reduced roots are distinct.
For independent variables $T_i$ and Galois group $G$ form
$$
 \prod_{\sigma\in G}
 \left(X-\sum_i T_i\alpha_{\sigma(i)}\right).
$$
Its coefficients are rational and integral at $p$. After reduction the
$p$-power automorphism on coefficients permutes the distinct linear
factors. Applying it to the identity factor yields an element of $G$
with exactly the permutation of the reduced roots by Frobenius.
The lengths are the degrees of the irreducible factors over the prime
field.

Thus a factor of degree 11 or 13 gives an element whose suitable power
is a cycle of that prime length. Indeed the other cycles occupy
at most four letters. The transitive group is primitive, since
a proper block system would have three or five blocks of size
five or three. An element of order 11 or 13 could neither move
the blocks nor move any points within a block. A second recorded
pattern has exactly one even cycle, of length two. Raising that
element to the least common multiple of the odd lengths gives
a transposition. The graph of all conjugates of this transposition
has components forming a block system. It must be connected,
so the transpositions generate $S_{15}$.

For each discriminant take its absolute value and divide out all
prime powers it shares with the others. This needs no factorization.
At each product-tree node propagate the product of all other
leaves modulo the product at the node. At a leaf with value $n$
let $g$ be the greatest common divisor with the outside product.
Repeatedly replace $n$ by $n/g$ and $g$ by the greatest common
divisor of that quotient with $g$ until $g=1$. Every remainder
is nonsquare. Hence the discriminant square classes are independent,
each witnessed by an odd valuation absent from the others.
The standard [sign-field argument](2026-12-13-cubic-fields.md#a-product-criterion)
now gives the direct product. In particular two splitting fields
intersect only in $\mathbb Q$, so no charge can be exceptional
in two choices.

The receipt lists labels in increasing order and six-sets in
lexicographic order for each label. Each entry gives the real
root count followed by the prime and cycle data. The polynomial
digest uses the label, the six graph indices and the primitive
integer coefficients in ascending degree.

~~~sh
python3 -B 2026-12-13-z5-side-fields.py | cmp - 2026-12-13-z5-side-fields.json
~~~
