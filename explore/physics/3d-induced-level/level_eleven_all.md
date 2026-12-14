# The first neutral discrepancy holds for every real unequal-square pair

Take the [spin-eleven comparison](level_eleven.md) with **arbitrary**
nonzero real charges $u,v$ such that $u^2\ne v^2$. Then its full
formula (1) holds. At spin eleven, before adjoining $c_0$,
the difference of the final zero-level quantum polynomial and
the classical nonzero-level polynomial is
$$
                         -x^3(1+x).
$$
The absolute difference is $-x^3(1+x)^2$. Equality holds through
spin ten by the [preceding result](level_ten.md). No assertion
is made about equality or the sign of the difference at higher
spins.

## Polynomial rank certificate

The [replay](level_eleven_all.py) uses the matrices on the
quotient by total derivatives from [the fixed-charge
calculation](level_eleven.md#quotient-by-the-preceding-spin).
They have polynomial entries over the rationals in $b=v/u$.
The quotient basis and the straightening of leading derivatives
use only rational coefficients independent of $b$.
Use the following matrices.

* All nonzero-level matter matrices out of degrees at least
  three and all zero-level classical matrices out of those
  degrees, separately by count.
* The two-count matrices from counts three to one and four
  to two, and the three-count matrix with counts five, three
  and one.

For each matrix take a nonzero column and a nonzero pivot $p$
on it. If another column has entry $q$ there, replace that column
by $p/\gcd(p,q)$ times itself minus $q/\gcd(p,q)$ times the
pivot column. Divide out common polynomial contents of columns
and rescale by nonzero rational constants. Remove the pivot
column and repeat until all remaining columns vanish.
Record every nonconstant pivot and every nonconstant content
divided out. Let $h$ be their monic least common multiple.
The pivot count gives the exact rank over the rational function
field, and at every specialization where $h\ne0$. Indeed every
column operation is then invertible before removing the pivot
column, whose nonzero pivot is the only remaining entry in its
row.

For the three-count matrix repeat with the source columns in
reverse order. Use the greatest common divisor of the two
recorded polynomials as $h$, since either elimination certifies
the rank outside its own exceptional roots.

Each individual rank is unchanged by $b\mapsto1/b$. Exchanging
species is an isomorphism on the full spin spaces commuting
with total differentiation, so induces an invertible map also
in the chosen quotient bases. The common rescaling of charges
by $b$ multiplies the classical matter operator by $b^2$ and
each order $j=0,2,4$ of the other matrices by $b^{1+j}$.
On a mixed block this last factor is the product of $b^a$
on a source of count $a$ and $b^{1-c}$ on a target of count
$c=a-j$. Thus the rescaling amounts to invertible row and
column multiplications.

Consequently for $b\ne0$ it suffices to check the roots of
$$
               \gcd\big(h(b), b^{\deg h}h(1/b)\big).
$$
The [receipt](level_eleven_all.json) records these polynomials
and the specialized ranks. The replay factors each over the
rationals. All factors of degree greater than one are quadratics
of strictly negative discriminant. For every admissible remaining
linear factor the rank is recomputed directly at the rational
root or its reciprocal by clearing denominators in the original
matrix.

## Applying the ranks

All these ranks coincide with the corresponding fixed-charge
entries. In particular the nonzero-level matter ranks are
$141,22,0$, the two-count ranks are $524,720$, and the odd
three-count rank is $863$. The other two-count matrices in
the fixed-charge test need no new elimination. At count five
the two-loop image has zero target in classical cohomology.
At count six the full two-loop rank is one by the
[degree-three calculation](pure_three_resonance.md), including
the two negative double-charge ratios.

The transgression and spin comparison in the
[fixed-charge proof](level_eleven.md#the-two-loop-and-fourth-order-images)
therefore apply unchanged. In particular the fourth-order rank
from count five to one is one. The zero-level quantum dimensions
in degrees three and four are $127,2$, while the nonzero-level
classical ones are $128,3$.

~~~sh
python3 -B level_eleven_all.py | cmp - level_eleven_all.json
~~~

## A finite check of the full count-six image

One can also avoid using the all-spin degree-three calculation.
The [small replay](level_eleven_poles.py) uses **full** spin eleven
on the [double-pole complex](pure_bound.md#localizing-the-two-scalar-constants),
without dividing by derivatives. There the map to ordinary
cohomology is an isomorphism in degree three at count six and
injective in degree four at count four. It intertwines $Q_2$.
Thus the following finite rank difference gives the actual
ordinary image rank.

Use all Laurent monomials having both scalar constants with
strictly negative exponents, determined by flavour neutrality
from the other letters. At count $a$ there is one odd letter
and the sum of derivative orders is $11-a$. With a ghost there
are $a$ letters $B$, with a partner there are $a-1$.
The ghost order is positive. Use the ordinary operators,
throwing away outputs that lose either pole. To differentiate
a pole in the two-loop fan, adjoin one dummy constant of that
species, keep the terms consuming it and multiply by its
original negative exponent. No term consumes two scalars.

The counts six and four have $68$ and $535$ inputs, with
classical ranks $23,297$. The coupled two-count rank is $321$,
giving $321-23-297=1$. At count eight there are only three
one-odd-letter words and the classical map from the five
even words has rank three. Above count eight no such odd word
fits. This also verifies the absence of later images into
count four. The [polynomial receipt](level_eleven_poles.json)
has reciprocal factors only at $b=\pm1$, outside the stated
range.

~~~sh
python3 -B level_eleven_poles.py | cmp - level_eleven_poles.json
~~~
