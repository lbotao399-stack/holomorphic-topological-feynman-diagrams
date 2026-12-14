# Direct squares and simultaneous pairs on twenty-one graphs

[Production tables](../../explore/circuit-general/bulk3-angular/first_last.md) · [All pairs](../../explore/circuit-general/bulk3-angular/pair_twenty_one.md) · [Independent checks](2026-12-14-z5-twenty-one.py) · [Ranks and signs](2026-12-14-z5-twenty-one.json)

## The four additional squares

I checked the [first tensors](2026-12-14-z5-last.md) and the
[reflected charts](2026-12-14-z5-reflection.md). The
[direct square replay](2026-12-14-z5-196.py) uses the
original signed current substitutions, both angular evaluations
and the real Euler test. Here are the counts after collecting
the star integrals. The last two columns are independent
[recovery minors](2026-12-13-z5-extra.md#a-general-polynomial-criterion)
modulo 1009 at orders three and eleven.

| Graph | Slot | Grounded solves | Scalar rows | Plane rows | Order 3 | Order 11 |
|---|---|---:|---:|---:|---:|---:|
| [109](2026-12-14-z5-109.json) | 00 | 31,850 | 319,038 | 10,264 | 464 | 986 |
| [152](2026-12-14-z5-152.json) | 11 | 6,370 | 1,409,680 | 35,979 | 340 | 36 |
| [154](2026-12-14-z5-154.json) | 11 | 31,850 | 649,826 | 15,531 | 752 | 453 |
| [196](2026-12-14-z5-196.json) | 00 | 6,370 | 1,015,666 | 26,066 | 647 | 629 |

The four independent reverse-label bases give respectively
eight, four, six and four real exceptional points. All four
direct squares lift every embedding of the corresponding
degree-ten exceptional field. For 109 the new basis of
injections uses the first and third original injections and
the difference of the second and third. The square term has
variable $a^2$ and the other quadratic terms carry $b+c$.
For 152 and 154 the analogous pair of independent coordinates
is $(a+b,c)$, and for 196 it is $(a,b)$.

I verified the direct weight extension separately. On each
of the four listed five-label sets evaluate all linear
multiples of the quartic minors on the degree-five triangular
lattice with first coordinate one, modulo 65537. The
evaluation is invertible on quintics by successive finite
differences, since $5!$ is a unit. These columns have rank
eleven. Four independent linear syzygies from the four
coefficient columns also bound the rational rank by eleven.
Adjoining the ten cubic minors of the first three channels,
multiplied by the square of the first variable, gives rank
21. In particular those cubics supply the full ten-dimensional
quotient. The direct row vanishes on the corresponding dipole
modulo the supplied bare value. Thus the previous degree-26
argument applies to each additional graph. The common beta
mean $3/8$ at $k=3r,N=8r$ is valid throughout.

## Exceptional fields and support

I applied the [quotient multiplication check](2026-12-14-z5-pair-orbits.md)
using the actual rows on all 210 pairs. The graph 82 quotient
splits as a rational factor and a nonic. The other twenty
single quotients have degree ten. All 210 pair quotients
have degree nine. The three Frobenius tests were taken on
the independent multiplication polynomials. Quadratic
characters at primes from 1000003 through 1003019 give rank
231 on the discriminants. Thus the symmetric field factors
are independent even for the nonic from 82 against the other
nonics. A shared defective pair would put a degree-nine
charge in two independent fields. The rational exceptional
charge on 82 cannot cause such a coincidence. Conversely
the real-root count on each field is positive, so disjoint
prescribed failures are attained by choosing one point per
orbit and using generic rational charges elsewhere. The
counts of pairs with one, three, five, seven and nine real
points are $16,62,50,44,38$, giving 1,102 real points.

The independent simplex tests modulo 1000000009 give
3,780 full ranks, covering all the stated unequal budgets
in both orders, the common four-label test and the surviving
padded set. Direct component separation rules out every
seven-set. Among the eight-sets only
$\{1,4,5,10,12,13,14,15\}$ remains. This calculation
uses the five formal period channels, so it needs no
independence assumption on numerical zeta values.

Run from this directory. Omit `--reuse` to repeat the
original and angular substitutions instead of verifying
their saved checkpoints and hashes.

~~~sh
for i in 109 152 154 196
do
  OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-14-z5-196.py "$archive" "$i" --reuse | cmp - "2026-12-14-z5-$i.json"
done
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-14-z5-twenty-one.py | cmp - 2026-12-14-z5-twenty-one.json
~~~
