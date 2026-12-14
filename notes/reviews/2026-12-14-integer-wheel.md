# Core 41, an independent angular check

I checked [the integer-wheel proof](../../explore/five-d-cs-costello/order-six/paired-extra/integer_wheel.md)
and the column weights. On all eight candidate labels at weight
$-56$ the [script](2026-12-14-integer-wheel.py) performs two checks
from the original nineteen-segment coframe. It takes each leading
part before setting the fifteen core lengths to the indicated
positive integers, keeping all four fraction variables for the
simplex integration. Only the two words of 303 survive in both
checks. Their sum with the detector weights gives the displayed
polynomial factorization at both points. These are point tests
of the coefficient extraction. I checked the full polynomial
division by reading the separate symbolic proof and its code.

Independently expanding the factorization gives 190 terms. The
beta factors for $0,1,2,5$ and reflection of vertex 2 combine
as in the note. In particular the completed powers at 2 are
$1,13/2,1,13/2$, so the ratio of gamma products is one.
The three pre-merge powers from the first star are
$3/2+j,3/2+k,5/2+l$. The other three gamma factors of the
merges are $\Gamma(1),\Gamma(1),\Gamma(r)$ in the notation there.
This suffices to form the scalar normalization directly, since
the beta denominators cancel. The number of half-integer arguments
remaining in the numerator equals the number on the rim.
The overall $\pi^{-2}$ after the first fusion therefore removes
the common first $\pi^2$ in the angular value.

For each of the nineteen resulting profiles and six star terms
I used [ordered radial chambers](2026-12-14-wheels.md). There
are 276,672 ordered summands, including the shifts through
$H=3$. The [receipt](2026-12-14-integer-wheel.json) reproduces
all 114 wheel values and both nonzero final coefficients.
The finite gap test applies separately, whereas the large-degree
bound must keep the angular moves together. The iterated difference
estimate follows because the two-sided second difference is an
average against $1-|t|$ of the second derivative at $s+t$.
The antisymmetric difference is an integral of the first derivative
with an extra $1/s$ prefactor, and every further derivative of this
prefactor costs another inverse power. The translated radial factor
minus two is bounded by $V^2e^V$, costing two inverse powers by the
exponential bound. Thus every iteration gains two powers, and
$\sum D_i+H=7-r\ge5$ yields absolute summability after grouping.

~~~sh
python3 -B 2026-12-14-integer-wheel.py | cmp - 2026-12-14-integer-wheel.json
~~~
