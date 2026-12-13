# Several auxiliary systems and an independent divergence

This extends the [two-variable calculation](README.md) to the 12-edge
chart. The coordinates, normalization, strict cuts and lower-power
identity are the same. The new ingredient is the divergence in the
isolated variable, which changes the spectator powers while keeping
the linked pair fixed.

## Independent identity

Write $T$ for the isolated variable and $A_j$ for anchor $j$.
With $a,b,h$ fixed abbreviate the integral in the original position
measure by $I(c,d)$. Put anchor $l$ at infinity and integrate the
divergence of $T-A_j$ times the integrand. The squared distance identity
$$
 2(T-A_j)\cdot(T-A_i)
 = |T-A_j|^2 + |T-A_i|^2 - |A_i-A_j|^2
$$
gives the constant coefficient
$16-2c_j-\sum_{i\ne j,l}c_i=c_l-c_j$.
Writing $e_i$ and $e_{ij}$ for unit shifts in a power or a pair power,
restoring the omitted powers gives
$$
\begin{aligned}
0={}&(c_l-c_j) I(c,d)\\
&+\sum_{i\ne j,l} c_i I(c+e_i-e_l,d+e_{jl}-e_{ij})\\
&-\sum_{i\ne j,l} c_i I(c+e_i-e_j,d+e_{jl}-e_{il}).
\end{aligned}
$$
The sign of the second line comes from the last squared distance. Each
shift preserves all seven incident sums. In particular the power $d_{jl}$
must increase in both shifted terms. For fixed distinct anchors the flux
at anchor $i\ne j,l$ is bounded by a constant times $r^{15-2c_i}$, at
$j$ by a constant times $r^{16-2c_j}$ and at infinity by a constant
times $r^{2c_l-16}$. Each vanishes in its limit. After dropping terms
of zero coefficient, the start and every resulting integral must
pass the strict cuts. Absolute convergence then permits integration
over the remaining variables.

As an independent sign and shift check, place the other two finite
anchors at a unit vector and $z$, set $A_j=0$ and write
$A=|z|^2$, $B=|1-z|^2$, $D=(1-A-B)^2-4AB$. Multiply the three-point
integrals by $A^7 B^7 D^6$. The ratio of direct powers contributes
one on the third line, and respectively one and $A$ for the two
terms on the second line. [The check](spectator_test.py) evaluates
all three-point polynomials in the two distances, their logarithms
and the unit triangle using the [single-loop formula](../../three-stars/star.py).
All [286 identities](spectator_test.json) vanish coefficient by
coefficient, including those with zero or negative charges. Indeed
$c_j,c_l\le7$ and the other two powers are at most six since any
nonzero one must allow a unit increase. The sum 16 bounds each power
below by $-5$. The test enumerates this entire set before exterior
triangle restrictions.

## Exact elimination

At fixed $h=1$ the label $(n,d)$ determines $c$ through
$c_i=16-n_i-\sum_{j\ne i}d_{ij}$. The [algorithm](cascade.py)
keeps **both** $n$ and $d$ in each label. In particular the new
identity can have a shifted $d$ identical to a daughter of an
auxiliary $h=2$ relation while the two $n$ differ.

1. Apply the ordinary divergence in the linked pair in descending
   $h$. Check every rational combination on all of its original rows.
   Only the $h=1$ systems may leave interior coefficients.
2. For each of those systems first try one pair at a time in the
   auxiliary construction of the [first calculation](README.md).
   In a positive block, subtract the pivot rows of each active
   $h=1$ system from the $h=1$ part of the auxiliary equations,
   leaving only their coefficients on the free coordinates. Solve
   simultaneously for these coordinates and every auxiliary interior
   coordinate. This is a way to find the multipliers.
3. Restore the full, original auxiliary rows with these multipliers.
   Require their $h=2$ interior sum to vanish identically. Subtract
   the resulting $h=1$ rows from the requested input. For every
   active $h=1$ label, solve the ordinary system again and require
   exact equality in every original coordinate. Collect all emitted
   boundary terms and queue only strictly earlier interior labels.
   The auxiliary starts are subject to the full exterior cuts,
   including the spectator triple test at the increased direct power.
4. Transfer any uneliminated coefficients to a second pass. If
   single pairs fail, combine all admissible auxiliary pairs, sharing
   columns of equal labels. If this fails, also include the displayed
   spectator identity. The same original-row check applies throughout.
   A final pass gives priority to the incoming unresolved labels, with
   all other active labels still retained. Require zero final remainder.

The negative sector uses the [original signed solve](blocks.py).
For positive sectors the first pass takes the largest lexicographic
key $(\sum d_{ij}^2,\text{stage}(n),-\sum n_i^2)$ first, with stage
from [the order list](order.json) and default $-1$. The second pass
prepends the negatives of the increasingly sorted spectator powers.
The third prepends the indicator of an incoming unresolved label to
this second key. Within each pass every queued interior term has a
strictly smaller key, verified by the program. The order only selects
row combinations. It does not supply any equality between periods.

The terminal stream contains separate batches from descending $h$
and each subsequent pass. Identical integrals can occur in several
batches, each with its own signed contribution. Their coefficients are
added in the endpoint and triangle sums. For products of three-point
functions the [terminal evaluator](terminal.py) orders the factors
and sums first over their last entry, sharing a common first factor
or common first two factors. This is exact distributivity over
polynomials after clearing the denominators.

## Reflection and the first rational divisions

For faster plane integration [the collector](summed.py) takes the
least common multiple of the rational coefficient denominators. Apply
the [first divisions](../../three-stars/plane.py) to all integer
numerators and divide the resulting sums once by the common denominator.
This commutes with integration by linearity on every cutoff domain.
The program checks that a second application fixes each retained
rational prefactor.

Write $b=\bar z$ and $F=4i$ times the Bloch–Wigner dilogarithm.
Under $z\mapsto1-z$, both $z-b$ and $F$ change sign. Consequently
$$
 \int_{\mathbb C}\frac{F^3}{(b-1)(z-b)}\frac{d^2z}{\pi}
 =
 -\int_{\mathbb C}\frac{F^3}{b(z-b)}\frac{d^2z}{\pi}.
$$
Reflection preserves the horizontal strip cutoff and exchanges equal
disks at zero and one. It also gives an identity between absolutely
convergent integrals. Indeed $F/(z-b)$ is smooth through a generic
real point. Near zero it is bounded by a constant times
$1+|\log |z||$, directly by the defining dilogarithm and logarithm
series. Reflection gives the same bound near one. Inversion
$z\mapsto 1/z$ changes the sign of $F$, giving a bound by a constant
times $(1+\log |z|)/|z|^2$ for the quotient at infinity. These
bounds suffice even with the remaining simple endpoint pole.
The right-hand integral is covered by the existing
[logarithmic tangential identity](../../zigzag-angular/integration.md).
The receipt records the exact coefficient moved by reflection.

## Historical index 337

Use the signed source determinant and two original stars at vertices
0 and 6. The resulting chart has 12 edges and 40,647 scalar terms of
denominator 7,200. The finite anchors are 1, 2, 7. The spectator is
4 and the linked pair is 3, 5. The first four levels visit respectively
817, 2,722, 6,133 and 11,295 systems at powers $4,3,2,1$. The first
three leave no residual terms. The last leaves 10,150 coefficients
in 3,667 systems. The following numbers count signed summands before
cross-batch collection.

| Pass | Terminal summands | Unresolved coefficients |
|---|---:|---:|
| Descending linked power | 1,064,224 | 10,150 |
| One pair at a time | 1,101,269 | 65 |
| Pooled pairs and spectator | 41,534 | 6 |
| Incoming labels first | 5,599 | 0 |

The second pass uses 22 pooled combinations without the spectator,
six with the spectator and 78 single-pair combinations. The last
pass needs only 16 single-pair combinations. Of the 2,212,626
terminals, 637,105 give 508,540 collected nonzero endpoint
coefficients. The other 1,575,521 terms are products. The plane
contains 18,262 endpoint rows and 17,579 product rows. The
[full certificate](337.json) gives, with the same source convention as
[320](README.md),
$$
\frac{153351227809886101}{469314271641600000}
-\frac{3084421806989119}{1086375628800000}\zeta(3)
+\frac{997747}{16765056000}\zeta(3)^2
-\frac{612734744029}{241416806400}\zeta(5)
+\frac{258682753}{45619200}\zeta(7).
$$

The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-cascade.md)
uses direct spectator embeddings, Gaussian endpoint coefficients and
a real Euler integral with a Fourier calculation of the cubic moment.

A short rational check encloses the result, multiplied by $10^{25}$,
strictly between $-52194064345572$ and $-52194064345571$.
For each $s=3,5,7$ use the lower endpoint
$$
 \frac{2^{s-1}}{2^{s-1}-1}
 \sum_{n=0}^{179}\sum_{k=0}^n
 \frac{(-1)^k\binom nk}{2^{n+1}(k+1)^s}
$$
and add $2^{-180}2^{s-1}/(2^{s-1}-1)$ for the upper endpoint.
Indeed integration of the geometric series for $1/(1+x)$ in
$(1-x)/2$ against $(-\log x)^{s-1}dx/(s-1)!$ on $[0,1]$ gives
the alternating zeta series with error between zero and $2^{-180}$.
Square the positive endpoints at $s=3$ and combine with the displayed
rational signs.

From this directory use the same dependencies as the first chart.

~~~sh
python3 -B spectator_test.py | cmp - spectator_test.json
python3 -B scalar.py /tmp/htf-v84 337
python3 -B calculate.py /tmp/htf-v84/337.scalar.json | cmp - 337.json
~~~

Twelve-edge charts select this reduction by default.
For an eleven-edge chart use `--cascade` to request it explicitly.
The option `--summed` selects the integer plane collector alone.
The claimed evaluation is specific to the checked input. Other charges
can leave interior coefficients or fail the endpoint span tests.
