# A positive signed combination of the two common integrals

For the [full sixth-power marked core one control](periods5.md)
the two angle coefficients can be recovered over the
rationals. Write $I_0,I_1$ for the [common moments](positive.md)
in order and $e_0,e_1$ for the coefficients in (5) of the
[two-integral formula](periods.md#coefficients-of-the-outer-angles).
Let $J=e_0 I_0+e_1 I_1$ with the summed coefficients of placements
97 and 106. Then
$$
 16117171190016588647695700754212
 < 10^{21}J <
 16117171190016588647695700754213 .
$$
Here the common exterior factor $\pi\,894^{-15/2}$ is omitted,
as in the modular control. The inequality concerns the two-integral
part at the specified exterior lengths. The elementary and
dilogarithmic terms, the other cores and the remaining integrations
can still affect the sign of the physical answer.

The [receipt](lift.json) gives all six rational coefficients,
in the order 97, 106, sum. Both individual rows have $e_1<0$ and
$e_0+149e_1/1293>0$. Since $a=1293/149$, the factor
$e_0+e_1/(y+a)$ is strictly positive for all $y>0$. Thus the two
individual contributions are positive even without using the
numerical enclosures. They enter the [same positive kernel](positive.md#compact-integration-domains).
The displayed bounds use the exact rational coefficients and
the two enclosures there.

## Recovering the polynomial numerator

Use the [position moments](fold.md#five-loops-with-a-distinguished-square-root)
and the 12,691 integral length settings from [the modular calculation](periods5.md#physical-numerators).
The same degree-seven scalar moments are used in each of six prime
fields. For a distinguished fraction $x$ these are the moments of
$\sqrt x+\sqrt{1-x}-1$ on the unit interval, by integrating the
second square root by parts. This weight lies between zero and one.
The other two weights are one. The common denominators through degree
seven are 360360 and 840, respectively.

The numerator sampled is the scalar times $U^{15/2}/\pi$, so
it includes the square root of the distinguished length. A common
denominator for all these samples is
$$
 d=32\cdot 840^2\cdot360360=8136640512000 .
$$
Indeed the remaining signed constant apart from the square root
is the bracket divided by sixteen times the signed graph
denominator, including the orientation sign. Its denominator
divides 32 for these two terms. Before evaluating the square root,
factor it out. After the moment denominators and the signed constant
are cleared, the only possible denominators are powers of $U$
and the section length $T_{11}$, by the cofactor formula for the
inverse cycle matrix. Both are primitive integer polynomials since
$U$ is a sum over distinct cotrees with unit coefficients. The
[polynomiality result](fold.md#five-loops-with-a-distinguished-square-root)
and Gauss's lemma therefore leave integral coefficients. Here
Gauss's lemma follows by reducing modulo each prime, where a
product of nonzero polynomials is nonzero. The distinguished
lengths at the samples are 9 and 16, so restoring their square
roots preserves integrality.

To bound the resulting integers use $U\le9018659$ by the
nonnegative cotree coefficients and setting all five varying
lengths to seven. The seven ordinary currents in each term have
magnitudes at most one per momentum direction. In fact before
averaging along a subdivided path, each momentum direction is
the electrical current for a unit source and sink. Direct it down
the potential and take a potential-level cut through the edge.
Every flow across that cut has the same sign and their sum is
one, giving the bound. Averaging with positive length weights
preserves it. The bound is valid almost everywhere in the fraction
cube, sufficient for the weighted integrals.

Write $G$ for the cycle metric and $c_i$ for the cycle vector
of edge $i$. Then $c_i^{\mathsf T}G^{-1}c_i\le 1/T_i\le1$ by
$G\ge T_i c_i c_i^{\mathsf T}$ applied to $G^{-1}c_i$.
Cauchy–Schwarz bounds every mixed pairing by one too. Thus the
sum of three pairing products in each Pfaffian minor has magnitude
at most three. The [determinant expansion](periods5.py) has
absolute integer coefficient sum at most 1152 per column. The
remaining factors are the square root at most four, signed
constant at most $3/16$, three marked lengths at most 16 each,
the section divisor 16, and $U^5$ after removing $U^2$ from the
seventh power. Hence each cleared sample has magnitude at most
$$
 d\,9018659^5\cdot1152\cdot3\cdot4
 \cdot\frac{3}{16}\cdot\frac{16^3}{16}.
$$
Twice this bound is less than the product of the six primes in
the receipt. Thus the signed representative of each cleared
sample modulo that product is its unique integer value.

## Exact residue and checks

After rational interpolation in all five variables, take the
[residue formula](periods5.md#recovering-the-moving-residue)
directly in polynomial arithmetic. To avoid intermediate
denominators, take $\zeta=\lambda(x-x_0)$ and expand
$\lambda^6 P_m$, $\lambda B_2$, $\lambda B_3$ in $\zeta$.
These are polynomials also in $y$. For the power $l$ of the
binomial expansion the remaining multiplier after clearing the
residue times $S$ by $W^{17}\lambda^{22}$ is
$$
 \lambda^{11+|m|-r-s} W^{22-|m|-l}.
$$
Indeed the substitution contributes $\lambda^{d'-l}$ from
coefficient extraction, where $d'=11-|m|+r+s$ is the extraction
order before the binomial shift. Combine this with
$\lambda^{-6-r-s}$ and the powers in that residue formula.
The three cleared polynomials have degree 54. Solve the
68 by 68 system over the rationals, verify it by multiplication
and check that every coefficient reduces to the earlier result
in the first prime field.

The [replay](lift.py) reuses the [finite-field evaluator](periods5.cpp)
with a new verified moment rule per prime. Stream digests are
recorded per prime. Run after the [positive controls](positive.md)
and the [folded stream](fold.md#replay-and-rank-scope).

~~~sh
python3 -B lift.py /tmp/fold.jsonl | cmp - lift.json
~~~

For a checkpointed run append an option such as
`--cache /tmp/adjacent-lifts` before the pipe. Existing streams
must match the recorded digests before they are used.
