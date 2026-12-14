# Averaging the four five-loop cores with all six tests

Use the [elementary position integrals](fractions5.md) in the order
of cores there. Restore powers $0,3,5,2,4,6$ from the [two Cartan
tests](shift.md). Consider each of the six resulting scalar densities
as a function of the twelve core lengths and average over their
full graph automorphism group.

**Theorem.** On cores 1 and 3, precisely the planar cores, these six
functions are linearly independent over the reals. On cores 0 and 2,
powers five and six vanish identically and the other four functions
are independent.

| Core | Automorphism order | All six tests | Known powers $0,3,5$ | Increase |
|---:|---:|---:|---:|---:|
| 0 | 12 | 4 | 2 | 2 |
| 1 | 48 | 6 | 3 | 3 |
| 2 | 16 | 4 | 2 | 2 |
| 3 | 4 | 6 | 3 | 3 |

Together with the [six-loop result](orbits.md) this proves exact
rank cost $33+10=43$ on the eighteen separate domains under
constant shifts by known tests and arbitrary automorphism
relabelings of individual terms. Indeed the same averaging argument
applies separately on each graph. Uniform averaging sends every
allowed linear combination of its automorphism relabelings with
coefficients adding to one to the uniform average. The increase
of dimension over the known rows can only decrease under this
linear operation. Shifts by the known rows preserve this increase.
The unshifted unknown rows suffice to attain it, as do the common
[shifts used in the signed formula](star.md#assembly-and-orientation).

Every combination of $c_2,c_4,c_6$ with a nonzero coefficient at
either $c_2$ or $c_4$ needs all eighteen domains in this class.
The sixth power alone needs the seven planar ones. This calculation
concerns functions after the indicated position integrations. It
does not test identities of periods, nonlinear transformations of
lengths or rank after integrating further variables.

## Restoring the six columns

For all 694 contributions use the triangle integration with the six
original unshifted velocity rows and the original denominators.
The [replay](orbits5.py) reapplies the shift to all six-row terms
and verifies the archived three-row stream, including the factor 108
on both numerator and denominator. On each of the two nonplanar
cores the integer weights for powers five and six are zero on
every term separately. This proves the upper bounds.

For a common test point $T$ use the ordinary density on the section
with $T_{12}$ fixed, as in [the position formula](fractions5.md#chart-and-polynomial-part).
The positive measure from the projective volume has coefficient
$T_{12}$ there. Thus **divide the ordinary density by $T_{12}$**
before summing over the orbit of $T$. This restores the scalar
coefficient of the projective density. On a length-sum section,
edge permutations preserve the positive measure, so this scalar
is averaged without a sign. In computing a test row the sum over
distinct settings differs from the average by the positive orbit
size. The determinant of the metric is invariant along the orbit,
but the last length need not be.

## Rank certificates

Choose the following particular settings to minimize the number
of distinct evaluations. For each core $k$, take its automorphism
group and use the smallest edge index $i$ in each orbit as the
label of every edge in that orbit. On core 1, the cube, use
instead the subgroup preserving the direction of the first edge.
It has order 16 and partitions the edges into the four parallel
to that edge and the eight transverse to it. This smaller group
is used **only to choose lengths**. For seeds $s=1,\ldots,r$,
where $r$ is the full rank in the table, set
$$
     T=1+\big((71s+13i+91k+102)^5\bmod31\big)
$$
on the edge labelled $i$, numbering edges from zero. Use the
full orbit in every sum. Core 1 uses orbit sizes $3,1,3,3,3,3$.
The three other cores use singleton orbits.

For each core retain the nonzero powers and let $M$ be the square
matrix of these test rows. The [receipt](orbits5.json) gives the
integer matrix $A$ of entrywise floors of $10^{60}M$, certified
by 448-bit Arb enclosures using the definite moment formulas.
Invert $A$ over the rationals. In each case the exact test is
$$
    r\max_i\sum_j |(A^{-1})_{ij}| < 1 .
$$
Indeed the left side bounds the maximum absolute row sum of
$A^{-1}(10^{60}M-A)$. The identity plus this matrix is invertible
by the geometric series. Thus each $M$ is invertible. The field
named `error_below_power` gives an integer $b$ such that the same
bound is strictly below $2^{-b}$, by the numerator and denominator
bit lengths. This establishes the theorem without assumptions
about linear independence of the elementary constants involved.

~~~sh
python3 -B star.py --rows /tmp/star.jsonl | cmp - star.json
python3 -B orbits5.py /tmp/star.jsonl | cmp - orbits5.json
~~~
