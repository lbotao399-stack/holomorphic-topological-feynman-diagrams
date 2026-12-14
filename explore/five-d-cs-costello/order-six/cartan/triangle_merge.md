# Five polynomial integrals for the 58 marked triangle placements

The 58 placements of [the folded rule](fold.md) on core three
have five orbits of distinguished edges. Use the edge order
$$
 05,06,07,14,16,17,23,25,27,34,35,46
$$
starting at zero. Write $U$ for the sum over the 336 cotrees.
Use all ranks, the factor $\pi$ and the same projective measure
as for [the marked cube](cube_rank.md). The combined integral
of the three rank powers on this core is the integral of
$$
 \frac{\pi}{14370048000\,U^{15/2}}
 \sum_{d\in\{0,2,3,4,9\}}\sqrt{T_d}\sum_k T^k
          (v_{d,k,2},v_{d,k,4},v_{d,k,6}).
$$
Permutations of the integration variables are already included
in this formula.

The [exact receipt](triangle_merge.json) records 26,025,729 distinct
monomials after combination on the five domains.

| $d$ | Placements | Labels active in the sixth power | Monomials |
|---:|---:|---|---:|
| 0 | 9 | 204 | 5,627,150 |
| 2 | 4 | | 1,726,094 |
| 3 | 27 | 286, 292, 295 | 12,205,855 |
| 4 | 14 | | 6,055,625 |
| 9 | 4 | 232 | 411,005 |

The [earlier calculation](triangle_sign.md) used different
permutations on some placements. Its sixth-power integrals
are included here.

## Polynomial recovery

Use [the same integer normalization](cube_rank.md#one-extraction-per-placement).
The three integers from the brackets are again obtained with
multiplier 288. The position denominator remains $60^2\cdot13860$.
The selected sections in [the generator](triangle_merge.py) use at
most 680 signed determinant summands. The squared norm of each
position routing is again at most four and every entry is at
most one in absolute value. Hence on the unit torus the
coefficient bound for the common integer position polynomial is
$$
 60^2\cdot13860\cdot336^5\cdot680\cdot3\cdot3^7 .
$$
This is smaller than the bound used on the cube, so the same
two primes suffice. The degree estimate from the four curvature
columns and the flag column applies verbatim.
The [shared interpolation code](cube_rank.py) also checks the
strict sector gaps and the direct rational position integrals
at unit and nonconstant square lengths.

For each placement send the distinguished edge to the least
edge index in its orbit under the four graph automorphisms.
Within that choice take the least packed exponent by the same
rule as on the cube. The binary layout is identical. Rows are
ordered first by the exponent of the chosen edge $d$, then
by the packed key. No automorphism factor occurs. All additions
are exact since $58\cdot5^{11}\cdot2^{47}\cdot2^{16}<2^{127}$,
and the final 64-bit ranges are checked.

~~~sh
OMP_NUM_THREADS=2 python3 -B triangle_merge.py /tmp/fold.jsonl /tmp/marked | cmp - triangle_merge.json
~~~

Use `--only 9` to generate just the last orbit in the table,
or append `--cached` to reuse verified input streams.
