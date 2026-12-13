# Signs and strict separation at the historical momenta

The [coefficient table](kernels.csv) uses the original ordering of all
555 five-loop twistor graphs. In addition to the 22 vanishing densities
the table contains **533 nonzero integrals, all distinct even in absolute
value**. The [ordered intervals](intervals.csv) omit the zeros. Divide
each endpoint numerator by $2^{72}$. The endpoints refer to the signed
integrals, with the rows sorted by increasing absolute value.

The smallest nonzero magnitude occurs at graph 264. It is at least
$211040159113119/2^{72}$. Any two distinct nonzero magnitudes differ
by at least $22948914360954/2^{72}$. The smallest interval gap occurs
between graphs 158 and 14.

| Sourced stars | Positive | Negative | Zero |
|---:|---:|---:|---:|
| 0 | 55 | 54 | 5 |
| 1 | 89 | 107 | 11 |
| 2 | 83 | 84 | 5 |
| 3 | 25 | 36 | 1 |
| Total | 252 | 281 | 22 |

## Certification

For $s=3,5,7$ use the integral of $(-\log x)^{s-1}/(s-1)!$ on
$0<x<1$ against $1/(1+x)$. The alternating geometric series or its
finite remainder gives $(1-2^{1-s})\zeta(s)$. The exact identity
$$
 \frac1{1+x}=\sum_{j=0}^{n-1}\frac{(1-x)^j}{2^{j+1}}
       +\frac{(1-x)^n}{2^n(1+x)}
$$
bounds the integrated remainder strictly between zero and $2^{-n}$,
since the logarithmic density has integral one. Expanding each
$(1-x)^j$ and integrating $x^k$ against the same density gives the
rational lower sum
$$
 \sum_{j=0}^{n-1}2^{-j-1}
        \sum_{k=0}^{j}(-1)^k\binom jk(k+1)^{-s}.
$$
The script uses $n=112$, divides both endpoints by $1-2^{1-s}$,
and multiplies by the exact signed coefficients with endpoint reversal
for negative factors. It rounds the combined bounds outwards to the
specified common denominator. No channel loses its sign to floating
point arithmetic.

The 22 zero rows must equal the [independently established density
zeros](../fiveloop/source_rank/README.md). For each other row the
two endpoints have the same strict sign. On taking absolute values
the intervals are disjoint in the recorded order, hence all
$\binom{533}{2}=141778$ comparisons follow from 532 adjacent inequalities.
The [receipt](separation.json) records the smallest certified adjacent
gap, the sign counts, and exact period witnesses for each class.

## Period information

For these specific sources the nonzero channel positions in the
tabulated representation are precisely the generators in the
[polynomial transfer table](transfer.md) for each nonzero row. The
number of sourced star eliminations refers to the allowed support.
No assumption about arithmetic independence is used to identify
the real signs, separate the absolute values or invert a rational
coefficient matrix.

In each class the receipt gives a square matrix of full rank by
its graph indices and exact determinant. Hence the span of the actual
integrals is the entire corresponding period space. This holds also
for each fixed current order over all original edge and coordinate
choices. Indeed every witness has a nonzero rational injection in
some coordinate. Sum the signed incident currents in that coordinate
at every insertion. By Kirchhoff's law the result is the bare
integral times the corresponding nonzero power of that injection.
The transfer theorem supplies the reverse inclusion.

Run **python table.py** and **python separation.py** from this directory.
The latter first compares both historical tables to the original
receipts. Its interval checks also verify the positions of the zeros
and every nonzero channel.
