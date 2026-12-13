# Four-loop primitive powers and separation of the integrated values

[Replay](2026-12-13-primitive.py) · [Receipt](2026-12-13-primitive.json) · [Compression proof](2026-12-13-lifts.md)

For the [12,403 archived frames](../../explore/circuit-general/high-four/lifts/frames.jsonl.gz),
the verifier recovers every [integral](../../explore/circuit-general/high-four/lifts/values.jsonl.gz)
from the reduced powers and integer weights. Of the nonzero absolute values, **11,663 are distinct**.
Consecutive distinct values differ by more than \(10^{-21}\). This is a separation
of real numbers proved with rational intervals.

| Complex dimension | Positive | Negative | Zero | Total |
|---|---:|---:|---:|---:|
| 4 | 904 | 859 | 35 | 1,798 |
| 5 | 5,261 | 5,209 | 135 | 10,605 |

These results concern the specified source frames. A zero here does not prove
that the polynomial in general sources vanishes.

## Convergence and factorials

The 238 reduced files contain 2,075,901 terms and 554,237 distinct requests
indexed by skeleton, dimension and ordered tuple of powers. Write \(q=D+4\)
for the exponent of the Kirchhoff polynomial in complex dimension \(D\).
For positive powers \(\alpha_e\) on the skeleton edges, the scalar integral
has integrand \(\prod_e t_e^{\alpha_e-1}/U^q\) in the unit simplex measure,
where \(U\) sums the products of times complementary to spanning trees.
Every request satisfies \(\sum_e\alpha_e=4q\).

For a proper nonempty edge set \(S\), let \(b(S)\) be its cycle rank. Kruskal's
algorithm in order of increasing edge time gives a spanning tree with
exactly \(b(S)\) omitted edges in each initial segment \(S\) of that order.
Bounding \(U\) below by the associated monomial, then passing to consecutive
ratios of ordered times with largest time one, gives one exponent
\(\sum_{e\in S}\alpha_e-qb(S)-1\) for each such segment. The common
homogeneity permits this choice of largest time. Thus the strict inequalities

\[
 \sum_{e\in S}\alpha_e - q b(S) > 0
\]

suffice. Deleting a bridge decreases the left side without changing cycle rank.
A forest satisfies the test directly. The verifier enumerates all proper
nonempty bridgeless subsets by testing deletion of every edge, including
disconnected subsets. The **23,512,666 inequalities** all pass. The signed
16-bit matrix products are safe since the positive and negative sums are
each at most \(4q\le36\).

In the simplex of a chain with total time \(T\), segment powers \(u_i>0\)
give the factor
\[
 T^{\sum_i u_i-1}\frac{\prod_i(u_i-1)!}{(\sum_i u_i-1)!}.
\]
The [collapsed integers](../../explore/circuit-general/high-four/lifts/collapse.py)
already include the numerators and signed scale. The remaining divisor is
\(\prod_e(\alpha_e-1)!\) as in the compression proof. The verifier divides the
raw scalar period by this product exactly once. On the two simple cubic
skeletons, trying all \(6!\) vertex permutations yields 12 identifications with
the prism and 72 with \(K_{3,3}\). Minimizing over all these maps independently
reconstructs the orbit keys. The other 15 skeletons use the
[scalar period routine](../../explore/circuit-general/assembly/periods.py).
Exact rational accumulation reproduces all triples in \(1,\zeta(3),\zeta(5)\).
The replay takes the existing scalar period formulas, tables and reduced
integer data as inputs. It is independent of the final integration script.

## Interval proof

For \(s=3,5\) the sum through 63 is evaluated exactly. For the remaining
tail, use Euler–Maclaurin with 13 terms. With \(B_{2k}\) the Bernoulli numbers,
the center is

\[
 \sum_{j=1}^{63} j^{-s}
 +\frac{64^{1-s}}{s-1}+\frac{1}{2\cdot64^s}
 +\sum_{k=1}^{13}
 \frac{B_{2k}\prod_{j=0}^{2k-2}(s+j)}
 {(2k)!\,64^{s+2k-1}}.
\]

The radius is the absolute value of the last displayed summand. Indeed the
periodic Bernoulli polynomial of degree 26 is bounded by \(|B_{26}|\), since
its cosine series has coefficients of one sign. Integrating the absolute
26th derivative of \(x^{-s}\) from 64 to infinity then gives exactly this
bound on the remainder. All four corners of the two rational intervals are
checked for each triple. Every nonzero triple has a strict sign. After
multiplying by that sign, identical triples are grouped and the disjoint
intervals sorted. This proves the gap without an independence assumption
on the zeta values.

## Reproduction

From the repository root, pass the same temporary directory used for the
collapse step. For a clean run, the first four commands create the inputs.

~~~sh
work=$(mktemp -d)
python -B explore/circuit-general/high-four/lifts/minor.py "$work"
python -B explore/circuit-general/high-four/lifts/tails.py "$work"
python -B explore/circuit-general/high-four/lifts/collapse.py "$work"
python -B notes/reviews/2026-12-13-primitive.py "$work"
~~~

The last command reads only the reduced files from that directory and checks
the committed receipt. It requires NumPy and python-flint.
