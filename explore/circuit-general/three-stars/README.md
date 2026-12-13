# Three complete five-loop integrals on $\mathbb C^2$

At the original balanced sources, the five-loop graphs whose series core
is $K_{3,3}$ with one additional edge give the following exact multipliers.
Each row is the sum of its four entries times the column headings.

| Graph | $1$ | $\zeta(3)$ | $\zeta(5)$ | $\zeta(3)^2$ |
|---:|---:|---:|---:|---:|
| 57 | $273948513593/15676416000$ | $191150233/2551500$ | $-2382973/22680$ | $-85817/31500$ |
| 61 | $233527528069/653184000$ | $1508731507/1512000$ | $-22739231/15120$ | $11647/5250$ |
| 65 | $374256537211/40824000$ | $3734381783/94500$ | $-245074006/4725$ | $-1061201/525$ |

The [kernel records](kernels.json) include the sources, the rational
boundary constants and every coefficient used to combine the remaining
simple-pole integrals. These evaluations raise the coverage of the
[historical two-dimensional census](../fiveloop/REPORT.md) to 62 of 70.

The [period theorem](periods.md) gives exactly the span of the four
headings for all convergent positive integer scalar indices on this core
at every denominator level at least three. The same span contains all
original finite current moments at rational sources. A shifted
dilogarithm detects and eliminates the potentially singular diagonal
residue. The theorem uses neither fitted constants nor a conjecture on
relations among zeta values.

## From 598,131 scalar terms to three plane integrals

1. [Reconstruct 57 and 61](original_57_61.md) and [repeat 65](repeat_65.py)
   from the original determinants. The two new archive receipts and
   [graph 65 check](repeat_65.json) include the integer reconstruction
   bounds, strict cuts and 650 determinant evaluations per graph.
2. Fix the endpoints of the added edge. [Integrate three disjoint
   stars](triangles.md) at a common remaining point. Sum the full
   rational numerator in this basis before the final integration.
3. [Integrate on the plane](plane.py) using [circular boundary
   terms](boundary.md) and the [simple-pole table](ordinary.md).
   This gives the table above with zero unresolved diagonal terms.
   The [scalar checks](controls.json) reproduce the unit value at
   level two and all 18 and 429 reference orbits at levels three
   and four.
4. A [second terminal integration](regulator.md) uses two Euler
   identities and Laurent coefficients, with the level-three
   scalar values as calibration. It shares the triangle products
   with the plane method. The [inversion review](../../../notes/reviews/2026-12-13-three-stars.md)
   changes the last coordinate and the [diagonal review](../../../notes/reviews/2026-12-13-diagonal.md)
   gives a second proof of regularity with independent logarithm constants.

## Replay

Run from this directory with Python 3.12, python-flint, NetworkX, NumPy,
SymPy, mpmath and the C++ compiler used by the [reconstruction](original_57_61.md).
The first command creates the two temporary coefficient archives in
the chosen directory. The graph 65 archive is already in the repository.

~~~sh
python -B original_57_61.py --output /tmp
python -B repeat_65.py | diff - repeat_65.json
python -B kernels.py --archives /tmp | diff - kernels.json
python -B kernels.py --controls | diff - controls.json
python -B test_boundary.py --ordinary | diff - boundary.json
python -B ordinary.py
python -B regulator_check.py --directory /tmp
python -B regulator_check.py --controls
~~~
