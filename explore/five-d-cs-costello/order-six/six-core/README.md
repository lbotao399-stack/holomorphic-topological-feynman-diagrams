# Six-loop contacts reducing to six vertices

The [full enumeration](classification.md) finds **53 graphs** among
the 4,420 cubic contacts. The two kinds of reduction lead to different
scalar problems. All indices are those in the [original
census](../census/graphs_10.json).

| Arm depths | Graphs | Original representatives | After exchange | Exact result |
|---|---:|---:|---:|---|
| 2 | 44 | 228 | 164 | Two rational period coefficients per source monomial |
| 1 and 1 | 9 | 19 | 8 | Rational series for each integral and a strict sign after colour summation |

## What has been integrated

On [11–54](single.md) the two channels are $\pi^3,\pi^5$ for all
balanced rational sources. Only graph 54 has zero bare polynomial.
The two tables for [common](single.json) and [distinct](single_mixed.json)
ordinary edges give 162 pairs of rational coefficients.
At any fixed rational frame with both pair determinants nonzero,
the full two-channel span is attained at every prescribed current
length and list of nonzero directions. The [independent
replay](../../../../notes/reviews/2026-12-13-single-arm.md) includes
the original signed densities and a second scalar calculation.

On [59–61, 286–288, 383–385](two.md) the two half-integral edge
powers give 1,478 convergent scalar integrals after symmetry.
The [rational expansion](two_series.md) has an explicit error
bound at every order. The [alternative integration](mixed.md)
leaves two auxiliary variables in ten cases and four in the
other 1,468. Neither the infinite series nor this integral reduction
is counted as a finite evaluation of the eight representatives.
The [independent geometric and colour reconstruction](../../../../notes/reviews/2026-12-13-two-arm.md)
gives a stronger quantitative separation than the first box bound.
Removing $\pi^2$ from the nine geometric terms, write $D_j$ for
the coefficient of rank to power $j$ after the original signed
trace sum. Then
$$
 57D_0-576D_2+64512D_4-266240D_6
 <-\frac{83891}{1250000000}<-\frac1{15000}.
$$
This excludes complete cancellation within these nine contacts,
without extrapolating their contribution to the entire coefficient.

## Adding the two families to the physical sum

Use the [preceding checkpoint](../k4/verified.json) with the
determining divisor and heat normalization $64(\epsilon\pi\nu)^3$.
The [assembly](assembly.json) records four pairs of rational
coefficients under the key single_before_divisor. For each pair
$(a,b)$ the first family's change to that checkpoint is
$(a+b\pi^2)/64$. Their sums with the earlier terms are recorded
under finite_channels. In addition, the second family contributes
$D_j/(64\pi)$ to the same power $j$, since its local arm factor is
$\pi^2$ and the six-loop heat factor removes $\pi^3$.

The [assembly replay](assembly.py) recomputes the homogeneous
polynomials at all 1,272 ordered source assignments. It checks
4,032 signed automorphism actions. It also recomputes every
signed assignment orbit and pair exchange on this closed subset,
recovering the same integrated pair or the same coefficient at
each mixed power before integration. The direct colour sum
divides by each original graph's automorphism order exactly once.

Starting from 41,410 required representatives on 4,160 graphs,
the finite pair evaluations leave **41,246 on 4,138 graphs**.
Of these, eight on three graphs have the explicit mixed formulas.
This leaves **41,238 on 4,135 graphs** outside these reductions.
The count uses the earlier source tests and precedes any further
identical-zero or linear-dependence checks.

## Replay

Run from this directory. The three calculation notes above give
the longer monomial, current and independent scalar commands.
The final optional comparison authenticates the entire earlier
request stream before extracting the 172 rows here.

~~~sh
python -B classify.py
python -B single_sign.py
python -B two.py
python -B two_sign.py
python -B two_series.py
python -B mixed.py
python -B assembly.py
python -B ../bubbles/reduce.py --emit /tmp/six-loop-requests.jsonl
python -B assembly.py --stream /tmp/six-loop-requests.jsonl
~~~
