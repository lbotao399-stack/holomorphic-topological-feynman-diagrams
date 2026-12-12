# Independent review of the integrated six-loop and Wilson calculations

This internal AI review was performed separately from the implementation on
8 December 2026. It reviews the calculation artifacts from pull request 1
(`c13b00ecd9300c36a144cd9df6c0334e74f4425c`) after integration with main
`5fac5689a79f0b52b2b4accd1301d22e9b6ac9ef`. It does not provide external
peer-review credit. The earlier rubric and audit deductions are unchanged.

## Six-loop source scope and normalization

The graph has nineteen original edges, fourteen vertices, six loops, and
three holomorphic coordinates. Its admission equation is

\[
2\cdot19=3\cdot14-3-1=38.
\]

The six selected parent edges are unsplit core edges. Their original cycle
minor is minus one. The additional six subdivision fractions each range
over the unit interval. In the full exterior determinant the twelve old
source forms fill the parent projective directions, so the six new factors
are the inserted third-coordinate charges times the selected resistance
product. This gives one extra Kirchhoff denominator, with no missing
fraction moment. In particular the child scalar level is nine, and its ten
scalar powers sum to fifty-four.

The family retains all fourteen original source triples and all three source
conservation equations. The six inserted sources are restricted to the new
coordinate direction, or to one common line after an invertible source-frame
change. The seven old third components are arbitrary and remain present
before the exterior-degree identity removes their contribution to the bare
density. This is not the unrestricted polynomial for independently directed
inserted sources. The scope restriction is explicit in the implementation
and report and must remain explicit in the score evidence.

The independent original-Laplacian replay passed all twenty-four complete
densities, 513 omitted-edge cofactors, 912 original current comparisons and
16,369 induced-subgraph admission tests. It includes signed rational
inserted charges, a vanishing charge, dependent old source directions and a
source-frame change with determinant two and density multiplier sixty-four.

The complete saved numerator was contracted again with the scalar table.
All three coefficients were reproduced exactly:

\[
-\frac{46031372235801569}{2897001676800000}
-\frac{21786931041551623}{482833612800000}\zeta(3)
+\frac{907083616589}{13412044800}\zeta(5).
\]

The strict convergence checks were replayed before scalar summation. The
source-independent weights were rebuilt in memory and checked against every
saved entry, reproducing all 683,834 monomial equations in each of the three
channels, a total of 2,051,502 exact equations. These checks establish the
finite integration functional on its full declared interpolation space.

A separate consistency calculation verified that the saved direct and nodal
integrations have identical coefficients and original sources. The saved
nine reconstruction primes are distinct, their product is the recorded
modulus, that modulus exceeds twice every certified integer bound, and each
reconstructed coefficient satisfies its bound. The negative rational
enclosure separates the result from zero. The expensive modular numerator
and nodal reconstructions were not repeated in this review. The two
integrations share the inherited scalar table; they are independent
assemblies of the physical numerator and contraction, not two independent
derivations of every scalar period.

The unrestricted inserted-source polynomial and complete first-current
tensor remain outside this result.

## Perpendicular Wilson exchanges

The complete default replay passed. It verifies the original exponential
mixture, the normalized correlation measure, the exact angular primitive
and its endpoint limits, the complete logarithmic integral, and an
independent 256-term positive series with rational tail at most
\(1/18432\). The original-measure enclosure is

\[
\frac{18464722}{100000000}
<p_0(\pi/2)<
\frac{18465548}{100000000}.
\]

The closed value is \(p_0(\pi/2)=1/12+1/\pi^2\). The ordering of the first
line contributes the original factor \(1/6\). Thus the two extreme second
orders each give

\[
\frac1{z^3}\left(\frac1{72}+\frac1{6\pi^2}\right),
\]

and the other four each give

\[
\frac1{z^3}\left(\frac5{144}-\frac1{12\pi^2}\right).
\]

All six symbolic-rank color contractions, including the scalar-generator
subtractions, and every entry of the rank-two, rank-three and rank-four
color matrices were checked. Their complete exchange sum agrees with the
previous double trace. Its difference from determinant fusion is only a
comparison target for interacting bulk graphs. It is not their direct
integration and receives no extra credit on that basis.

This imported result establishes the perpendicular angle. A new
arbitrary-angle extension requires its own derivation and independent
checks before any further score decision.

## Historical twistor kernel and coefficient bound

The saved graph-58 numerator was reintegrated. Both independent rational
chain-fibre integrations and the separate scalar controls passed. The value
is

\[
\frac{290848156241}{4938071040000}
-\frac{37390357}{762048000}\zeta(3),
\]

with negative enclosure

\[
-\frac{43163}{500000000}
\le K_{58}\le
-\frac{37691}{500000000}<0.
\]

The new coefficient-height controls were replayed on the complete small
polynomials, the zero case, and all four archived large dictionaries. Their
bound and source-scaling checks passed. These are useful exact additional
evidence. One further historical value and a faster certified reconstruction
do not by themselves close a scored gap; A2 and A5 receive no increment.

## Replay commands

All commands below completed successfully in the merged working tree, using
Python with NumPy, SymPy, NetworkX and python-flint. None used a write or
regeneration flag.

```sh
python3 explore/circuit-general/six-loop-three-dimensions/fixture.py
python3 explore/circuit-general/six-loop-three-dimensions/geometric_checks.py
python3 explore/circuit-general/six-loop-three-dimensions/source_weights.py
python3 explore/line-defects/4d-cs-crossing/perpendicular_exchanges.py
python3 explore/circuit-general/twistor-linear-height/integrate.py
python3 explore/circuit-general/twistor-linear-height/verify.py
```

## Credit under the unchanged rubric

The current main-branch rows sum to exactly eighty-eight. The unmerged
calculation closes the audit's explicit missing higher-dimensional
six-loop example and adds separately evaluated untraced defect graphs.
The conservative partial increments in the earlier independent review
remain supported after the replays:

| Row | Main | With the imported results | Reason |
|---|---:|---:|---|
| A3 | 4.25 | 4.375 | Explicit nonzero pure three-coordinate six-loop kernel and finite source-family formula |
| A4 | 3.25 | 3.3125 | Six separately integrated perpendicular exchange graphs with complete color tensors |
| A2 | 3.75 | 3.75 | Historical graph 58 recorded without isolated-value credit |
| A5 | 2.5 | 2.5 | Coefficient-bound acceleration recorded without evaluator-completion credit |

The imported work therefore supports

\[
88+\frac18+\frac1{16}=\frac{1411}{16}=88.1875.
\]

The newer main-branch B1, B2, B3, B4, B6 and C3 work is preserved and is not
credited again. Further results developed on 8 December require a separate
assessment; this review certifies only the imported increment above.
