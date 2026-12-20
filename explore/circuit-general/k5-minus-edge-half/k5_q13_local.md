# Practical exact \(K_5\) coefficient reconstructions at \(q=13/2\)

This is a supplement to the [sharp span theorem](k5_q13_span.md), not a complete coefficient table. Scope is convergent scalar projective periods, not numerators of physical jet rows.

The [local replay](k5_q13_local.py) recovers six non-direct coefficients, each from two distinct normalized same-pole position-space integration-by-parts rows. No global orbit enumeration or dense linear solve is required. One of the six, \(\alpha=1236466416\), agrees with the independently evaluated [contracted boundary](k5_q13_singleton.py); the other five are additional exact values.

| Lexicographic edge orbit | Coefficient of \(\pi^5\) | Coefficient of \(\pi^7\) |
|---|---:|---:|
| 1144623666 | \(1579/1081344000\) | \(595053/1374389534720\) |
| 1145623665 | \(-49759/6488064000\) | \(893667/944892805120\) |
| 1145632656 | \(181/86507520\) | \(-226785/1511828488192\) |
| 1145632665 | \(3/450560\) | \(-942285/1511828488192\) |
| 1235442666 | \(49/2162688000\) | \(818249/15118284881920\) |
| 1236466416 | \(78607/6488064000\) | \(-177729/236223201280\) |

To reconstruct a requested target, it can occur on the diagonal or after a shift in the [position identity](k5-position-ibp.md). In either off-diagonal term the two shifted edges have a common endpoint. Thus enumerate only the target and its inverse adjacent-edge shifts. Quotienting by \(S_5\) loses no potential row because the identity is vertex-equivariant. Generate all admissible position rows for each such base; require strict convergence of every orbit in a row and insist that all columns other than the target are admitted by the exact direct evaluator. A row normalized to unit target coefficient therefore gives the target directly as an exact rational pair. Compare two distinct such normalized rows when available. If no singleton is found, this local method returns no coefficient; it is not an approximation. Run `python3 k5_q13_local.py` for all six examples, or supply target orbit strings. The six-example cold replay took about 1.4 seconds in the working environment.

The upper-pole direct classifier and integration rules are the same as in the span theorem, pinned to repository dependency commit \(\texttt{a2a2f09724735498075b8050a9ec0b02d33f87c7}\). The table's [cold transcript](k5-q13-local.log) records the exact fractions.

A separate structural scan of 103,013 exact position-space rows found 2,067 first-round singleton target orbits. Iterating the same operation yields a dependency graph for 3,847 non-direct targets with depths at most seven. This is a coverage statement about triangular certificates, not evidence that the remaining 4,234 non-direct targets are absent or numerically incompatible. The local six-example replay above does not need that global scan.

The [on-demand DAG replay](k5_q13_target.py) also computes the depth-seven target \(1114566663\):
\[
I_{13/2}=\frac{658365409}{34406400}\pi^5-\frac{2931096891289}{1511828488192}\pi^7 .
\]
It checks a different closed position row for this target, as recorded in [the transcript](k5-q13-target.log). This deep example uses many direct and intermediate values and is not comparable to the speed of the six local singleton examples.
