# A q=7 K6 period with three independent unit defects

In the [ten-loop signed join reduction](README.md), take complete K6 at q=7 and Schwinger indices
`(3,3,5,5,4,2,5,5,5,5,5,5,6,6,6)` in lexicographic edge order. The left deficits are (1,1,1). The angular expansion gives 360 monomials, and the separate mixed-covariance contributions for all three pairs are nonzero in the tested orientation.

All six exterior permutations give the exact value
[
-\frac{3430787}{1379524608000000}
-\frac{31541}{2309472000000}\zeta(3)
+\frac{131}{7185024000}\zeta(5).
]
The independent cold replay checked all strict margins and compared all 31 imported coefficient objects against [the q=7 K5 table at baseline](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/a2a2f09724735498075b8050a9ec0b02d33f87c7/explore/circuit-general/k5/tables/K5_q7.json), blob `3e3577ff4a107ef7c2da413330e2042e578bac38`. This is an exact example, not a full q=7 table.

Run `python3 explore/circuit-general/three-by-three-join/verify_k6_q7_triple_defect.py`.
