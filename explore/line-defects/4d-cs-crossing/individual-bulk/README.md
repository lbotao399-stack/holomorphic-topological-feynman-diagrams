# Individual interacting Wilson graphs at cubic order

The [two original bulk chambers](two_vertex.md) are integrated at every
transverse angle, retaining both full color operators. The
[remaining-topology proof](remaining_topologies.md) evaluates the triangle
and four-vertex bulk products with all ghost contributions and exhausts
the ordinary cubic graph list. Together with the six previously evaluated
exchange graphs, this gives the complete untraced cubic correlator of
ordinary path-ordered Wilson exponentials.

The result has the established full trace but differs from the
determinant-fusion crossing by

$$
\frac{\hbar^3}{z^3}
\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)c.
$$

The full bare matrix has an independently computed nonzero
Yang--Baxter defect. Quantum holomorphic-derivative couplings on the
lines are a separate remaining gate; the fusion residual is not counted
as an independently integrated quantum correction.

```sh
python3 explore/line-defects/4d-cs-crossing/individual-bulk/verify_two_vertex.py
python3 explore/line-defects/4d-cs-crossing/individual-bulk/verify_remaining_topologies.py
```

The two [recorded](verify_two_vertex.log)
[replays](verify_remaining_topologies.log) include symbolic arbitrary-rank
colors, complete matrix controls, independent perpendicular integration,
rational correlation-series enclosures, endpoint limits, symbolic
gauge/ghost cancellation, exhaustive topology counting, and the complete
matrix assembly.
