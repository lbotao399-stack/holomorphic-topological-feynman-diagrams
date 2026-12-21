# The complete original nine-positive-width n10 integral

For the fixed source `xi=1000, g0=1`, the original physical signed amplitude is rigorously **nonzero**. Its real scalar in the common-factor-stripped convention is in `[-3.255835e-12, -3.147567e-12]`. All nine independent retained widths run over the whole positive axis. See the [proof](definite_n10_complete_all_positive_axes_rigorous_certificate.md), the [exact receipt](gauss_receipt.json), and the [independent analytic audit](definite_n10_cold_analytic_jacobi_audit.md).

Run from this directory, with Node.js 18+ and Python 3 with NumPy, SciPy and mpmath:

```sh
node signed_grid.cjs full --emit compact_controls.json --emit-grid signed_B_grid.json
node weighted_envelope.cjs compact_controls.json
python jacobi_nodes.py --output jacobi_nodes.json
python global_gauss.py --compact compact_controls.json --nodes jacobi_nodes.json --receipt replayed_receipt.json
cmp gauss_receipt.json replayed_receipt.json
python cold_analytic_jacobi_normalization.py .
```

The first command regenerates the exact signed raw Wick lattice (4096 old-width samples; this is the slow stage). Its output hashes are pinned. The data are reproducibly generated rather than committed as large JSON. An already regenerated raw JSON can use fast mode `node signed_grid.cjs grid signed_B_grid.json --emit compact_controls.json`. SciPy and mpmath propose Jacobi roots; exact checks certify all brackets and weights. Directed analytic and floating-point error bounds are separate. This is a finite interval for one definite graph/source fixture, not a closed form, number-theoretic classification, or general all-graph solver.
