# Exact limiting roots of the fully integrated even-source family

The normalized coefficient polynomial has exactly **two simple positive** raw scaled-source roots, in (3/1000,11/2000) and (181/50,387/100), one simple negative root in (−7/250,−3/200), and two simple nonreal conjugate pairs. See the [exact physical transfer](definite_all_even_exact_limiting_roots_and_eventual_phase.md) and its [uniform positive-source proof](definite_all_even_conditional_uniform_eventual_source_topology.md). For sufficiently large integer path-pair counts, the fully definite graph has 0, 1, or 2 positive source roots as the positive source scale increases through two boundary entries. The inverse limiting root intervals are not numerical finite-count source thresholds. All named retained widths are complete; the old held and gauge Schwinger parameters remain fixed.

Run the small exact checks from this directory:
```sh
python limiting_descartes.py --receipts receipts
python definite_even_limiting_all_seven_roots_rational_contour.py limiting_positive_roots_receipt.json
```

The first constructs the exact outward coefficient box from fingerprinted directed source receipts and checks the two simple positive roots by Descartes and opposite interval signs. The second isolates all seven roots by rational contour winding, independently of a midpoint root fit. The source `N=8+2r` production arithmetic was independently replayed for k=0, the joint k=1..4, k=5, and the separate [formal degree-six extraction](../formal_source6/README.md); all directed receipts match.

For full raw reconstruction first run the [base Jacobi node generator](../README.md) and prepare the [source polynomial](../source_polynomial/README.md) pre-average slab files and the [formal degree-six](../formal_source6/README.md) raw slabs. Set the environment variables below to absolute paths in your checkout:
```sh
# NODES: exact parent jacobi_nodes.json; FORMAL: formal degree-six working directory;
# GENERIC: the pre-average source-data raw slabs from the source polynomial.
ROOT="$PWD"
bash k0/run_k0.sh "$NODES"
bash k5/run_k5.sh "$NODES"
bash k14/run_k14.sh "$NODES" "$ROOT/k0" "$ROOT/k5" "$FORMAL" "$GENERIC"
cmp k0/leading_k0_receipt.json receipts/leading_k0_receipt.json
cmp k5/leading_k5_receipt.json receipts/leading_k5_receipt.json
cmp k14/limiting_k14_receipt.json receipts/limiting_k14_receipt.json
```
Intermediate source lattice and compact grids are regenerated, not committed. This is not an arithmetic classification of the real periods, a finite-r approximation of the physical threshold locations, or a new claim for arbitrary graphs.
