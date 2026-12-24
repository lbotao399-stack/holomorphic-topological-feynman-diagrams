# Completed sixteen-loop raw and exact preparation gates

The full signed production run exited normally. Its 916 tiles contain 14,641 data rows, with one row in the final tile. The raw wrapper's manifest SHA-256 is `77d81d37110f34058a030c9d632904bdb0066df1ee6206b7a5b934fe42eecae7`. A separate read-only audit verified every tile and row-packet hash. The producer is the frozen worker pinned by the raw preflight receipt.

The exact preparation wrapper also exited normally. At the off-lattice widths `(11,4,13,6)`, the independently computed labeled, ungrouped 16-mark physical test matches each of the three actually merged low channels at both listed primes. This is a held-out computation, not an extrapolation theorem. It shares the graph definition, while using a different computation of the graph factors and of the marked sum.

Separately, for the original fixed source, the eight-channel result matches the independent unsplit contraction after common normalization: all 83,521 Newton coordinates of the difference vanish exactly. This is a whole-coordinate check for one fixed source, not eight per-channel comparisons. It is complementary to the held-out finite-field checks, not a replacement.

The preparation seal itself has SHA-256 `cdd186a29b1597166918dff7f80c74a3a1e32b6273e3beb17d0cfb31b4d28e54`; an independent recheck matched all 14 files. Receipts below reproduce those exact bytes. The manifest also lists the large generated tensors and companion files, which are not included in this receipt packet. The frozen wrappers [are available here](portable_post_source/README.md). The receipts certify completed exact preparation; they are not directed coefficient bounds, a sign certificate, or a root count.
