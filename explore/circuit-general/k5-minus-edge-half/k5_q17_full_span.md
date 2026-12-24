# Sharp scalar \(K_5\) span at \(q=17/2\)

**Result.** All strictly convergent positive integer-index scalar \(K_5\) projective periods in the \(q=17/2\) sector lie in \(V=\mathbb Q\pi^5+\mathbb Q\pi^7\). Both channels occur in the span. This covers **207,396 canonical orbits**, or **24,416,700 labeled tuples**, and completes the earlier [partial result](k5_q17_partial.md). It is a rank and span certificate, **not** a table of the individual rational coefficients or a result for a physical numerator projection.

## Exact reduction

The [nonpositive-deficit theorem](k5_nonpositive_deficit.md) fixes 154,985 of the orbits in \(V\). The [positive-deficit reconstruction](k5_q17_positive_deficit_residual.py) independently recovers the same 52,411 remaining labels and 532,341 canonical projected position relations as the earlier direct-plus-local construction, with the two complete input digests printed below. All operations here are on period classes in the rational vector space \(\mathbb R/V\).

For a lower \(q=15/2\) tuple \(a\) and a marked edge \(m\), the two cotree relations are
\[
 \sum_C I_{q+1}(a+\mathbf1_C)=I_q(a),\qquad
 \sum_{C\ni m} I_{q+1}(a+\mathbf1_C)=\frac{2a_m}{15}\,I_q(a).
\]
The first inserts \(U/U\). The second is logarithmic Schwinger integration by parts: at a zero coordinate \(a_m>0\), at infinity \(a_m<q\), and each cotree monomial divided by \(U\) is bounded by one. Therefore the strict lower-period convergence assumptions justify all terms without analytic continuation. Canonicalization **retains full integer multiplicities** of coincident upper labels. The entire lower \(q=15/2\) span is already \(V\), so every lower right-hand side and every masked upper coordinate vanishes in the quotient. The 66,248 lower orbits provide 728,728 tagged equations (one unmarked and ten marked for each, including projected zero rows).

## Full rational rank from two exact modular computations

1. Structural matching on the original position rows chooses a sparse 52,385-row subsystem; the matching itself is not an arithmetic proof. The unchanged producer then finds 51,219 normalized Markowitz pivots in \(\mathbb F_{1009}\), with all arithmetic performed in that field. The resulting 51,219 echelon equations are in the position row space. If the 1,192 unpivoted coordinates are denoted \(y\), reverse substitution gives an injective kernel embedding \(x=Xy\) that is the identity on free coordinates. The position-only prefix rank was reproduced in a separate [arithmetic run](k5-q17-independent-matching.log).
2. Assign every tagged position or lower-shift row to one of 1,320 buckets, with an explicit sign determined by the stable tag and seed 173. Each bucket is a materializable **integer linear combination** of legal quotient equations; hashing is used for deterministically selecting combinations, not for any probabilistic rank assumption. Test them on that kernel \(X\). A selected 1,192-by-1,192 minor has determinant **340 modulo 1009** in the given row order. It uses only signed buckets. The 26 separately generated literal saturated checks are **not selected** in this minor.
3. The kernel of the combined valid relation matrix is thus zero over \(\mathbb F_{1009}\). The source relation matrix is rational (clear denominators if necessary), and all rows used for the modular certificate have exact integral representatives; hence the nonzero finite-field rank certificate proves full rank 52,411 over \(\mathbb Q\). In particular every remaining period is in \(V\). Conversely the unmarked shifts put the whole lower \(q=15/2\) span into the span of these upper values, so the bound is sharp.

The positive orbits, the 532,341 position rows, and the signed lower equations are not assumed statistically independent. The sole last-step assertion is the explicit nonzero modular determinant.

## Replay and witness

Run these from the period directory with the standard repository helpers and NumPy/SciPy installed:
```
python k5_q17_matching_instrumented.py --save-echelon /tmp/k5-q17-full.npz
python k5_q17_matching_instrumented.py --load-echelon /tmp/k5-q17-full.npz   --tagged-project all --tagged-seed 173 --projection-manifest /tmp/k5-q17-full.json
python k5_q17_verify_cached_minor.py --cache /tmp/k5-q17-full.npz   --manifest k5-q17-full-manifest.json
```

The initial replay produces the 51 MiB archive locally; it is not a prerequisite download. At the historical resource gate, a save-only replay may exit without projecting, as desired. Use the same SciPy structural-matching implementation if comparing the archive digest byte for byte; a successful independent rank check can use a different sparse preselection. The matching and projection receipt is [here](k5-q17-full-receipt.log), and the [complete manifest](k5-q17-full-manifest.json) gives all selected row/column indices, bucket parameters, counts, input and projection digests. The independently arranged verifier regenerates the identical residual geometrically, materializes only the selected buckets (480,584 position and 658,214 shift tags including empty ones), uses a different projection tile size, and calculates the determinant directly in the recorded order by transposed elimination without pivot reselection, again giving 340.

| Object | SHA-256 |
|---|---|
| Residual orbit labels | ad8e612136a4cb47e6badbe1f12679b1ed047b5bc7234f4d576fd49d1c43d7e7 |
| Residual position rows | a229c05524f29048a696f8ab1f4648e75a3cd7d7048b8da2e5e4a969c11a74f7 |
| Echelon archive array payload | ba02868f43326e0b5c869c3e201a05c63ab2a202955e56cbdef1abfac5d52212 |
| Manifest bytes | cbe2a35c0ab3318fe4cfa5ba152bea804a90f1ab89dc652ffa72fbc988d0e889 |
| Selected square minor, little-endian int16 | 4d1331e60bbe87225aca85790613a6f99ab720e1080ef6fac7abefd13efbe385 |

The archive checksum documents reproducibility; membership in the original position row space follows from the explicit modular factorization of the selected original rows, not from that checksum. The recorded modular prefix needed roughly 25 minutes and 2.4 GiB peak RSS on the replay machine. The subsequent projection needs no repeated giant factorization.

An independent [kernel-origin verifier](k5_q17_verify_base_annihilation.py) regenerated the complete matching row list (ordered row-body SHA-256 `7fe57a0d6dbb48ed8ece4ba179d49d4bcabf702ef017fb86aeb0131595481d20`) and checked that every one of its 52,385 original rows annihilates every column of the cached 1,192-dimensional kernel. Combining this result with the independently replayed 51,219 nonzero prefix pivots proves equality of the original matching row space with the cached row space over \(\mathbb F_{1009}\), not merely agreement of checksums. Run `python k5_q17_verify_base_annihilation.py --cache /tmp/k5-q17-full.npz` to reproduce it without a second sparse factorization.
