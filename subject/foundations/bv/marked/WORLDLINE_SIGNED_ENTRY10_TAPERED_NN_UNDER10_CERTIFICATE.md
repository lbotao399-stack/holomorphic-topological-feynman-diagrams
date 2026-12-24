# Complete signed entry 10 with a 6.04% certified midpoint-relative width

In the original signed six-loop normalization of [the whole sign certificate](remaining_nonplanar_entry10_global_sign.md), the complete entry is contained in the exact rational interval
\[
 [0.0026847160533471267774828,\quad 0.0028517766637546689102029].
\]
Its midpoint-relative width is exactly 3341212208150842654402/55364927171017956876857, strictly below one tenth. The result bounds the whole normalized physical graph, not a truncated amplitude or an extra collision region.

The last uncertainty reduction replaces only the NN subtotal. Keep the m=16, W=8 linear angular taper through L=23 and use separate finite-prefix certificates for the two physical orientations. For physical-u, the fine low-radius evaluation replaces the same coarse small triangle (larger radius at most 5/8); it is not added as new domain. For physical-v, the guarded prefix through radius 21/16 and the following four larger-radius bands partition the entire remaining ordered domain. The intervals below are outward exact decimals:

| Physical-v larger radius | Finite signed prefix enclosure |
|---|---|
| [21/16,3/2] | [0.000053581938124986934, 0.00005358194480682791] |
| [3/2,27/16] | [0.00006348025692463256, 0.00006348025712950022] |
| [27/16,15/8] | [0.00006157283262259773, 0.00006157283262976874] |
| [15/8,2] | [0.00003889129933152975, 0.00003889129933207409] |

Each finite prefix program completed successfully, including the final upper band. Recombination uses the ordered radial triangle on equal panel indices and applies the independent full tapered angular allowance 1700832822806356/10^20 exactly once across both orientations. The resulting NN interval is [6575436943850257363/10^22, 3480519887085927413/(5·10^21)]. The earlier disjoint legacy refinements and other class intervals remain unchanged.

Run [the exact aggregate ledger](ht-contact-entry10-final-global-tapered-NN-under10-ledger-2026-12-21.py) with Python; it uses rational arithmetic only and checks positivity and the under-ten-percent claim. Its independent cold replay passed. The [finite u/v prefix](ht-contact-entry10-NN-tapered-prefix-variable-Cauchy-2026-12-21.py), [early edge refinement](ht-contact-entry10-NN-tapered-prefix-variable-Cauchy-edgebands-2026-12-21.py), [disjoint range refinement](ht-contact-entry10-NN-tapered-prefix-variable-Cauchy-edge-bands-range-2026-12-21.py), and [neighbor-Schur angular guard](ht-contact-entry10-NN-taper-exact-neighbor-Schur-envelope-2026-12-21.py) are separate components of the replay for the fixed physical kernel. Recombining the exact guard and interval receipts is distinct from rerunning the expensive finite prefixes. No unsupported central value or analytic period class is inferred.

An independent exact audit of the legacy marker-ball radial prefix required a further outward rounding of 3×10^−23 in the global lower endpoint; the interval above and the linked ledger include that correction. The upper endpoint, disjoint NN proof and sub-ten-percent classification are unchanged.
