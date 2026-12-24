# Corrected exact upper-branch crossings at ten through sixteen loops

The [repaired fourteen-loop enclosure](../n14_complete_source_phase/C5_ERRATUM_AND_REPAIRED_PHASE.md) was used for all its comparisons, with exact directed replay of the central derivative and exterior interval checks. The four branches retain the same exact order reversal: at g₀=1/5, ξ₁₆<ξ₁₄<ξ₁₂<ξ₁₀; at g₀=2/5, the strict reverse. All six pairs have a unique transverse upper-branch crossing on their corresponding common domain. This concerns raw physical source roots only.

The corrected independent-box brackets for the affected pairs are:

| pair | certified gauge crossing bracket |
|:--|:--|
| 10, 14 | (1027/4096, 1313/4096) |
| 12, 14 | (895/4096, 3949/10240) |
| 14, 16 | (981/4096, 337/1024) |

The 10–12, 10–16, and 12–16 certificates did not depend on the old enclosure. These brackets overlap and do not order the crossings or exclude simultaneous crossings. The exact central derivative-difference bounds remain positive; the lowest 14–16 bound after scaling by y² exceeds 0.10005. The full exterior coverings and pure-limit signs were replayed. Neither phase monotonicity nor crossing was inferred from fitted midpoints.

Reconstruct the ten-loop box as in [the predecessor instructions](../n14_complete_source_phase/three_loop_order/README.md). Then run `python3 check_r16_upper_crossings_corrected.py n10_box.json ../n12_complete_source_phase/receipts/coefficient_box.json ../n14_complete_source_phase/corrected_c5_box.json coefficient_box.json`. The 10–14 and 12–14 predecessor central and exterior drivers were likewise run on the corrected box; both exact logs are included. No raw graph or directed quadrature was rerun.
