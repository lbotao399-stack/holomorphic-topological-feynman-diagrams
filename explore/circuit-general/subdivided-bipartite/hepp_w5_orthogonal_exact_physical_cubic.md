# Exact orthogonal cubic coefficient of the signed physical six-loop graph

Use original edge order `01,02,03,04,05,12,23,34,45,56,61,07,73`, and vary the balanced source from `(-3,1,-1,1,-1,1,1,1)` along `(0,1,-1,0,1,-1,0,0)`. Let the real affine parameter be s. The coefficient of s³ in the complete signed physical amplitude is
\[
  \frac{12723899}{1403325}\pi^3
  -\frac{180914}{467775}\pi^5
  -\frac{1987}{36960}\pi^7.
\]
The coefficient of s, and therefore the entire function along this orthogonal line, is not inferred here. The [diagonal affine line](hepp_w5_source_cubic_exact_physical.md) is a distinct completed calculation.

## Normalization and checks

The packed five-rim W5 slope is `(2,-2,0,2,-2)`. The signed W4 contribution is `(-4904/42525,71/5670)` in (π³,π⁵); it is the raw marked M7 value times 2/3, checked separately at modular test points. In π³ times (1,ζ(2),ζ(4),ζ(6)), the exact W5 contribution is `(12885731/1403325,-373543/155925,-5961/1232,0)`. The W4 and W5 values use the same physical side orientation and are added after their separate checks.

The archive of 2,348,454 reflected states has SHA-256 `722113759f3c46d45a87600425005d72286939bf92dd443b99ad160b24db14db` and source tag `cubic-S-plus-tA-orthogonal-1-minus1-source-20261221`. The [compact inputs](hepp_w5_orthogonal_compact_modes_jets.json) pin all 25 independently evaluated rational modes and all pole jets. An unrestricted first-jet fit uses modes 0–22, with exact agreement on 23–24. The independent fit uses the [universal endpoint zero](hepp_w5_reflection_odd_endpoint_theorem.md) and Chinese remainder interpolation on the pole jets, then Lagrange interpolation in modes 0–20. Its exact predictions agree on all four remaining modes 21–24. The confluent rank is 53 with determinant 14249 modulo 65537 in the second convention. Reduced numerator/denominator degrees are 50/54. The order-four zero at y=196 is sharp here: the reconstructed endpoint at x=7 has simple residue 3588207/268435456; the same exact residue was subsequently recovered by [direct streaming of the physical archive](hepp_w5_reflection_odd_direct_simple_endpoint.py), summing 176,176 simple collisions without any mode fit. The [pinned receipts](hepp_w5_reflection_odd_direct_endpoint_receipts.json) also contain two further source probes.

The final sum was performed independently using partial fractions in y=4x² and a Laurent expansion at the shifted harmonic poles in n. The odd zeta, harmonic/logarithmic and ζ(6) channels vanish exactly. With the co-located checked source-cubic helpers and the core imports on `PYTHONPATH`, run:
```sh
PYTHONPATH=../cores python hepp_w5_orthogonal_compact_replay.py hepp_w5_orthogonal_compact_modes_jets.json
```
This is a compact replay of finite data and does not rerun the physical mode computations. The archive identity, numerical stage and two algebraic summations are kept distinct. This result does not give the full binary cubic until the remaining mixed source probes are evaluated.
